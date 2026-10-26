# Script to update QAI with information from the
# conseq.csv files produced by the MiSeq pipeline.
# To execute as a script, run python -m micall.monitor.update_qai
#
# RETRY IMPLEMENTATION:
# This script implements robust retry logic for both network and disk operations:
# - Network failures: QAI login, run lookups, data uploads
# - Disk failures: File reads, sample sheet parsing, flag writing
# - Uses exponential backoff with the same retry parameters as kive_watcher
# - Retries for up to MAXIMUM_RETRY_TIME by default
# - Logs warnings for each retry attempt, errors after exhausting retry time
# - Always creates done_qai_upload flag, even when coverage_scores.csv is missing

import csv
import re
import typing
from argparse import SUPPRESS
from collections import defaultdict
from datetime import datetime, timedelta
import logging
from functools import partial
from pathlib import Path
from typing import Dict, Sequence, Tuple, List, Set, Optional, TextIO, TypedDict
import argparse
from time import sleep
from urllib.parse import urlparse

from micall.monitor.types import PipelineType
from operator import itemgetter, getitem
import os

from micall.monitor import qai_helper
from micall.utils import sample_sheet_parser
from micall.core.project_config import ProjectConfig, G2P_SEED_NAME
from micall.monitor import disk_operations
from micall.monitor.proviral_artifacts import upload_proviral_artifacts

logger = logging.getLogger('update_qai')

# Use the same retry configuration as kive_watcher
MAXIMUM_RETRY_TIME = timedelta(days=1)
FOLDER_SCAN_INTERVAL = timedelta(hours=1)
SLEEP_SECONDS = 60


def retry_operation(operation, operation_name: str):
    """Execute an operation with retry logic for both network and disk failures.

    This function handles:
    - Network failures (requests exceptions, connection errors)
    - Disk failures (IO errors, permission errors)
    - QAI API failures (authentication, server errors)
    - File system issues (missing files, corrupted data)

    It does NOT retry a failure that retrying cannot fix. qai_helper raises
    QaiRequestRejected for a response QAI permanently refused -- a 422 for a
    malformed row, a 404 for a record that does not exist -- and those
    propagate immediately. Without that, a single unprocessable row would be
    retried every few minutes for MAXIMUM_RETRY_TIME, which is 24 hours, holding
    the whole run's upload open against a request that will never succeed. The
    fix is in the classification, deliberately not in having QAI report 5xx
    instead: 422 is the correct status for a row that cannot be stored as sent,
    and misreporting it would be a lie the client then acts on.

    Args:
        operation: Callable that performs the operation
        operation_name: Human-readable name for logging

    Returns:
        The result of the successful operation

    Raises:
        The original exception when the failure is permanent, so the caller sees
        why rather than a generic "failed after 1 day of retrying".
        RuntimeError if a retryable failure keeps failing for longer than
        MAXIMUM_RETRY_TIME.
    """

    attempt_count = 0
    start_time = None
    last_exception = None

    while True:
        try:
            return operation()
        except Exception as ex:
            if qai_helper.is_permanent_failure(ex):
                # No elapsed time, no attempt count, no backoff, and no import
                # of the Kive client to get the backoff from. This is a final
                # answer about this request, and retrying it for a day would
                # only delay the operator finding out.
                logger.error(
                    '%s was permanently refused; not retrying',
                    operation_name,
                )
                raise

            # Imported here rather than at the top of the function so that
            # deciding a failure is permanent does not require loading the Kive
            # client. kive_watcher is the pipeline's largest module and it is
            # irrelevant to a row QAI has already refused.
            from micall.monitor.kive_watcher import wait_for_retry

            attempt_count += 1
            last_exception = ex

            # Record start time on first failure
            if start_time is None:
                start_time = datetime.now()

            elapsed = datetime.now() - start_time
            if elapsed >= MAXIMUM_RETRY_TIME:
                logger.error(f'{operation_name} failed after {elapsed} of retrying', exc_info=True)
                break

            logger.warning(f'{operation_name} failed (attempt {attempt_count})', exc_info=True)
            wait_for_retry(attempt_count, start_time)

    # If we get here, all attempts failed
    raise RuntimeError(f'{operation_name} failed after {MAXIMUM_RETRY_TIME} of retrying') from last_exception


Session = qai_helper.Session


class Sequencing(TypedDict):
    id: str
    tag: str
    target_project: str


class Run(TypedDict):
    runname: str
    sequencing_summary: Sequence[Sequencing]
    id: str


class ProjectRegion(TypedDict):
    id: int
    project_name: str
    seed_region_names: Sequence[str]
    coordinate_region_name: str


def retry_qai_login(session: Session, qai_server: str, qai_user: str, qai_password: str, context: str = "") -> None:
    """Login to QAI with retry logic."""
    retry_operation(
        lambda: session.login(qai_server, qai_user, qai_password),
        f"QAI login{' for ' + context if context else ''}"
    )


def retry_find_run(session: Session, experiment_name: str) -> Run:
    """Find QAI run with retry logic."""
    runs = retry_operation(
        lambda: find_run(session, experiment_name),
        f"Finding QAI run for {experiment_name}"
    )

    rowcount: int = len(runs)
    if rowcount == 0:
        raise RuntimeError(
            "No run found with runname {!r}.".format(experiment_name))
    if rowcount != 1:
        raise RuntimeError("Found {} runs with runname {!r}.".format(
            rowcount, experiment_name))
    return runs[0]


def parse_args() -> argparse.Namespace:
    pipeline_parser = partial(getitem, PipelineType)
    parser = argparse.ArgumentParser(
        description="Update the Oracle database with conseq information",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("result_folder",
                        help="Result folder that holds the conseq.csv file")
    parser.add_argument('--pipeline_version',
                        default='0-dev',
                        help='version suffix for batch names and folder names')
    parser.add_argument('--pipeline_group',
                        default=PipelineType.MAIN,
                        type=pipeline_parser,
                        choices=(PipelineType.MAIN,
                                 PipelineType.DENOVO_MAIN,
                                 PipelineType.PROVIRAL),
                        help='group of results to upload')
    parser.add_argument('--qai_server',
                        default=os.environ.get('MICALL_QAI_SERVER',
                                               'http://localhost:4567'),
                        help='server to post reviews on')
    parser.add_argument('--qai_user',
                        default=os.environ.get('MICALL_QAI_USER', 'bob'),
                        help='user name for QAI server')
    parser.add_argument('--qai_password',
                        default=SUPPRESS,
                        help='password for QAI server (default not shown)')

    verbosity_group = parser.add_mutually_exclusive_group()
    verbosity_group.add_argument('--verbose', action='store_true', help='Increase output verbosity.')
    verbosity_group.add_argument('--no-verbose', action='store_true', help='Normal output verbosity.', default=True)
    verbosity_group.add_argument('--debug', action='store_true', help='Maximum output verbosity.')
    verbosity_group.add_argument('--quiet', action='store_true', help='Minimize output verbosity.')

    args = parser.parse_args()
    if not hasattr(args, 'qai_password'):
        args.qai_password = os.environ.get('MICALL_QAI_PASSWORD', 'testing')
    return args


def build_conseqs(conseqs_file: TextIO, run_name: str, sample_sheet: Dict[str, object]) -> List[Dict[str, object]]:
    """
    Parses a Pipeline-produced conseq file and builds JSON objects to send
    to QAI.

    @param conseqs_file: An open file that contains the consensus sequences
        from the counts2csf step for all samples in the run.
    @param run_name: date and machine number for the run
    @param sample_sheet: The data parsed from the sample sheet.
    @return an array of JSON hashes, one for each conseq.
    """

    result: List[Dict[str, object]] = []
    ss = sample_sheet
    conseqs_csv = csv.DictReader(conseqs_file)
    # ss["Data"] is keyed by (what should be) the FASTQ
    # filename, which looks like
    #
    # [sample name with ; and _ replaced by -]_S[sample number].
    #
    # Meanwhile, entries in conseqs_file have a "sample" field holding
    # just the sample name (also with ; and _ replaced).  We make a
    # lookup table to get the FASTQ filename just from the first part.
    # This will make subsequent steps easier (avoids having to do a
    # search through a list/dict of dicts).
    # FASTQ_lookup = {}
    # filename_re = re.compile("(.+)_S.+")
    # for fastq_filename in ss["Data"]:
    #     sample_name = filename_re.match(fastq_filename).group(1)
    #     FASTQ_lookup[sample_name] = fastq_filename

    projects = ProjectConfig.loadDefault()
    sample_seeds: typing.Dict[str, typing.Set[str]] = {}

    for row in conseqs_csv:
        # Each row of this file looks like:
        # sample,region,q-cutoff,s-number,consensus-percent-cutoff,sequence
        # We want to take the "sample" entry and get the corresponding
        # original Sample_Name from the sample sheet. In version 2, this
        # looks like [sample name]~[project name]#[...]
        # In version 1, this looked like [sample name]~[project name]#[...]
        # but both ; and _ got garbled by the MiSeq instrument itself.
        # Thus we have to work around it.
        fastq_filename = row["sample"]

        data_raw = ss.get("Data")
        if data_raw is None:
            raise RuntimeError('Sample sheet is missing "Data" section')
        if hasattr(data_raw, '__getitem__'):
            data = data_raw
        else:
            raise RuntimeError('Sample sheet "Data" section is not indexable')

        data_split_raw = ss.get("DataSplit")
        if data_split_raw is None:
            raise RuntimeError('Sample sheet is missing "DataSplit" section')
        if hasattr(data_split_raw, '__getitem__') and hasattr(data_split_raw, '__iter__'):
            data_split = data_split_raw
        else:
            raise RuntimeError('Sample sheet "DataSplit" section is not indexable and iterable')

        sample_info = data[fastq_filename]
        orig_sample_name = sample_info["orig_sample_name"]
        # FIXME if row["sequence"] is blank we replace it with a dash.
        # Need Conan to make that row blank-able.
        curr_seq = row["sequence"] if len(row["sequence"]) > 0 else "-"
        seeds = sample_seeds.get(fastq_filename)
        if seeds is None:
            seeds = set()
            for sample_row in data_split:
                if sample_row['filename'] != fastq_filename:
                    continue
                target_project = sample_row['project']
                try:
                    seeds |= projects.getProjectSeeds(target_project)
                except KeyError:
                    if target_project != 'Unknown':
                        logger.warning('Failed to load project seeds for %s in %s.',
                                       fastq_filename,
                                       run_name,
                                       exc_info=True)
            sample_seeds[fastq_filename] = seeds
        ok_for_release = row["region"] in seeds
        result.append({
            "samplename": orig_sample_name,
            # July 9, 2014: we can't do this properly right now
            # without a lookup table that is yet to be fully
            # defined.
            "testcode": None,
            "conseq_cutoff": row["consensus-percent-cutoff"],
            "region": row["region"],
            "qcutoff": float(row["q-cutoff"]),
            "snum": fastq_filename.split('_')[-1],
            "seq": curr_seq,
            "ok_for_release": ok_for_release
        })
    return result


def build_review_decisions(coverage_file: TextIO, collated_counts_file: TextIO, cascade_file: TextIO,
                           sample_sheet: Dict[str, object], sequencings: Sequence[Sequencing], project_regions: Sequence[ProjectRegion],
                           regions: List[Dict[str, object]]) -> List[Dict[str, object]]:
    """ Build a list of request objects that will create the review decision
    records.

    @param coverage_file: CSV file with coverage scores
    @param collated_counts_file: CSV file with read counts
    @param cascade_file: CSV file with read counts throughout the pipeline
    @param sample_sheet: the sample sheet for the run
    @param sequencings: the sequencing records from QAI
    @param project_regions: [{"id": project_region_id,
                              "project_name": project_name,
                              "seed_region_names": [seed_region_name],
                              "coordinate_region_name": coordinate_region_name}]
    @param regions: [{"id": region_id, "name": region_name}]
    """

    data_split_raw = sample_sheet.get("DataSplit")
    if data_split_raw is None:
        raise RuntimeError('Sample sheet is missing "DataSplit" section')
    if hasattr(data_split_raw, '__iter__'):
        data_split = data_split_raw
    else:
        raise RuntimeError('Sample sheet "DataSplit" section is not iterable')

    project_region_map = dict([((entry['project_name'],
                                 entry['coordinate_region_name']), entry['id'])
                               for entry in project_regions])
    region_map = dict([(entry['name'], entry['id']) for entry in regions])
    # noinspection PyTypeChecker
    sample_tags = dict(map(itemgetter('filename', 'tags'), data_split))
    # noinspection PyTypeChecker
    sample_names = dict(map(itemgetter('tags', 'filename'), data_split))

    def read_int(table, name):
        ret = float(table[name])
        if float(int(ret)) != ret:
            raise ValueError(f"Bad value for {name!r}: {ret!r}. Expected an integer.")
        return int(ret)

    counts_map = {}  # {tags: raw, (tags, seed): mapped]}
    # sample,type,count
    for counts in csv.DictReader(collated_counts_file):
        count = read_int(counts, 'count')
        tags = sample_tags[counts['sample']]
        count_type = counts['type']
        if count_type not in ('raw', 'unmapped'):
            seed = count_type.split(' ', 1)[1]
            key = tags, seed
            counts_map[key] = count

    unreported_tags = set()
    for counts in csv.DictReader(cascade_file):
        tags = sample_tags[counts['sample']]
        counts_map[tags] = read_int(counts, 'demultiplexed') * 2
        unreported_tags.add(tags)

        key = tags, G2P_SEED_NAME
        counts_map[key] = read_int(counts, 'v3loop') * 2

    sequencing_map: Dict[str, Dict[str, Sequencing]] = defaultdict(dict)  # {tags: {project: sequencing}}
    for sequencing in sequencings:
        sequencing_map[sequencing['tag']][
            sequencing['target_project']] = sequencing

    targeted_projects = set(map(itemgetter('target_project'), sequencings))

    decisions: Dict[Tuple[str, str], Dict[str, object]] = {}  # {(sample_name, region): decision}
    # sample,project,region,q.cut,min.coverage,which.key.pos,off.score,on.score
    for coverage in csv.DictReader(coverage_file):
        tags = sample_tags[coverage['sample']]
        project_map = sequencing_map.get(tags)
        if project_map is None:
            raise KeyError("No sequencing found with tags '%s' for %s. Are "
                           "tagged layouts missing?" % (tags, coverage_file.name))
        sequencing: Optional[Dict[str, object]] = project_map.get(coverage['project'])  # type: ignore
        if sequencing is not None:
            score = read_int(coverage, 'on.score')
        else:
            score = read_int(coverage, 'off.score')
            sequencing = project_map[sorted(project_map.keys())[0]]
        project_region_id = project_region_map[(coverage['project'],
                                                coverage['region'])]
        raw_count = counts_map[tags]
        seed = coverage['seed']
        mapped_count = counts_map.get((tags, seed))
        seed_region_id = region_map[seed]

        decision_key = (coverage['sample'], coverage['region'])
        previous_decision = decisions.get(decision_key)
        is_replacement = (previous_decision is None
                          or score > previous_decision['score']
                          or (score == previous_decision['score']
                              and coverage['project'] in targeted_projects))
        if is_replacement:
            decisions[decision_key] = {
                'sequencing_id': sequencing['id'],
                'project_region_id': project_region_id,
                'seed_region_id': seed_region_id,
                'sample_name': coverage['sample'],
                'score': score,
                'min_coverage': read_int(coverage, 'min.coverage'),
                'min_coverage_pos': read_int(coverage, 'which.key.pos'),
                'raw_reads': raw_count,
                'mapped_reads': mapped_count
            }
            unreported_tags.discard(tags)
    for tags in unreported_tags:
        sample_name = sample_names[tags]
        project_map = sequencing_map.get(tags)
        if project_map is None:
            raise KeyError("No sequencing found with tags '%s'." % tags)
        first_project = sorted(project_map.keys())[0]
        sequencing = project_map[first_project]
        decision_key = sample_name
        decisions[decision_key] = {
            'sequencing_id': sequencing['id'],
            'sample_name': sample_name,
            'raw_reads': counts_map[tags],
            'mapped_reads': 0
        }
    return list(decisions.values())


def upload_review_to_qai(coverage_file: TextIO, collated_counts_file: TextIO, cascade_file: TextIO,
                         run: Run, sample_sheet: Dict[str, object], conseqs: List[Dict[str, object]], session: Session,
                         pipeline_version: str) -> None:
    """ Create a review.

    @param coverage_file: the coverage scores to upload
    @param collated_counts_file: CSV file of read counts to upload
    @param cascade_file: CSV file of read counts throughout the pipeline
    @param run: a hash with the attributes of the run record, including a
        sequencing summary of all the samples and their target projects
    @param sample_sheet: details of the run so we can tell which sample used
        which tags
    @param conseqs: an array of JSON hashes to pass to QAI for the conseq
        child records
    @param session: the QAI session
    @param str pipeline_version: 'X.Y' describing the current version
    """

    runid = run['id']
    sequencings = run['sequencing_summary']
    project_regions = retry_operation(
        lambda: session.get_json("/lab_miseq_project_regions?pipeline=" + pipeline_version),
        f"Getting project regions for pipeline {pipeline_version}"
    )
    if not project_regions:
        raise RuntimeError('Unknown pipeline: ' + pipeline_version)

    regions = retry_operation(
        lambda: session.get_json("/lab_miseq_regions"),
        "Getting lab MiSeq regions"
    )

    decisions = build_review_decisions(coverage_file, collated_counts_file,
                                       cascade_file, sample_sheet, sequencings,
                                       project_regions, regions)

    retry_operation(
        lambda: session.post_json(
            "/lab_miseq_reviews", {
                'runid': runid,
                'pipeline_id': find_pipeline_id(session, pipeline_version),
                'lab_miseq_review_decisions': decisions,
                'lab_miseq_conseqs': conseqs
            }),
        f"Posting lab MiSeq review for run {runid}"
    )


def proviral_result_file(result_folder: Path) -> Path:
    """The one Proviral file that exists on disk.

    table_precursor.csv is in kive_watcher's DOWNLOADED_RESULTS, so it is
    downloaded from Kive and collated to <result_folder>/proviral/.

    aligned_table_precursor.csv is NOT in that list. It is named nowhere else in
    the repository, it is never downloaded, and it never exists on disk, so the
    aligned upload that used to live here could only ever raise FileNotFoundError
    -- after the real upload had already succeeded, and outside any
    retry_operation, so it would propagate and fail the whole version folder.
    There is no aligned endpoint on the QAI side either. Dropping it is the fix;
    re-adding it would require adding the file to DOWNLOADED_RESULTS first.
    """
    return Path(result_folder) / "proviral" / "table_precursor.csv"


def proviral_contig_metrics(result_folder: Path) -> Optional[Dict[str, List[int]]]:
    """Read assembly contig lengths, never nucleotide data or made-up names.

    Proviral table_precursor.csv is one selected *sequence* per sample. It is
    not a contig inventory: it can be derived from a conseq and will miss other
    contigs. MiCall's collated denovo/unstitched_contigs.csv is the assembly
    input passed to CFEProviral and includes the sample column added by
    KiveWatcher.extract_csv.
    """
    contigs_path = Path(result_folder) / 'denovo' / 'unstitched_contigs.csv'
    if not contigs_path.is_file():
        logger.warning('Assembly contigs CSV unavailable; contig counts/lengths will be unknown')
        return None

    lengths: Dict[str, List[int]] = defaultdict(list)
    with contigs_path.open(newline='') as csvfile:
        reader = csv.DictReader(csvfile)
        if not reader.fieldnames or not {'sample', 'contig'}.issubset(reader.fieldnames):
            raise ValueError('Assembly contigs CSV must have sample and contig columns')
        for row in reader:
            sample, contig = row.get('sample'), row.get('contig')
            if not sample or not contig:
                raise ValueError('Assembly contigs CSV contains an empty sample or contig')
            lengths[sample].append(len(contig))
    return lengths


def proviral_qc_failures(result_folder: Path, run_id: str,
                         metrics: Optional[Dict[str, List[int]]]) -> List[Dict[str, object]]:
    """Build nameless QC failure results from CFEProviral's outcome_summary.csv.

    table_precursor.csv contains only samples that reached intactness analysis.
    The outcome summary also contains the samples that failed QC. Validate the
    complete outcome inventory *before* uploading any rows so an inconsistent
    pair of files cannot silently report a successful partial import.
    """
    outcome_path = result_folder / 'proviral' / 'outcome_summary.csv'
    if not outcome_path.is_file():
        with (result_folder / 'proviral' / 'table_precursor.csv').open(newline='') as f:
            fields = csv.DictReader(f).fieldnames or []
        if 'MyVerdict' in fields:
            raise ValueError('CFEProviral outcome_summary.csv required to report QC failures')
        return []  # Only older legacy contig uploads lacked an outcome summary.

    with (result_folder / 'proviral' / 'table_precursor.csv').open(newline='') as f:
        reader = csv.DictReader(f)
        if not reader.fieldnames or not {'sample', 'MyVerdict'}.issubset(reader.fieldnames):
            raise ValueError('CFEProviral table_precursor.csv needs sample and MyVerdict columns')
        analysed_samples = [row['sample'] for row in reader]
    if not all(analysed_samples) or len(set(analysed_samples)) != len(analysed_samples):
        raise ValueError('Repeated sample or empty sample name in CFEProviral table_precursor.csv')

    failures: List[Dict[str, object]] = []
    seen: Set[str] = set()
    passed_samples: Set[str] = set()
    with outcome_path.open(newline='') as f:
        reader = csv.DictReader(f)
        if not reader.fieldnames or not {'sample', 'passed', 'error'}.issubset(reader.fieldnames):
            raise ValueError('CFEProviral outcome summary needs sample, passed and error columns')
        for row in reader:
            sample = (row.get('sample') or '').strip()
            if not sample or sample in seen:
                raise ValueError('CFEProviral outcome summary has empty or duplicate samples')
            seen.add(sample)
            passed = (row.get('passed') or '').strip()
            if passed == 'True':
                passed_samples.add(sample)
                continue
            if passed != 'False':
                raise ValueError('CFEProviral outcome summary has unknown QC status')
            error = (row.get('error') or '').strip()
            if not error:
                raise ValueError('CFEProviral QC failure has no error')
            verdict = f'QC: {error}'
            if len(verdict) > 100:  # QAI's overall_verdict column limit.
                raise ValueError('CFEProviral QC error exceeds QAI verdict limit')
            failure: Dict[str, object] = {
                'lab_miseq_run_id': run_id,
                'sample': sample,
                'record_type': 'sample_summary',
                'verdict': verdict,
            }
            if metrics is not None:
                lengths = metrics.get(sample, [])
                failure['contig_count'] = len(lengths)
                failure['contig_lengths'] = ','.join(str(n) for n in lengths)
            failures.append(failure)

    if passed_samples != set(analysed_samples):
        raise ValueError('CFEProviral outcome summary disagrees with table_precursor samples')
    return failures


def upload_proviral_tables(session: Session, result_folder: Path, run: Run) -> None:
    """Upload all CFEProviral outcomes, including samples that failed QC."""
    result_folder = Path(result_folder)
    proviral_file: Path = proviral_result_file(result_folder)
    run_id = str(run['id'])
    metrics = proviral_contig_metrics(result_folder)
    # Read and validate QC outcomes before making the first HTTP write.
    failures = proviral_qc_failures(result_folder, run_id, metrics)
    rows = upload_proviral_csv(session, run_id, proviral_file, '/proviral/create',
                              contig_metrics=metrics)
    for failure in failures:
        rows.append(retry_operation(
            lambda failure=failure: session.post_json('/proviral/create', failure),
            'Posting Proviral QC failure to /proviral/create'
        ))
    completion = retry_operation(
        lambda: session.post_json('/proviral/complete', {
            'lab_miseq_run_id': run_id,
            'rows_expected': len(rows),
        }),
        'Recording Proviral upload completion'
    )
    if isinstance(completion, dict) and completion.get('import_state') not in (None, 'complete'):
        raise qai_helper.QaiRequestRejected(
            'QAI did not record the Proviral upload as complete'
        )
    logger.info('proviral upload of %d row(s) complete for run %s',
                len(rows), run_id)


def _cfeproviral_upload_row(row: Dict[str, str], run_id: str,
                            lengths: Optional[List[int]]) -> Dict[str, object]:
    """Prepare a sample-summary call without nucleotide text or contig names.

    The cleaned 'sequence' and 25 gene fields contain nucleotide bases, not
    identifier/contig length data. This wire shape is explicitly sample-level.
    """
    sample = row.get('sample') or ''
    main_defect = (row.get('MyVerdict') or '').strip()
    verdict = ('Intact' if main_defect == 'Intact'
               else 'Defective' if main_defect else '')
    safe_row: Dict[str, object] = {
        'lab_miseq_run_id': run_id,
        'sample': sample,
        'record_type': 'sample_summary',
        'verdict': verdict,
    }
    if lengths is not None:
        safe_row['contig_count'] = len(lengths)
        safe_row['contig_lengths'] = ','.join(str(n) for n in lengths)
    if main_defect and main_defect != 'Intact':
        safe_row['main_defect'] = main_defect
    for key in ('cfeproviral_version', 'cfeintact_version', 'micall_version'):
        if row.get(key):
            safe_row[key] = row[key]
    return safe_row


def upload_proviral_csv(session: Session, run_id: str, csv_path: Path, endpoint: str,
                        contig_metrics: Optional[Dict[str, List[int]]] = None) -> List[object]:
    responses: List[object] = []
    with open(csv_path, newline='') as csvfile:
        reader = csv.DictReader(csvfile)
        rows = list(reader)
        if reader.fieldnames and 'MyVerdict' in reader.fieldnames:
            # One sample summary per sample. Validate every identity BEFORE
            # any HTTP write; no partial upload of a malformed CSV.
            if not {'sample', 'sequence'}.issubset(reader.fieldnames):
                raise ValueError('CFEProviral summary must have sample and sequence columns')
            seen: Set[str] = set()
            for row in rows:
                sample = row.get('sample') or ''
                if not sample.strip():
                    raise ValueError('CFEProviral summary has an empty sample name')
                if sample in seen:
                    raise ValueError('Repeated sample in CFEProviral summary')
                seen.add(sample)

        for row in rows:
            if reader.fieldnames and 'MyVerdict' in reader.fieldnames:
                sample = row.get('sample') or ''
                lengths = None if contig_metrics is None else contig_metrics.get(sample, [])
                upload_row = _cfeproviral_upload_row(row, run_id, lengths)
            else:
                # Old legacy records explicitly carry an opaque sequence ID.
                # Still fail closed on DNA-shaped or partly renamed input.
                if any(k in row for k in ('cfeproviral_version', 'cfeintact_version')):
                    raise ValueError('Unrecognized Proviral CSV: missing MyVerdict')
                if 'verdict' not in row:
                    raise ValueError('Unrecognized Proviral CSV: missing verdict')
                if (len(row.get('sequence') or '') > 150 or
                    any(re.fullmatch(r'[ACGTRYSWKMBDHVN-]{12,}', value or '', re.I)
                        for key, value in row.items()
                        if key not in ('lab_miseq_run_id', 'sample', 'verdict'))):
                    raise ValueError('Proviral row contains nucleotide sequence, refusing upload')
                upload_row = dict(row)
                upload_row['lab_miseq_run_id'] = run_id
            response = retry_operation(
                lambda: session.post_json(endpoint, upload_row),
                f"Posting proviral data to {endpoint}"
            )
            responses.append(response)
    return responses


def clean_runname(runname: str) -> str:
    try:
        rundate = datetime.strptime(runname, '%d-%b-%y')
        cleaned_runname = datetime.strftime(rundate, '%d-%b-%Y')
    except ValueError:
        cleaned_runname = runname
    return cleaned_runname


def find_run(session: Session, runname: str) -> Sequence[Run]:
    """ Query QAI to find the run id for a given run name.

    @return: a hash with the attributes of the run record, including a
        sequencing summary of all the samples and their target projects.
    """
    cleaned_runname = clean_runname(runname)
    runs: Sequence[Run] = retry_operation(
        lambda: session.get_json("/lab_miseq_runs?summary=sequencing&runname=" + cleaned_runname),
        f"Finding run with name {cleaned_runname}"
    )
    return runs


def find_pipeline_id(session: Session, pipeline_version: str) -> object:
    """ Query QAI to find the pipeline id for the current version.

    :param session: open session on QAI
    :param str pipeline_version: 'X.Y' description of pipeline version to find
    @return: the pipeline id.
    """
    pipelines: List[Dict[str, object]] = retry_operation(
        lambda: session.get_json("/lab_miseq_pipelines?version=" + pipeline_version),
        f"Finding pipeline with version {pipeline_version}"
    )
    rowcount: int = len(pipelines)
    if rowcount == 0:
        raise RuntimeError(
            "No pipeline found with version {!r}.".format(pipeline_version))
    if rowcount != 1:
        raise RuntimeError("Found {} pipelines with version {!r}.".format(
            rowcount, pipeline_version))
    first_pipeline = pipelines[0]
    pipeline_id = first_pipeline.get('id')
    if pipeline_id is None:
        raise RuntimeError("Pipeline record is missing 'id' field.")
    return pipeline_id


def load_ok_sample_regions(result_folder: str) -> Set[Tuple[str, str, str]]:
    ok_sample_regions: Set[Tuple[str, str, str]] = set()
    coverage_file: str = os.path.join(result_folder, 'coverage_scores.csv')
    with open(coverage_file, "r") as f:
        reader = csv.DictReader(f)
        for row in reader:
            if row['on.score'] == '4':
                ok_sample_regions.add(
                    (row['sample'], row['region'], row['q.cut']))

    return ok_sample_regions


def process_folder(item: Tuple[Path, PipelineType], qai_server: str, qai_user: str, qai_password: str, pipeline_version: str) -> None:
    result_folder: Path
    pipeline_group: PipelineType
    result_folder, pipeline_group = item

    def read_sample_sheet_with_retry():
        run_path: Path = Path(result_folder).parent.parent
        return sample_sheet_parser.read_sample_sheet_and_overrides(run_path / 'SampleSheet.csv')

    # Read sample sheet with retry for disk operations
    sample_sheet: Dict[str, object] = retry_operation(
        read_sample_sheet_with_retry,
        f"Reading sample sheet for {result_folder}"
    )

    experiment_name = sample_sheet.get("Experiment Name")
    if experiment_name is None:
        raise RuntimeError("Sample sheet is missing 'Experiment Name' field.")
    if not isinstance(experiment_name, str):
        raise RuntimeError("'Experiment Name' field is not a string.")

    with qai_helper.Session() as session:
        retry_qai_login(session, qai_server, qai_user, qai_password, f"{result_folder}")
        run = retry_find_run(session, experiment_name)

        # PROVIRAL
        #
        # Proviral does not need its own done-marker or its own pass through
        # upload_loop. By the time this runs, done_all_processing exists, and
        # kive_watcher.check_completed_folders only touches that flag once
        # every active pipeline group -- PROVIRAL included -- has been collated
        # into this same Results/version_<v>/ tree. So proviral/table_precursor.csv
        # is already here, and the existing once-per-version-folder pass is the
        # right place to upload it. Adding a second pass would mean a second
        # done-marker, a second scan, and a second failure mode, in exchange for
        # nothing.
        #
        # The guard is the file's existence rather than the pipeline group,
        # because this function is called with PipelineType.MAIN for every
        # version folder and Proviral only runs for NFL-project samples. A run
        # with no Proviral results has no proviral/ subfolder, and that is a
        # normal outcome, not a failure to report.
        if pipeline_group == PipelineType.PROVIRAL:
            upload_proviral_tables(session, result_folder, run)
            upload_proviral_artifacts(session, result_folder, str(run['id']), retry_operation)
        elif proviral_result_file(result_folder).is_file():
            upload_proviral_tables(session, result_folder, run)
            upload_proviral_artifacts(session, result_folder, str(run['id']), retry_operation)

        # DENOVO
        if pipeline_group in (PipelineType.DENOVO_MAIN,
                              PipelineType.DENOVO_MIDI,
                              PipelineType.DENOVO_RESISTANCE):
            # Do nothing
            pass
        # REMAPPED
        elif pipeline_group == PipelineType.MAIN:
            retry_operation(
                lambda: process_remapped(result_folder, session, run, pipeline_version),
                f"Processing remapped data for {result_folder}"
            )
        # Anything else has no QAI upload step.
        else:
            pass


def process_remapped(result_folder: Path, session: Session, run: Run, pipeline_version: str) -> None:
    logger.info('Uploading data to Oracle from {}'.format(result_folder))
    result_folder = Path(result_folder)
    collated_conseqs: Path = result_folder / 'conseq.csv'
    collated_counts: Path = result_folder / 'remap_counts.csv'
    cascade: Path = result_folder / 'cascade.csv'
    coverage_scores: Path = result_folder / 'coverage_scores.csv'
    run_path: Path = result_folder.parent.parent

    def read_sample_sheet_with_retry():
        return sample_sheet_parser.read_sample_sheet_and_overrides(run_path / 'SampleSheet.csv')

    def read_conseqs_with_retry():
        with open(collated_conseqs) as f:
            return build_conseqs(f, run['runname'], sample_sheet)

    def upload_with_retry():
        with open(coverage_scores) as f, \
                open(collated_counts) as f2, \
                open(cascade) as f3:
            upload_review_to_qai(f, f2, f3, run, sample_sheet, conseqs, session,
                                 pipeline_version)

    # Read sample sheet with retry
    sample_sheet: Dict[str, object] = retry_operation(
        read_sample_sheet_with_retry,
        f"Reading sample sheet for {result_folder}"
    )

    # Read conseqs with retry
    conseqs: List[Dict[str, object]] = retry_operation(
        read_conseqs_with_retry,
        f"Reading conseqs file for {result_folder}"
    )

    # Upload to QAI with retry
    retry_operation(
        upload_with_retry,
        f"Uploading to QAI for {result_folder}"
    )

    logger.info('Remapped upload success!')


def scan_qai_done_flags(raw_data_folder: Path, pipeline_version: str) -> Sequence[Path]:
    """Find version folders with done_all_processing set and not yet uploaded to QAI."""
    pattern = f"MiSeq/runs/*/Results/version_{pipeline_version}/done_all_processing"
    version_folders: list[Path] = []
    for done_flag in raw_data_folder.glob(pattern):
        version_folder = done_flag.parent
        if not (version_folder / 'done_qai_upload').exists():
            version_folders.append(version_folder)
    return sorted(version_folders)


def upload_loop(qai_server: str, qai_user: str, qai_password: str, pipeline_version: str,
                raw_data_folder: Path, wait: bool = True, retry: bool = True) -> None:

    # Check if `qai_server` is a valid URL.
    parsed_url = urlparse(qai_server)
    if not (parsed_url.scheme and parsed_url.netloc):
        raise ValueError(f"Invalid QAI server URL: {qai_server}")

    attempt_count = 0
    start_time = None
    while True:
        try:
            next_scan = datetime.now() + FOLDER_SCAN_INTERVAL
            results_paths = scan_qai_done_flags(raw_data_folder, pipeline_version)
            if not results_paths:
                logger.info('No runs pending QAI upload.')

            for results_path in results_paths:
                done_qai_flag = results_path / 'done_qai_upload'
                coverage_scores = results_path / 'coverage_scores.csv'
                proviral_file = proviral_result_file(results_path)

                def check_uploadable_files():
                    """Which of this folder's QAI uploads have anything to do.

                    The two are independent. coverage_scores.csv gates the
                    remapped upload; proviral/table_precursor.csv gates the
                    Proviral upload. Deciding both from the coverage file alone
                    would silently skip Proviral for any run whose remapped
                    output is missing, and a skipped Proviral upload is exactly
                    the silent-failure mode this path is being fixed to remove.
                    """
                    return coverage_scores.exists(), proviral_file.is_file()

                has_coverage_file, has_proviral_file = retry_operation(
                    check_uploadable_files,
                    f"Checking upload inputs for {results_path}",
                )

                if has_coverage_file or has_proviral_file:
                    try:
                        process_folder((results_path, PipelineType.MAIN),
                                       qai_server, qai_user, qai_password,
                                       pipeline_version)
                        status = 'succeeded'
                    except Exception:
                        logger.error("QAI upload failed for %s", results_path, exc_info=True)
                        status = 'failed'
                else:
                    logger.debug("Skipping QAI upload for %s (no coverage_scores.csv "
                                 "and no proviral/table_precursor.csv)", results_path)
                    status = 'skipped'

                def write_done_flag():
                    disk_operations.write_text(done_qai_flag, status)

                retry_operation(write_done_flag, f"Writing done_qai_upload flag for {results_path}")

            attempt_count = 0
            start_time = None
            if not wait:
                break
            while wait and datetime.now() < next_scan:
                sleep(SLEEP_SECONDS)
        except Exception:
            if not retry:
                raise
            from micall.monitor.kive_watcher import wait_for_retry

            attempt_count += 1
            if start_time is None:
                start_time = datetime.now()

            elapsed = datetime.now() - start_time
            if elapsed >= MAXIMUM_RETRY_TIME:
                logger.error(
                    'upload_loop failed after %s of retrying; giving up.',
                    elapsed,
                    exc_info=True,
                )
                raise

            wait_for_retry(attempt_count, start_time)


def main() -> None:
    args = parse_args()

    if args.quiet:
        logger.setLevel(logging.ERROR)
    elif args.verbose:
        logger.setLevel(logging.INFO)
    elif args.debug:
        logger.setLevel(logging.DEBUG)
    else:
        logger.setLevel(logging.WARN)

    logging.basicConfig(level=logger.level)

    process_folder((args.result_folder, args.pipeline_group),
                   args.qai_server,
                   args.qai_user,
                   args.qai_password,
                   args.pipeline_version)

    logger.info('Completed upload to Oracle.')


if __name__ == "__main__":
    main()
