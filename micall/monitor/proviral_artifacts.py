"""Submit one immutable Proviral snapshot, including its original artifacts."""
import csv
import hashlib
import io
import json
import logging
import tarfile
import tempfile
import zipfile
from collections import defaultdict
from pathlib import Path

from micall.monitor.qai_helper import QaiRequestRejected, check_response

LOGGER = logging.getLogger(__name__)
MAX_ARCHIVE_BYTES = 256 * 1024 * 1024
MAX_EXPANDED_BYTES = 1024 * 1024 * 1024
MAX_FILES = 10_000
MAX_SUMMARY_BYTES = 16 * 1024 * 1024
SUMMARY_NAME = '_qai_summary.json'
REQUIRED_FILES = {'table_precursor.csv', 'outcome_summary.csv'}


def csv_rows(stream, required):
    reader = csv.DictReader(stream, strict=True)
    fields = reader.fieldnames or []
    if not required.issubset(fields) or len(set(fields)) != len(fields):
        raise ValueError('Missing or duplicate Proviral CSV fields')
    for row in reader:
        if None in row or None in row.values():
            raise ValueError('Malformed Proviral CSV row')
        yield row


def contig_metrics(result_folder):
    path = result_folder / 'denovo' / 'unstitched_contigs.csv'
    if not path.is_file():
        return None
    lengths = defaultdict(list)
    with path.open(newline='') as source:
        for row in csv_rows(source, {'sample', 'contig'}):
            if not row['sample'].strip() or not row['contig']:
                raise ValueError('Empty assembly sample or contig')
            lengths[row['sample'].strip()].append(len(row['contig']))
    return lengths


def sample_summaries(archive, metrics):
    def read(name, required):
        with archive.open(name) as source, io.TextIOWrapper(source, encoding='utf-8-sig', newline='') as text:
            yield from csv_rows(text, required)

    summaries = {}
    for row in read('table_precursor.csv', {'sample', 'sequence', 'MyVerdict'}):
        sample = row['sample'].strip()
        if not sample or sample in summaries:
            raise ValueError('Empty or duplicate Proviral sample')
        defect = row['MyVerdict'].strip()
        summary = {'sample': sample, 'record_type': 'sample_summary',
                   'verdict': 'Intact' if defect == 'Intact' else 'Defective' if defect else ''}
        if defect and defect != 'Intact':
            summary['main_defect'] = defect
        for key in ('cfeproviral_version', 'cfeintact_version', 'micall_version'):
            if row.get(key):
                summary[key] = row[key]
        summaries[sample] = summary

    analysed = set(summaries)
    seen = set()
    passed = set()
    for row in read('outcome_summary.csv', {'sample', 'passed', 'error'}):
        sample = row['sample'].strip()
        if not sample or sample in seen:
            raise ValueError('Empty or duplicate Proviral QC sample')
        seen.add(sample)
        if row['passed'] == 'True':
            passed.add(sample)
        elif row['passed'] == 'False':
            error = row['error'].strip()
            if not error or len(error) > 96 or sample in summaries:
                raise ValueError('Invalid Proviral QC failure')
            summaries[sample] = {'sample': sample, 'record_type': 'sample_summary',
                                 'verdict': f'QC: {error}'}
        else:
            raise ValueError('Unknown Proviral QC status')
    if passed != analysed:
        raise ValueError('Proviral outcome summary disagrees with table_precursor samples')

    for sample, summary in sorted(summaries.items()):
        if metrics is not None:
            lengths = metrics.get(sample, [])
            summary.update(contig_count=len(lengths), contig_lengths=','.join(map(str, lengths)))
        yield summary


def create_proviral_artifact_archive(result_folder: Path, destination: Path) -> tuple[list[str], int]:
    folder = result_folder / 'proviral'
    if not folder.is_dir() or folder.is_symlink():
        raise ValueError('Missing or invalid Proviral directory')
    included: set[str] = set()
    expanded = 0
    with zipfile.ZipFile(destination, 'w') as archive:
        def add(name, source, size):
            nonlocal expanded
            if (not name or any(part in ('', '.', '..') for part in name.split('/'))
                    or any(c in name for c in ('\\', '\x00', '\r', '\n'))
                    or (len(name) > 1 and name[1] == ':') or len(name.encode()) > 500):
                raise ValueError('Unsafe Proviral artifact filename')
            if name in included or len(included) >= MAX_FILES:
                raise ValueError('Duplicate or too many Proviral artifacts')
            expanded += size
            if expanded > MAX_EXPANDED_BYTES:
                raise ValueError('Proviral artifacts exceed expanded size limit')
            # Fixed timestamps and permissions make unchanged inputs replayable.
            info = zipfile.ZipInfo(name)
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o600 << 16
            with archive.open(info, 'w') as target:
                remaining = size
                while remaining:
                    block = source.read(min(remaining, 1024 * 1024))
                    if not block:
                        raise ValueError('Truncated Proviral artifact')
                    target.write(block)
                    remaining -= len(block)
                if source.read(1):
                    raise ValueError('Proviral artifact changed during upload preparation')
            included.add(name)
            if destination.stat().st_size > MAX_ARCHIVE_BYTES:
                raise ValueError('Proviral archive exceeds compressed size limit')

        for source in sorted(folder.rglob('*')):
            if source.is_symlink():
                raise ValueError('Symlink in Proviral artifacts')
            if not source.is_file():
                continue
            name = source.relative_to(folder).as_posix()
            if name == SUMMARY_NAME:
                raise ValueError('Reserved Proviral artifact filename')
            if source.name.startswith('detailed_results') and tarfile.is_tarfile(source):
                with tarfile.open(source, 'r:*') as tar:
                    for member in tar:
                        if member.isdir():
                            continue
                        if not member.isfile():
                            raise ValueError('Invalid detailed_results tar member')
                        member_name = member.name.removeprefix('detailed_results/')
                        stream = tar.extractfile(member)
                        if stream is None:
                            raise ValueError('Missing detailed_results tar member')
                        with stream:
                            add('detailed_results/' + member_name, stream, member.size)
            else:
                with source.open('rb') as stream:
                    add(name, stream, source.stat().st_size)

        if not REQUIRED_FILES.issubset(included):
            raise ValueError('Both Proviral source CSVs are required')
        rows = list(sample_summaries(archive, contig_metrics(result_folder)))
        manifest = json.dumps(rows, sort_keys=True, separators=(',', ':')).encode()
        if len(manifest) > MAX_SUMMARY_BYTES:
            raise ValueError('Proviral summary exceeds size limit')
        add(SUMMARY_NAME, io.BytesIO(manifest), len(manifest))

    if destination.stat().st_size > MAX_ARCHIVE_BYTES:
        raise ValueError('Proviral archive exceeds compressed size limit')
    return sorted(included - {SUMMARY_NAME}), len(rows)


def upload_proviral(session, result_folder: Path, run_id: str, retry_operation) -> None:
    with tempfile.TemporaryDirectory(prefix='micall-proviral-') as tmp:
        bundle = Path(tmp) / 'proviral.zip'
        names, count = create_proviral_artifact_archive(result_folder, bundle)
        with bundle.open('rb') as source:
            digest = hashlib.file_digest(source, 'sha256').hexdigest()

        def attempt():
            with bundle.open('rb') as source:
                response = session.post(
                    session.qai_path + '/proviral/upload',
                    params={'lab_miseq_run_id': run_id}, data=source,
                    headers={'Content-Type': 'application/zip', 'Accept': 'application/json',
                             'X-Content-SHA256': digest},
                    timeout=600, allow_redirects=False)
            check_response(response, '/proviral/upload')
            try:
                reply = response.json()
            except ValueError:
                raise QaiRequestRejected('Invalid Proviral upload receipt') from None
            if (response.status_code != 200 or not isinstance(reply, dict)
                    or str(reply.get('lab_miseq_run_id')) != run_id
                    or type(reply.get('rows_expected')) is not int
                    or reply['rows_expected'] != count
                    or reply.get('import_state') != 'complete'
                    or reply.get('files') != names or reply.get('sha256') != digest):
                raise QaiRequestRejected('QAI did not confirm the complete Proviral snapshot')

        retry_operation(attempt, 'Uploading Proviral snapshot')
        LOGGER.info('Uploaded %d Proviral samples and %d artifacts for run %s', count, len(names), run_id)
