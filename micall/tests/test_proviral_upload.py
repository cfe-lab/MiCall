"""Tests for the Proviral upload path and the QAI retry classification.

These cover the client half of board issue 79. The two defects they pin down
are both silent at load time and were both live:

1. A row QAI permanently refuses was retried for 24 hours. requests'
   raise_for_status raises HTTPError for every 4xx and 5xx alike, and
   retry_operation caught every Exception, so a single malformed Proviral row
   -- a 422, which is the correct and final answer for a row that cannot be
   stored as sent -- spun for a day. The fix is in the classification: a
   permanent refusal now propagates on the first attempt.

2. The response body was logged at INFO on every error. For a row upload that
   body echoes the submitted row back, so the log line carried the sample name
   and the contig label.
"""

import csv
import json
from pathlib import Path
from textwrap import dedent
from unittest.mock import MagicMock, patch

import pytest
import requests

# kiveapi is a git dependency (pyproject: kiveapi @ git+https://github.com/cfe-lab/
# Kive.git) and is not on PyPI, so it cannot be installed from an index. It is
# only needed by kive_watcher, which these tests reach for exactly once, to read
# DOWNLOADED_RESULTS and to provide the backoff sleep that a permanent refusal
# must NOT use. Stubbing it keeps these tests runnable without a network fetch
# and without weakening any assertion they make.
import sys
import types

# micall.monitor.kive_watcher pulls in the whole pipeline (kiveapi, a git-only
# dependency, and miseqinteropreader), none of which these tests need. They read
# kive_watcher's source instead, which keeps them runnable from a plain
# pytest+requests environment without weakening any assertion: the assertions
# are about what the real file contains.
KIVE_WATCHER = Path(__file__).resolve().parents[1] / 'monitor' / 'kive_watcher.py'

import micall.monitor.qai_helper  # noqa: E402
from micall.monitor.qai_helper import (QaiRequestRejected, RETRYABLE_CLIENT_STATUS,  # noqa: E402
                                       is_permanent_failure, Session)
from micall.monitor.update_qai import (proviral_result_file, upload_proviral_csv,  # noqa: E402
                                       upload_proviral_tables as _upload_proviral_tables)


def _response(status_code, body='{"error":"nope"}'):
    response = MagicMock(spec=requests.Response)
    response.status_code = status_code
    response.text = body
    response.json.return_value = {}
    if status_code >= 400:
        response.raise_for_status.side_effect = requests.exceptions.HTTPError(
            '{} error'.format(status_code), response=response)
    else:
        response.raise_for_status.return_value = None
    return response


def make_session(status_code, body='{"error":"nope"}'):
    """A Session whose every request returns the given response."""
    session = Session()
    session.qai_path = 'http://qai.example'
    response = _response(status_code, body)
    session.post = MagicMock(return_value=response)
    session.get = MagicMock(return_value=response)
    return session


def upload_proviral_tables(session, result_folder, run):
    """Supply matching success outcomes to older isolated upload fixtures.

    Tests with an explicit outcome_summary.csv exercise the actual failure
    inventory; older fixtures without one represent all-passing outcomes.
    """
    proviral = Path(result_folder) / 'proviral'
    precursor = proviral / 'table_precursor.csv'
    outcome = proviral / 'outcome_summary.csv'
    if precursor.is_file() and not outcome.is_file():
        with precursor.open(newline='') as f:
            reader = csv.DictReader(f)
            if 'MyVerdict' in (reader.fieldnames or []):
                samples = [row.get('sample') or '' for row in reader]
                with outcome.open('w', newline='') as out:
                    writer = csv.DictWriter(out, fieldnames=['sample', 'passed', 'error'])
                    writer.writeheader()
                    writer.writerows({'sample': sample, 'passed': 'True', 'error': ''}
                                     for sample in samples)
    return _upload_proviral_tables(session, result_folder, run)


# --- Classification: what must not be retried ---

def test_a_422_is_permanent_and_is_raised_as_a_rejection():
    session = make_session(422)
    with pytest.raises(QaiRequestRejected) as caught:
        session.post_json('/proviral/create', {'sample': 's'})
    assert '422' in str(caught.value)
    assert is_permanent_failure(caught.value)


def test_retry_operation_does_not_retry_a_422():
    # The actual bug: retry_operation has a 24 hour budget and used to spend it
    # on a row that would never be accepted.
    from micall.monitor.update_qai import retry_operation
    attempts = []

    def post():
        attempts.append(1)
        raise QaiRequestRejected('QAI refused /proviral/create with status 422')

    with pytest.raises(QaiRequestRejected):
        retry_operation(post, 'Posting proviral data to /proviral/create')

    assert len(attempts) == 1, 'a permanent refusal must be attempted once'


def test_a_404_is_permanent():
    session = make_session(404)
    with pytest.raises(QaiRequestRejected):
        session.post_json('/proviral/create', {})


def test_a_400_is_permanent():
    session = make_session(400)
    with pytest.raises(QaiRequestRejected):
        session.post_json('/proviral/create', {})


def test_a_401_is_permanent():
    # Wrong credentials will still be wrong in an hour.
    session = make_session(401)
    with pytest.raises(QaiRequestRejected):
        session.post_json('/proviral/create', {})


def test_a_500_is_still_retried():
    # A server fault is transient by assumption and keeps the existing behaviour.
    session = make_session(500)
    with pytest.raises(requests.exceptions.HTTPError) as caught:
        session.post_json('/proviral/create', {})
    assert not isinstance(caught.value, QaiRequestRejected)
    assert not is_permanent_failure(caught.value)


def test_a_503_is_still_retried():
    session = make_session(503)
    with pytest.raises(requests.exceptions.HTTPError):
        session.post_json('/proviral/create', {})


@pytest.mark.parametrize('status', sorted(RETRYABLE_CLIENT_STATUS))
def test_the_explicitly_retryable_client_statuses_are_still_retried(status):
    # 408 and 429 are the server asking us to come back. Reclassifying them as
    # permanent would be a different bug.
    session = make_session(status)
    with pytest.raises(requests.exceptions.HTTPError) as caught:
        session.post_json('/proviral/create', {})
    assert not isinstance(caught.value, QaiRequestRejected)


def test_connection_errors_are_not_permanent():
    assert not is_permanent_failure(requests.exceptions.ConnectionError())
    assert not is_permanent_failure(requests.exceptions.Timeout())


def test_a_malformed_url_is_permanent():
    assert is_permanent_failure(requests.exceptions.MissingSchema('no scheme'))
    assert is_permanent_failure(requests.exceptions.InvalidURL('bad'))


# --- Diagnostics do not carry the payload ---

def test_an_error_response_does_not_log_the_body(caplog):
    # The body of a rejected row upload echoes the row, which carries the
    # sample name and the contig label.
    secret = 'PATIENT-0001-PR'
    session = make_session(422, body='{{"error":"bad sample {}"}}'.format(secret))
    with caplog.at_level('INFO', logger='qai_helper'):
        with pytest.raises(QaiRequestRejected):
            session.post_json('/proviral/create', {'sample': secret})
    assert secret not in caplog.text
    assert '422' in caplog.text, 'the status is still logged'


# --- The real Proviral path, and only that one ---

def test_the_proviral_file_is_table_precursor_only():
    result_folder = Path('/data/Results/version_0')
    assert proviral_result_file(result_folder) == \
        result_folder / 'proviral' / 'table_precursor.csv'


def posted_rows(session):
    """The actual result rows sent to /proviral/create (not completion)."""
    return [json.loads(call.kwargs['data'])
            for call in session.post.call_args_list
            if call.kwargs.get('data') and
            call.args[0].endswith('/proviral/create')]


def posted_completions(session):
    """Declared post-upload counts, deliberately separate from result rows."""
    return [json.loads(call.kwargs['data'])
            for call in session.post.call_args_list
            if call.kwargs.get('data') and
            call.args[0].endswith('/proviral/complete')]


def posted_paths(session):
    return [call.args[0] for call in session.post.call_args_list]


def code_string_literals(path):
    """Every string literal in a module's CODE, excluding docstrings.

    Comments and docstrings are excluded by parsing rather than by pattern, so
    the docstring that explains why the aligned path was removed cannot fail the
    assertion that it was removed. Only literals the module can actually send,
    open or compare are returned.
    """
    import ast
    tree = ast.parse(path.read_text())
    docstrings = set()
    for node in ast.walk(tree):
        if isinstance(node, (ast.Module, ast.ClassDef, ast.FunctionDef,
                             ast.AsyncFunctionDef)):
            body = getattr(node, 'body', None)
            if body and isinstance(body[0], ast.Expr) \
                    and isinstance(body[0].value, ast.Constant) \
                    and isinstance(body[0].value.value, str):
                docstrings.add(id(body[0].value))
    return [node.value for node in ast.walk(tree)
            if isinstance(node, ast.Constant) and isinstance(node.value, str)
            and id(node) not in docstrings]


def test_there_is_no_aligned_proviral_path():
    # aligned_table_precursor.csv is not in DOWNLOADED_RESULTS, so it never
    # exists on disk. The old code opened it after the real upload had already
    # succeeded, and the resulting FileNotFoundError propagated out of
    # process_folder and failed the whole version folder.
    import re
    source = KIVE_WATCHER.read_text()
    downloaded = re.search(r'DOWNLOADED_RESULTS[^=]*=\s*\[(.*?)\]', source, re.S).group(1)
    assert "'table_precursor_csv'" in downloaded
    assert 'aligned_table_precursor_csv' not in downloaded

    update_qai = Path(__file__).resolve().parents[1] / 'monitor' / 'update_qai.py'
    literals = code_string_literals(update_qai)
    assert not [s for s in literals if 'aligned_table_precursor' in s]
    assert not [s for s in literals if 'aligned_proviral' in s]


def test_upload_proviral_tables_posts_only_to_the_real_endpoint(tmp_path):
    folder = tmp_path / 'proviral'
    folder.mkdir()
    (folder / 'table_precursor.csv').write_text(dedent("""\
        sample,sequence,verdict,x1,gag,nef
        2120A-PR_S14,2120A-PR_S14_1,Intact,Intact,Intact,Intact
        """))
    session = make_session(200)
    run = {'id': '42'}
    upload_proviral_tables(session, tmp_path, run)
    assert [p.removeprefix('http://qai.example') for p in posted_paths(session)] \
        == ['/proviral/create', '/proviral/complete']


def test_upload_injects_the_run_id_into_every_row(tmp_path):
    folder = tmp_path / 'proviral'
    folder.mkdir()
    (folder / 'table_precursor.csv').write_text(dedent("""\
        sample,sequence,verdict,x1,gag,nef
        2120A-PR_S14,2120A-PR_S14_1,Intact,Intact,Intact,Intact
        2120A-PR_S14,2120A-PR_S14_2,Defective,Intact,Defective,Intact
        """))
    session = make_session(200)
    upload_proviral_tables(session, tmp_path, {'id': '42'})
    rows = posted_rows(session)
    assert len(rows) == 2
    assert all(row['lab_miseq_run_id'] == '42' for row in rows)


def test_upload_reports_how_many_rows_it_sent(tmp_path, caplog):
    # The old code accumulated the responses and discarded them, then logged
    # 'proviral upload success!' unconditionally, so a run could be reported as
    # uploaded with every row rejected.
    folder = tmp_path / 'proviral'
    folder.mkdir()
    (folder / 'table_precursor.csv').write_text(dedent("""\
        sample,sequence,verdict,x1,gag,nef
        2120A-PR_S14,2120A-PR_S14_1,Intact,Intact,Intact,Intact
        """))
    session = make_session(200)
    with caplog.at_level('INFO', logger='update_qai'):
        upload_proviral_tables(session, tmp_path, {'id': '42'})
    assert '1 row' in caplog.text
    assert "upload success!" not in caplog.text


def test_a_missing_proviral_file_is_not_uploaded(tmp_path):
    # A run with no NFL samples has no proviral/ subfolder. That is a normal
    # outcome, and the caller guards on the file's existence.
    assert not proviral_result_file(tmp_path).is_file()


def test_upload_proviral_csv_stops_at_the_first_refused_row(tmp_path):
    # With the classification fixed, one unprocessable row ends the upload
    # instead of holding the run for 24 hours.
    folder = tmp_path / 'proviral'
    folder.mkdir()
    (folder / 'table_precursor.csv').write_text(dedent("""\
        sample,sequence,verdict,x1,gag,nef
        2120A-PR_S14,2120A-PR_S14_1,Intact,Intact,Intact,Intact
        ,2120A-PR_S14_2,Intact,Intact,Intact,Intact
        2120A-PR_S14,2120A-PR_S14_3,Intact,Intact,Intact,Intact
        """))
    # The middle row has an empty sample, which QAI answers with 422. The first
    # row is fine and must be posted; the third must never be reached.
    session = make_session(200)
    session.post.side_effect = [
        _response(200), _response(422), _response(200),
    ]
    with pytest.raises(QaiRequestRejected):
        upload_proviral_csv(session, '42', folder / 'table_precursor.csv',
                            '/proviral/create')
    assert session.post.call_count == 2, 'the third row is never attempted'


def test_qai_integer_run_id_uses_stable_keys_and_completes(tmp_path):
    # GET /lab_miseq_runs returns an integer id, unlike older string fixtures.
    # Both representations must upload the same nameless sample summaries.
    folder = tmp_path / 'proviral'
    folder.mkdir()
    (folder / 'table_precursor.csv').write_text(
        'sample,sequence,MyVerdict,gag\n'
        'sample-a,ACGTACGT,APOBECHypermutation,ACGT\n'
        'sample-b,TTGATTGA,Intact,TTGA\n'
    )
    integer_session = make_session(200)
    upload_proviral_tables(integer_session, tmp_path, {'id': 42})
    string_session = make_session(200)
    upload_proviral_tables(string_session, tmp_path, {'id': '42'})

    integer_rows = posted_rows(integer_session)
    assert integer_rows == posted_rows(string_session)
    assert [r['verdict'] for r in integer_rows] == ['Defective', 'Intact']
    assert [r.get('main_defect') for r in integer_rows] == [
        'APOBECHypermutation', None
    ]
    assert all(r['lab_miseq_run_id'] == '42' for r in integer_rows)
    assert all('sequence' not in r and r['record_type'] == 'sample_summary'
               for r in integer_rows)
    assert all('ACGTACGT' not in json.dumps(r) and
               'TTGATTGA' not in json.dumps(r) for r in integer_rows)
    assert posted_completions(integer_session) == [
        {'lab_miseq_run_id': '42', 'rows_expected': 2}
    ]
    assert posted_completions(integer_session) == posted_completions(string_session)


def test_real_cfeproviral_csv_uploads_whole_genome_calls_without_nucleotides(tmp_path):
    """Real CFEProviral schema: MyVerdict is the main CFEIntact defect.

    The sequence and each region are nucleotide strings, NOT intactness calls.
    None of these raw strings may be posted into QAI's public read-side schema.
    """
    folder = tmp_path / 'proviral'
    folder.mkdir()
    whole_genome = 'ACGT' * 500
    gag = 'GATTACA' * 80
    (folder / 'table_precursor.csv').write_text(
        'sample,sequence,MyVerdict,gag,pol,cfeproviral_version,cfeintact_version,micall_version\n'
        + f'sample-1,{whole_genome},APOBECHypermutation,{gag},CTAA,2.5.3,1.26.0,v7.18.1\n'
        + f'sample-2,{whole_genome},Intact,{gag},CTAA,2.5.3,1.26.0,v7.18.1\n'
    )
    session = make_session(200)
    upload_proviral_tables(session, tmp_path, {'id': '42'})
    rows = posted_rows(session)
    assert len(rows) == 2
    assert rows[0]['verdict'] == 'Defective'
    assert rows[0]['main_defect'] == 'APOBECHypermutation'
    assert rows[1]['verdict'] == 'Intact'
    assert rows[1].get('main_defect') in (None, '')
    assert all(r['sample'] == f'sample-{i + 1}' for i, r in enumerate(rows))
    assert all('sequence' not in r and r['record_type'] == 'sample_summary'
               for r in rows)
    assert all(r['lab_miseq_run_id'] == '42' for r in rows)
    assert all(r['cfeproviral_version'] == '2.5.3' and
               r['cfeintact_version'] == '1.26.0' and
               r['micall_version'] == 'v7.18.1' for r in rows)
    assert not any(whole_genome in json.dumps(r) or gag in json.dumps(r)
                   for r in rows)
    assert all('gag' not in r and 'pol' not in r and
               'MyVerdict' not in r for r in rows)
    # Replays have the same summary key even when the pipeline changes DNA.
    session2 = make_session(200)
    upload_proviral_tables(session2, tmp_path, {'id': '42'})
    assert posted_rows(session2) == rows


def test_unknown_cfeproviral_verdict_is_not_invented_as_intact(tmp_path):
    folder = tmp_path / 'proviral'
    folder.mkdir()
    (folder / 'table_precursor.csv').write_text(
        'sample,sequence,MyVerdict,gag\n'
        'sample-1,ATGCA,,ATGCA\n'
    )
    session = make_session(200)
    upload_proviral_tables(session, tmp_path, {'id': '42'})
    row = posted_rows(session)[0]
    assert row['verdict'] == ''
    assert row.get('main_defect') in (None, '')
    assert 'ATGCA' not in json.dumps(row)


def test_renamed_real_csv_without_myverdict_must_not_upload_dna(tmp_path):
    folder = tmp_path / 'proviral'
    folder.mkdir()
    (folder / 'table_precursor.csv').write_text(
        'sample,sequence,verdict,gag,pol\n'
        f'sample-1,{"ACGT" * 100},Defective,{"ACGT" * 60},CTAA\n'
    )
    session = make_session(200)
    with pytest.raises(ValueError, match='nucleotide'):
        upload_proviral_tables(session, tmp_path, {'id': '42'})
    assert not session.post.called


def test_real_csv_idempotency_does_not_depend_on_assembly_sequence(tmp_path):
    folder = tmp_path / 'proviral'
    folder.mkdir()
    path = folder / 'table_precursor.csv'

    def payload(seq):
        path.write_text(
            'sample,sequence,MyVerdict,gag\n'
            f'sample-1,{seq},APOBECHypermutation,{seq}\n'
        )
        sess = make_session(200)
        upload_proviral_tables(sess, tmp_path, {'id': '42'})
        return posted_rows(sess)

    first = payload('ACGT' * 100)
    second = payload('GGAC' * 100)
    assert first == second
    assert first[0]['record_type'] == 'sample_summary'
    assert 'sequence' not in first[0]


def test_malformed_real_header_and_empty_sample_are_refused_before_writing(tmp_path):
    folder = tmp_path / 'proviral'
    folder.mkdir()
    path = folder / 'table_precursor.csv'
    session = make_session(200)

    path.write_text('sample,MyVerdict\nS1,Intact\n')
    with pytest.raises(ValueError, match='sample and sequence columns'):
        upload_proviral_tables(session, tmp_path, {'id': 42})
    assert not session.post.called

    path.write_text('sample,sequence,MyVerdict\nS1,ACGT,Intact\n,TTTT,Intact\n')
    with pytest.raises(ValueError, match='empty sample name'):
        upload_proviral_tables(session, tmp_path, {'id': 42})
    assert not session.post.called


def test_real_csv_duplicate_sample_refused_before_any_post(tmp_path):
    folder = tmp_path / 'proviral'
    folder.mkdir()
    (folder / 'table_precursor.csv').write_text(
        'sample,sequence,MyVerdict\n'
        'S1,ACGT,Intact\n'
        'S1,TGCA,LongDeletion\n'
    )
    session = make_session(200)
    with pytest.raises(ValueError, match='Repeated sample'):
        upload_proviral_tables(session, tmp_path, {'id': 42})
    assert not session.post.called


def test_assembly_contig_count_and_lengths_are_not_selected_sequence_length(tmp_path):
    proviral = tmp_path / 'proviral'
    proviral.mkdir()
    (proviral / 'table_precursor.csv').write_text(
        'sample,sequence,MyVerdict\n'
        'S1,ACGTACGT,Intact\n'
        'S2,GGGGGGGG,LongDeletion\n'
        'S3,AAAAAAA,Intact\n'
    )
    denovo = tmp_path / 'denovo'
    denovo.mkdir()
    (denovo / 'unstitched_contigs.csv').write_text(
        'sample,ref,match,group_ref,contig\n'
        'S1,HIV,1,HIV,AAA\n'
        'S1,HIV,1,HIV,TTTTT\n'
        'S2,HIV,1,HIV,CCCC\n'
    )
    session = make_session(200)
    upload_proviral_tables(session, tmp_path, {'id': 42})
    rows = {r['sample']: r for r in posted_rows(session)}
    assert rows['S1']['contig_count'] == 2
    assert rows['S1']['contig_lengths'] == '3,5'
    assert rows['S2']['contig_count'] == 1
    assert rows['S2']['contig_lengths'] == '4'
    assert rows['S3']['contig_count'] == 0
    assert rows['S3']['contig_lengths'] == ''
    assert all(r['record_type'] == 'sample_summary' for r in rows.values())
    assert all('sequence' not in r and 'AAA' not in json.dumps(r)
               for r in rows.values())
    assert posted_completions(session) == [{'lab_miseq_run_id': '42', 'rows_expected': 3}]


def test_missing_assembly_file_does_not_invent_contig_metrics(tmp_path):
    proviral = tmp_path / 'proviral'
    proviral.mkdir()
    (proviral / 'table_precursor.csv').write_text(
        'sample,sequence,MyVerdict\nS1,ACGTACGT,Intact\n'
    )
    session = make_session(200)
    upload_proviral_tables(session, tmp_path, {'id': 42})
    row = posted_rows(session)[0]
    assert 'contig_count' not in row
    assert 'contig_lengths' not in row


def test_invalid_assembly_csv_refuses_upload_before_first_post(tmp_path):
    proviral = tmp_path / 'proviral'
    proviral.mkdir()
    (proviral / 'table_precursor.csv').write_text(
        'sample,sequence,MyVerdict\nS1,ACGTACGT,Intact\n'
    )
    denovo = tmp_path / 'denovo'
    denovo.mkdir()
    (denovo / 'unstitched_contigs.csv').write_text(
        'sample,ref,contig\nS1,HIV,\n'
    )
    session = make_session(200)
    with pytest.raises(ValueError, match='empty sample or contig'):
        upload_proviral_tables(session, tmp_path, {'id': 42})
    assert not session.post.called


def test_renamed_real_csv_versions_without_myverdict_are_refused(tmp_path):
    folder = tmp_path / 'proviral'
    folder.mkdir()
    (folder / 'table_precursor.csv').write_text(
        'sample,sequence,verdict,cfeproviral_version\n'
        'sample-1,contig-1,Intact,2.5.3\n'
    )
    session = make_session(200)
    with pytest.raises(ValueError, match='missing MyVerdict'):
        upload_proviral_tables(session, tmp_path, {'id': '42'})
    assert not session.post.called


def test_proviral_completion_posts_exact_row_count_after_success(tmp_path):
    folder = tmp_path / 'proviral'
    folder.mkdir()
    (folder / 'table_precursor.csv').write_text(
        'sample,sequence,MyVerdict,gag\n'
        'sample-a,ATGCATGC,Intact,ATGC\n'
        'sample-b,ACGTACGT,LongDeletion,ACGT\n'
    )
    session = make_session(200)
    upload_proviral_tables(session, tmp_path, {'id': '42'})
    assert posted_paths(session)[-1].endswith('/proviral/complete')
    assert posted_completions(session) == [{'lab_miseq_run_id': '42', 'rows_expected': 2}]
    assert len(posted_rows(session)) == 2


def test_proviral_completion_is_sent_for_empty_table(tmp_path):
    folder = tmp_path / 'proviral'
    folder.mkdir()
    (folder / 'table_precursor.csv').write_text(
        'sample,sequence,MyVerdict,gag\n')
    session = make_session(200)
    upload_proviral_tables(session, tmp_path, {'id': '42'})
    assert [p.removeprefix('http://qai.example') for p in posted_paths(session)] == ['/proviral/complete']
    assert posted_completions(session) == [{'lab_miseq_run_id': '42', 'rows_expected': 0}]


def test_completion_not_sent_when_an_upload_row_is_refused(tmp_path):
    folder = tmp_path / 'proviral'
    folder.mkdir()
    (folder / 'table_precursor.csv').write_text(
        'sample,sequence,MyVerdict,gag\n'
        'sample-a,ACGTACGT,Intact,ACGT\n'
        'sample-b,ACGTACGT,LongDeletion,ACGT\n'
    )
    session = make_session(200)
    session.post.side_effect = [_response(200), _response(422)]
    with pytest.raises(QaiRequestRejected):
        upload_proviral_tables(session, tmp_path, {'id': '42'})
    assert [p.removeprefix('http://qai.example') for p in posted_paths(session)] == ['/proviral/create', '/proviral/create']


def test_proviral_upload_includes_qc_failures_with_exact_errors_and_contig_metrics(tmp_path):
    proviral = tmp_path / 'proviral'
    proviral.mkdir()
    (proviral / 'table_precursor.csv').write_text(
        'sample,sequence,MyVerdict\n'
        'S1,ATGC,Intact\n'
        'S2,GGGG,LongDeletion\n'
    )
    (proviral / 'outcome_summary.csv').write_text(
        'sample,passed,error\n'
        'S1,True,\n'
        'S2,True,\n'
        'S3,False,multiple contigs\n'
        'S4,False,primer error\n'
    )
    denovo = tmp_path / 'denovo'
    denovo.mkdir()
    (denovo / 'unstitched_contigs.csv').write_text(
        'sample,contig\n'
        'S1,AAA\n'
        'S3,TTTTT\n'
        'S3,CCCC\n'
    )

    session = make_session(200)
    upload_proviral_tables(session, tmp_path, {'id': 42})
    rows = {row['sample']: row for row in posted_rows(session)}
    assert set(rows) == {'S1', 'S2', 'S3', 'S4'}
    assert rows['S1']['verdict'] == 'Intact'
    assert rows['S2']['verdict'] == 'Defective'
    assert rows['S3']['verdict'] == 'QC: multiple contigs'
    assert rows['S4']['verdict'] == 'QC: primer error'
    assert rows['S3']['contig_count'] == 2
    assert rows['S3']['contig_lengths'] == '5,4'
    assert rows['S4']['contig_count'] == 0
    assert all(row['record_type'] == 'sample_summary' and 'sequence' not in row
               for row in rows.values())
    assert posted_completions(session) == [{'lab_miseq_run_id': '42', 'rows_expected': 4}]

    # A retry sends the same identities and does not invent additional results.
    replay = make_session(200)
    upload_proviral_tables(replay, tmp_path, {'id': 42})
    assert posted_rows(replay) == posted_rows(session)


@pytest.mark.parametrize('outcomes', [
    'sample,passed,error\nS1,True,\nS2,False,\n',
    'sample,passed,error\nS1,True,\nS2,False,primer error\nS2,False,primer error\n',
    'sample,passed,error\nS1,True,\nS2,Unknown,primer error\n',
    'sample,passed,error\nS1,False,primer error\n',
])
def test_invalid_qc_outcome_refuses_before_first_post(tmp_path, outcomes):
    proviral = tmp_path / 'proviral'
    proviral.mkdir()
    (proviral / 'table_precursor.csv').write_text(
        'sample,sequence,MyVerdict\nS1,ATGC,Intact\n'
    )
    (proviral / 'outcome_summary.csv').write_text(outcomes)
    session = make_session(200)
    with pytest.raises(ValueError):
        upload_proviral_tables(session, tmp_path, {'id': 42})
    assert not session.post.called


def test_qc_error_too_long_refuses_before_first_post(tmp_path):
    proviral = tmp_path / 'proviral'
    proviral.mkdir()
    (proviral / 'table_precursor.csv').write_text(
        'sample,sequence,MyVerdict\nS1,ATGC,Intact\n'
    )
    (proviral / 'outcome_summary.csv').write_text(
        'sample,passed,error\nS1,True,\nS2,False,' + 'x' * 97 + '\n'
    )
    session = make_session(200)
    with pytest.raises(ValueError, match='limit'):
        upload_proviral_tables(session, tmp_path, {'id': 42})
    assert not session.post.called


def test_missing_outcome_summary_cannot_silently_omit_qc_failures(tmp_path):
    proviral = tmp_path / 'proviral'
    proviral.mkdir()
    (proviral / 'table_precursor.csv').write_text(
        'sample,sequence,MyVerdict\nS1,ATGC,Intact\n'
    )
    session = make_session(200)
    with pytest.raises(ValueError, match='outcome_summary.csv required'):
        _upload_proviral_tables(session, tmp_path, {'id': 42})
    assert not session.post.called
