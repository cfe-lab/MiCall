import hashlib
import io
import json
import os
import tarfile
import zipfile
from unittest.mock import Mock

import pytest
import requests

from micall.monitor import proviral_artifacts as pa
from micall.monitor import update_qai as uq
from micall.monitor.qai_helper import QaiRequestRejected, Session
from micall.monitor.types import PipelineType


@pytest.fixture
def results(tmp_path):
    folder = tmp_path / 'proviral'
    folder.mkdir()
    (folder / 'table_precursor.csv').write_text(
        'sample,sequence,MyVerdict,gag,micall_version\n'
        'A,ACGT,Intact,CTAA,v7.18\nB,TTGG,LongDeletion,TTGG,v7.18\n')
    (folder / 'outcome_summary.csv').write_text(
        'sample,passed,error\nA,True,\nB,True,\nC,False,primer error\n')
    (tmp_path / 'denovo').mkdir()
    (tmp_path / 'denovo' / 'unstitched_contigs.csv').write_text(
        'sample,contig\nA,AAA\nA,TTTTT\nC,CC\n')
    return tmp_path


def receipt(data, run_id='42'):
    with zipfile.ZipFile(io.BytesIO(data)) as archive:
        rows = json.loads(archive.read(pa.SUMMARY_NAME))
        return {'lab_miseq_run_id': int(run_id), 'rows_expected': len(rows),
                'import_state': 'complete', 'files': sorted(set(archive.namelist()) - {pa.SUMMARY_NAME}),
                'sha256': hashlib.sha256(data).hexdigest()}


def test_snapshot_contains_exact_originals_and_sequence_free_outcomes(results, tmp_path):
    folder = results / 'proviral'
    with tarfile.open(folder / 'detailed_results.tar', 'w') as tar:
        entry = tarfile.TarInfo('detailed_results/metrics.csv')
        entry.size = 4
        tar.addfile(entry, io.BytesIO(b'A,7\n'))
    bundle = tmp_path / 'bundle.zip'
    names, count = pa.create_proviral_artifact_archive(results, bundle)
    assert count == 3
    assert 'detailed_results/metrics.csv' in names
    with zipfile.ZipFile(bundle) as archive:
        assert archive.read('table_precursor.csv') == (folder / 'table_precursor.csv').read_bytes()
        assert archive.read('detailed_results/metrics.csv') == b'A,7\n'
        rows = {row['sample']: row for row in json.loads(archive.read(pa.SUMMARY_NAME))}
    assert rows['A'] == {'sample': 'A', 'record_type': 'sample_summary', 'verdict': 'Intact',
                         'micall_version': 'v7.18', 'contig_count': 2, 'contig_lengths': '3,5'}
    assert rows['B']['verdict'] == 'Defective'
    assert rows['B']['main_defect'] == 'LongDeletion'
    assert rows['B']['contig_count'] == 0
    assert rows['C']['verdict'] == 'QC: primer error'
    assert rows['C']['contig_lengths'] == '2'
    assert all('sequence' not in row and 'gag' not in row for row in rows.values())
    original = bundle.read_bytes()
    os.utime(folder / 'table_precursor.csv', (123456789, 123456789))
    pa.create_proviral_artifact_archive(results, bundle)
    assert bundle.read_bytes() == original


@pytest.mark.parametrize('problem', ['legacy', 'missing_outcomes', 'duplicate', 'inconsistent', 'unsafe_tar'])
def test_invalid_inputs_never_contact_qai(results, problem):
    folder = results / 'proviral'
    if problem == 'legacy':
        (folder / 'table_precursor.csv').write_text('sample,sequence,verdict,gag\nA,ACGT,Intact,CTAA\n')
    elif problem == 'missing_outcomes':
        (folder / 'outcome_summary.csv').unlink()
    elif problem == 'duplicate':
        with (folder / 'table_precursor.csv').open('a') as f:
            f.write('A,ACGT,Intact,CTAA,v7.18\n')
    elif problem == 'inconsistent':
        (folder / 'outcome_summary.csv').write_text('sample,passed,error\nA,True,\nC,True,\n')
    else:
        with tarfile.open(folder / 'detailed_results.tar', 'w') as tar:
            entry = tarfile.TarInfo('../outside.csv')
            entry.size = 1
            tar.addfile(entry, io.BytesIO(b'x'))
    session = Mock()
    with pytest.raises(ValueError):
        pa.upload_proviral(session, results, '42', uq.retry_operation)
    session.post.assert_not_called()


def test_archive_enforces_all_limits_including_final_zip_size(results, monkeypatch, tmp_path):
    bundle = tmp_path / 'bundle.zip'
    pa.create_proviral_artifact_archive(results, bundle)
    for field, limit in [('MAX_ARCHIVE_BYTES', bundle.stat().st_size - 1),
                         ('MAX_EXPANDED_BYTES', 10), ('MAX_FILES', 2)]:
        with monkeypatch.context() as patch:
            patch.setattr(pa, field, limit)
            with pytest.raises(ValueError):
                pa.create_proviral_artifact_archive(results, bundle)


def test_replay_reopens_archive_and_requires_exact_receipt(results):
    session = Mock(qai_path='https://qai.example')
    received = []

    def post(url, *, data, params, headers, timeout, allow_redirects):
        assert url.endswith('/proviral/upload')
        assert params == {'lab_miseq_run_id': '42'}
        assert not allow_redirects
        raw = data.read()
        received.append(raw)
        assert headers['X-Content-SHA256'] == hashlib.sha256(raw).hexdigest()
        if len(received) == 1:
            raise requests.Timeout()
        return Mock(status_code=200, **{'json.return_value': receipt(raw)})

    def retry(action, _name):
        with pytest.raises(requests.Timeout):
            action()
        action()

    session.post.side_effect = post
    pa.upload_proviral(session, results, '42', retry)
    assert received[0] == received[1]


@pytest.mark.parametrize('bad', [{}, None, {'import_state': 'complete'}, {'rows_expected': 2}])
def test_malformed_success_receipt_is_rejected(results, bad):
    session = Mock(qai_path='https://qai.example')
    session.post.return_value = Mock(status_code=200, **{'json.return_value': bad})
    with pytest.raises(QaiRequestRejected):
        pa.upload_proviral(session, results, '42', uq.retry_operation)
    session.post.assert_called_once()


@pytest.mark.parametrize('status,permanent', [(403, True), (422, True), (408, False),
                                             (429, False), (503, False)])
def test_http_rejection_classification(status, permanent, caplog):
    response = requests.Response()
    response.status_code = status
    response._content = b'private response body'
    response.url = 'https://qai.example/proviral/upload'
    session = Session()
    session.qai_path = 'https://qai.example'
    session.post = Mock(return_value=response)
    with pytest.raises(QaiRequestRejected if permanent else requests.HTTPError):
        if permanent:
            uq.retry_operation(lambda: session.post_json('/proviral/upload', {}), 'upload')
        else:
            session.post_json('/proviral/upload', {})
    session.post.assert_called_once()
    assert 'private response body' not in caplog.text


@pytest.mark.parametrize('remap,proviral,failed,expected', [
    (False, True, None, ['proviral']),
    (True, False, None, ['remap']),
    (True, True, 'remap', ['remap', 'proviral']),
    (True, True, 'proviral', ['remap', 'proviral']),
    (True, True, None, ['remap', 'proviral']),
])
def test_automatic_uploads_are_independent(tmp_path, monkeypatch, remap, proviral, failed, expected):
    results = tmp_path / 'MiSeq' / 'runs' / 'run' / 'Results' / 'version_1'
    results.mkdir(parents=True)
    (results / 'done_all_processing').touch()
    if remap:
        (results / 'coverage_scores.csv').touch()
    if proviral:
        (results / 'proviral').mkdir()
    calls = []
    session = Mock()
    session.__enter__ = Mock(return_value=session)
    session.__exit__ = Mock(return_value=False)
    monkeypatch.setattr(uq.qai_helper, 'Session', lambda: session)
    monkeypatch.setattr(uq, 'retry_operation', lambda action, _name: action())
    monkeypatch.setattr(uq.sample_sheet_parser, 'read_sample_sheet_and_overrides',
                        lambda _path: {'Experiment Name': '01-Nov-2026'})
    monkeypatch.setattr(uq, 'retry_qai_login', lambda *args: None)
    monkeypatch.setattr(uq, 'retry_find_run', lambda *args: {'id': 42})

    def execute(name):
        calls.append(name)
        if name == failed:
            raise QaiRequestRejected('rejected')

    monkeypatch.setattr(uq, 'process_remapped', lambda *args: execute('remap'))
    monkeypatch.setattr(uq, 'upload_proviral', lambda *args: execute('proviral'))
    uq.upload_loop('https://qai.example', 'user', 'password', '1', tmp_path, wait=False)
    assert calls == expected
    assert (results / 'done_qai_upload').read_text() == ('failed' if failed else 'succeeded')


def test_manual_proviral_does_not_upload_remapped(results, monkeypatch):
    session = Mock()
    session.__enter__ = Mock(return_value=session)
    session.__exit__ = Mock(return_value=False)
    monkeypatch.setattr(uq.qai_helper, 'Session', lambda: session)
    monkeypatch.setattr(uq, 'retry_operation', lambda action, _name: action())
    monkeypatch.setattr(uq.sample_sheet_parser, 'read_sample_sheet_and_overrides',
                        lambda _path: {'Experiment Name': '01-Nov-2026'})
    monkeypatch.setattr(uq, 'retry_qai_login', lambda *args: None)
    monkeypatch.setattr(uq, 'retry_find_run', lambda *args: {'id': 42})
    remapped = Mock()
    proviral = Mock()
    monkeypatch.setattr(uq, 'process_remapped', remapped)
    monkeypatch.setattr(uq, 'upload_proviral', proviral)
    (results / 'coverage_scores.csv').touch()
    uq.process_folder((results, PipelineType.PROVIRAL), 'url', 'user', 'password', '1')
    proviral.assert_called_once()
    remapped.assert_not_called()
