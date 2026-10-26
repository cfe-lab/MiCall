"""Round-trip tests for archiving RAW_DATA results before upload to QAI."""
import io
import tarfile
import zipfile
from pathlib import Path
from unittest.mock import Mock

import pytest

from micall.monitor.proviral_artifacts import (
    create_proviral_artifact_archive,
    upload_proviral_artifacts,
)


def make_inputs(root):
    proviral = root / 'proviral'
    proviral.mkdir()
    (proviral / 'table_precursor.csv').write_text('sample,MyVerdict\nA,Intact\n')
    (proviral / 'outcome_summary.csv').write_text('sample,passed,error\nA,True,\n')
    with tarfile.open(proviral / 'detailed_results.tar', 'w') as archive:
        content = b'sample,value\nA,7\n'
        entry = tarfile.TarInfo('detailed_results/metrics.csv')
        entry.size = len(content)
        archive.addfile(entry, io.BytesIO(content))
    return proviral


def test_bundle_contains_original_csvs_and_unpacked_detailed_tar(tmp_path):
    make_inputs(tmp_path)
    bundle = tmp_path / 'artifacts.zip'
    files = create_proviral_artifact_archive(tmp_path, bundle)
    assert {'table_precursor.csv', 'outcome_summary.csv',
            'detailed_results/metrics.csv'}.issubset(set(files))
    with zipfile.ZipFile(bundle) as z:
        assert z.read('table_precursor.csv') == b'sample,MyVerdict\nA,Intact\n'
        assert z.read('detailed_results/metrics.csv') == b'sample,value\nA,7\n'


def test_uploader_posts_binary_archive_and_checks_inventory(tmp_path):
    make_inputs(tmp_path)
    class DummySession:
        qai_path = 'http://localhost:4567'
        def __init__(self):
            self.calls = []
        def post(self, url, *, params, data, headers, timeout):
            assert url.endswith('/proviral/upload_artifacts')
            assert params == {'lab_miseq_run_id': '42'}
            assert headers['Content-Type'] == 'application/zip'
            with zipfile.ZipFile(data) as archive:
                files = archive.namelist()
                assert 'outcome_summary.csv' in files
            self.calls.append(files)
            response = Mock()
            response.status_code = 200
            response.raise_for_status.return_value = None
            response.json.return_value = {'files': files}
            return response
    session = DummySession()
    upload_proviral_artifacts(session, tmp_path, '42', lambda call, name: call())
    assert len(session.calls) == 1


def test_invalid_detailed_tar_path_is_rejected(tmp_path):
    proviral = make_inputs(tmp_path)
    path = proviral / 'detailed_results.tar'
    with tarfile.open(path, 'w') as archive:
        data = b'bad'
        member = tarfile.TarInfo('../out_of_directory.csv')
        member.size = len(data)
        archive.addfile(member, io.BytesIO(data))
    with pytest.raises(ValueError, match='Unsafe'):
        create_proviral_artifact_archive(tmp_path, tmp_path / 'artifacts.zip')


def test_missing_required_csv_does_not_emit_bundle(tmp_path):
    proviral = make_inputs(tmp_path)
    (proviral / 'outcome_summary.csv').unlink()
    with pytest.raises(ValueError, match='must include'):
        create_proviral_artifact_archive(tmp_path, tmp_path / 'artifacts.zip')




def test_permission_denial_is_permanent_and_not_retried(tmp_path):
    from micall.monitor.qai_helper import QaiRequestRejected
    make_inputs(tmp_path)
    class Denied:
        qai_path = 'http://localhost:4567'
        calls = 0
        def post(self, *args, **kwargs):
            self.calls += 1
            response = Mock()
            response.status_code = 403
            return response
    session = Denied()
    with pytest.raises(QaiRequestRejected, match='403'):
        upload_proviral_artifacts(session, tmp_path, '42', lambda action, name: action())
    assert session.calls == 1
