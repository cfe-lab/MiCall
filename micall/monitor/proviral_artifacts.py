"""Archive original CFEProviral output for the explicitly authorised QAI export API.

MiCall has RAW_DATA access; QAI does not. These ZIPs deliberately contain
nucleotide-bearing files. They MUST NOT be sent to the ordinary result API.
"""
from pathlib import Path
import logging
import tarfile
import tempfile
import zipfile

from micall.monitor.qai_helper import QaiRequestRejected

LOGGER = logging.getLogger(__name__)
MAX_MEMBER_BYTES = 256 * 1024 * 1024
MAX_ARCHIVE_BYTES = 256 * 1024 * 1024


def create_proviral_artifact_archive(result_folder: Path, destination: Path) -> list[str]:
    folder = Path(result_folder) / 'proviral'
    if not folder.is_dir():
        raise FileNotFoundError(folder)

    included = set()
    with zipfile.ZipFile(destination, 'w', compression=zipfile.ZIP_DEFLATED, compresslevel=6) as archive:
        for source in sorted(folder.rglob('*')):
            if source.is_symlink():
                raise ValueError('Symlink in proviral result files')
            if not source.is_file():
                continue
            rel = source.relative_to(folder).as_posix()
            if source.stat().st_size > MAX_MEMBER_BYTES:
                raise ValueError(f'Proviral artifact file too large: {rel}')
            # CFEProviral's detailed_results_tar is commonly downloaded as a
            # tar archive. Expose its regular members as detailed_results/*.
            if source.name.startswith('detailed_results') and tarfile.is_tarfile(source):
                with tarfile.open(source, 'r:*') as tar:
                    for member in tar:
                        if member.isdir():
                            continue
                        if not member.isfile() or member.issym() or member.islnk():
                            raise ValueError('Unexpected tar member type in detailed_results')
                        bits = Path(member.name).parts
                        if not bits or any(bit in ('', '.', '..') for bit in bits):
                            raise ValueError('Unsafe detailed_results member path')
                        bits = bits[1:] if bits[0] == 'detailed_results' else bits
                        if not bits or Path(member.name).is_absolute():
                            raise ValueError('Unsafe detailed_results member path')
                        item = 'detailed_results/' + '/'.join(bits)
                        if item in included or member.size > MAX_MEMBER_BYTES:
                            raise ValueError('Duplicate or oversized detailed_results member')
                        stream = tar.extractfile(member)
                        if stream is None:
                            raise ValueError('Missing detailed_results tar member')
                        with stream, archive.open(item, 'w') as target:
                            remaining = member.size
                            while remaining:
                                block = stream.read(min(1024 * 1024, remaining))
                                if not block:
                                    raise ValueError('Truncated detailed_results tar member')
                                target.write(block)
                                remaining -= len(block)
                        included.add(item)
            else:
                if rel in included:
                    raise ValueError('Duplicate Proviral artifact filename')
                archive.write(source, arcname=rel)
                included.add(rel)
            if destination.stat().st_size > MAX_ARCHIVE_BYTES:
                raise ValueError('Proviral artifact archive exceeds 256 MiB')

    required = {'table_precursor.csv', 'outcome_summary.csv'}
    if not required.issubset(included):
        raise ValueError('Proviral artifact bundle must include table_precursor.csv and outcome_summary.csv')
    return sorted(included)


def upload_proviral_artifacts(session, result_folder: Path, run_id: str,
                             retry_operation) -> None:
    """Reopen archive for every retry; interrupted uploads cannot seek to EOF."""
    with tempfile.TemporaryDirectory(prefix='micall-proviral-artifacts-') as tmp:
        bundle = Path(tmp) / 'proviral.zip'
        names = create_proviral_artifact_archive(Path(result_folder), bundle)

        def attempt():
            with bundle.open('rb') as input_file:
                response = session.post(
                    session.qai_path + '/proviral/upload_artifacts',
                    params={'lab_miseq_run_id': run_id},
                    data=input_file,
                    headers={'Content-Type': 'application/zip', 'Accept': 'application/json'},
                    timeout=600,
                )
            if 400 <= response.status_code < 500 and response.status_code not in (408, 429):
                raise QaiRequestRejected(
                    'QAI permanently refused Proviral artifact upload with HTTP '
                    + str(response.status_code))
            response.raise_for_status()
            return response.json()

        reply = retry_operation(attempt, 'Uploading original Proviral artifact archive')
        if not isinstance(reply, dict) or set(reply.get('files', [])) != set(names):
            raise RuntimeError('QAI did not confirm the complete Proviral artifact inventory')
        LOGGER.info('Uploaded %d Proviral artifact files for run %s', len(names), run_id)

