import sys
import tarfile
from pathlib import Path

import pytest

from micall.utils import kive_collate


def test_parse_args_with_optional_multiple_and_separator(monkeypatch, tmp_path):
    metadata_path = tmp_path / 'metadata.csv'
    metadata_path.write_text('index,sample,output_name\n')
    output_path = tmp_path / 'out.tar'
    monkeypatch.setattr(
        sys,
        'argv',
        ['kive_collate', '--inputs', str(metadata_path), 'a.csv', 'b.csv', '--', str(output_path)])

    args = kive_collate.parse_args()

    assert args.inputs == [metadata_path, Path('a.csv'), Path('b.csv')]
    assert args.output == output_path
    assert not args.verbose
    assert not args.debug
    assert not args.quiet


def test_parse_args_with_debug_flag(monkeypatch, tmp_path):
    metadata_path = tmp_path / 'metadata.csv'
    metadata_path.write_text('index,sample,output_name\n')
    output_path = tmp_path / 'out.tar'

    monkeypatch.setattr(
        sys,
        'argv',
        ['kive_collate', '--debug', '--inputs', str(metadata_path), 'a.csv', '--', str(output_path)])

    args = kive_collate.parse_args()

    assert args.debug
    assert not args.verbose
    assert not args.quiet


def test_main_collates_csv_and_fasta_from_multiple_samples(monkeypatch, tmp_path):
    sample1_cascade = tmp_path / 'sample1_cascade.csv'
    sample1_fasta = tmp_path / 'sample1_wg.fasta'
    sample2_cascade = tmp_path / 'sample2_cascade.csv'
    sample2_fasta = tmp_path / 'sample2_wg.fasta'
    sample1_cascade.write_text('x,y\n1,2\n')
    sample2_cascade.write_text('x,y\n3,4\n')
    sample1_fasta.write_text('>seed\nACTG\n')
    sample2_fasta.write_text('>seed\nACTG\n')
    metadata_path = tmp_path / 'metadata.csv'
    metadata_path.write_text(
        'index,sample,output_name\n'
        '0,E11111,cascade_csv\n'
        '1,E11111,wg_fasta\n'
        '2,E22222,cascade_csv\n'
        '3,E22222,wg_fasta\n')
    output_path = tmp_path / 'collated.tar'

    monkeypatch.setattr(
        sys,
        'argv',
        ['kive_collate', '--inputs',
         str(metadata_path),
         str(sample1_cascade),
         str(sample1_fasta),
         str(sample2_cascade),
         str(sample2_fasta),
         '--',
         str(output_path)])

    kive_collate.main()

    extract_path = tmp_path / 'extract'
    extract_path.mkdir()
    with tarfile.open(output_path) as output_tar:
        output_tar.extractall(extract_path, filter='data')

    cascade_text = (extract_path / 'cascade.csv').read_text()
    assert cascade_text == (
        'sample,x,y\n'
        'E11111,1,2\n'
        'E22222,3,4\n'
    )

    fasta_text = (extract_path / 'wg.fasta').read_text()
    assert fasta_text == (
        '>E11111,seed\n'
        'ACTG\n'
        '>E22222,seed\n'
        'ACTG\n'
    )


def test_stage_inputs_by_sample_rejects_invalid_index(tmp_path):
    metadata_path = tmp_path / 'metadata.csv'
    metadata_path.write_text('index,sample,output_name\nabc,E11111,cascade_csv\n')
    run_outputs = [tmp_path / 'cascade.csv']
    run_outputs[0].write_text('x,y\n1,2\n')

    with pytest.raises(ValueError, match='invalid index'):
        kive_collate.stage_inputs_by_sample(run_outputs, metadata_path, tmp_path / 'scratch')


def test_stage_inputs_by_sample_rejects_invalid_sample_name(tmp_path):
    metadata_path = tmp_path / 'metadata.csv'
    metadata_path.write_text('index,sample,output_name\n0,../escape,cascade_csv\n')
    run_outputs = [tmp_path / 'cascade.csv']
    run_outputs[0].write_text('x,y\n1,2\n')

    with pytest.raises(ValueError, match='invalid sample name'):
        kive_collate.stage_inputs_by_sample(run_outputs, metadata_path, tmp_path / 'scratch')


def test_stage_inputs_by_sample_rejects_missing_required_columns(tmp_path):
    metadata_path = tmp_path / 'metadata.csv'
    metadata_path.write_text('index,sample\n0,E11111\n')
    run_outputs = [tmp_path / 'cascade.csv']
    run_outputs[0].write_text('x,y\n1,2\n')

    with pytest.raises(ValueError, match='missing required columns'):
        kive_collate.stage_inputs_by_sample(run_outputs, metadata_path, tmp_path / 'scratch')


def test_stage_inputs_by_sample_rejects_duplicate_output_for_sample(tmp_path):
    metadata_path = tmp_path / 'metadata.csv'
    metadata_path.write_text(
        'index,sample,output_name\n'
        '0,E11111,cascade_csv\n'
        '1,E11111,cascade_csv\n'
    )
    run_outputs = [tmp_path / 'cascade1.csv', tmp_path / 'cascade2.csv']
    run_outputs[0].write_text('x,y\n1,2\n')
    run_outputs[1].write_text('x,y\n3,4\n')

    with pytest.raises(ValueError, match='duplicates output'):
        kive_collate.stage_inputs_by_sample(run_outputs, metadata_path, tmp_path / 'scratch')


def test_parse_args_with_explicit_output_separator(monkeypatch, tmp_path):
    metadata_path = tmp_path / 'metadata.csv'
    metadata_path.write_text('index,sample,output_name\n')
    output_path = tmp_path / 'out.tar'
    monkeypatch.setattr(
        sys,
        'argv',
        ['kive_collate', '--inputs', str(metadata_path), 'a.csv', 'b.csv', '--', str(output_path)])

    args = kive_collate.parse_args()

    assert args.inputs == [metadata_path, Path('a.csv'), Path('b.csv')]
    assert args.output == output_path


def test_cli_rejects_no_manifest():
    with pytest.raises(SystemExit):
        kive_collate.parse_args(['--inputs', '--', 'output.tar'])


@pytest.mark.parametrize('manifest, message', [
    ('0,A,cascade_csv\n0,B,cascade_csv\n', 'Duplicate run_outputs index'),
    ('0,A,cascade_csv\n', 'reference every run output'),
])
def test_manifest_covers_positions_exactly(tmp_path, manifest, message):
    data = tmp_path / 'data.csv'
    data.write_text('x\n1\n')
    metadata = tmp_path / 'metadata.csv'
    metadata.write_text('index,sample,output_name\n' + manifest)
    with pytest.raises(ValueError, match=message):
        kive_collate.stage_inputs_by_sample([data, data], metadata, tmp_path / 'scratch')


def test_collate_repeated_dataset_and_new_master_output(tmp_path):
    data = tmp_path / 'input.csv'
    data.write_text('x,y\n1,2\n')
    metadata = tmp_path / 'metadata.csv'
    metadata.write_text('index,sample,output_name\n0,B,conseq_ins_csv\n1,A,conseq_ins_csv\n')
    output = tmp_path / 'output.tar'
    kive_collate.main(['--inputs', str(metadata), str(data), str(data), '--', str(output)])
    with tarfile.open(output) as archive:
        assert archive.getnames() == ['conseq_ins.csv']
        assert archive.extractfile('conseq_ins.csv').read() == b'sample,x,y\nA,1,2\nB,1,2\n'


def test_collate_csv_keeps_first_header_order_and_existing_sample(tmp_path):
    scratch = tmp_path / 'scratch'
    for sample, contents in [('A', 'sample,x,y\noriginal,1,2\n'),
                             ('B', 'y,x\n4,3\n')]:
        folder = scratch / sample
        folder.mkdir(parents=True)
        (folder / 'cascade.csv').write_text(contents)
    results = tmp_path / 'results'
    kive_collate.copy_outputs(['A', 'B'], scratch, results)
    assert (results / 'cascade.csv').read_text() == 'sample,x,y\noriginal,1,2\nB,3,4\n'
    (scratch / 'B' / 'cascade.csv').write_text('x,z\n3,4\n')
    with pytest.raises(ValueError, match='Incompatible CSV columns'):
        kive_collate.copy_outputs(['A', 'B'], scratch, tmp_path / 'bad')


def test_fasta_missing_final_newline(tmp_path):
    scratch = tmp_path / 'scratch'
    for sample in ('A', 'B'):
        folder = scratch / sample
        folder.mkdir(parents=True)
        (folder / 'wg.fasta').write_text('>seed\nACGT')
    results = tmp_path / 'results'
    kive_collate.copy_outputs(['A', 'B'], scratch, results)
    assert (results / 'wg.fasta').read_text() == '>A,seed\nACGT\n>B,seed\nACGT\n'


def test_collate_archives_and_plots(tmp_path):
    from io import BytesIO
    scratch = tmp_path / 'scratch'
    for sample in ('A', 'B'):
        folder = scratch / sample
        folder.mkdir(parents=True)
        for archive_name in ('coverage_maps', 'detailed_results', 'hivseqinr_results'):
            with tarfile.open(folder / (archive_name + '.tar'), 'w') as archive:
                contents = sample.encode()
                info = tarfile.TarInfo('nested/report.txt')
                info.size = len(contents)
                archive.addfile(info, BytesIO(contents))
        for filename in ('alignment.svg', 'alignment.png', 'genome_coverage.svg',
                         'genome_concordance.svg', 'stitcher_plot.svg'):
            (folder / filename).write_bytes(sample.encode())
    results = tmp_path / 'results'
    kive_collate.copy_outputs(['A', 'B'], scratch, results)
    for sample in ('A', 'B'):
        for name in (f'coverage_maps/{sample}.report.txt',
                     f'detailed_results/{sample}/report.txt',
                     f'hivseqinr_results/{sample}/report.txt',
                     f'alignment/{sample}_alignment.svg',
                     f'alignment/{sample}_alignment.png',
                     f'genome_coverage/{sample}_genome_coverage.svg',
                     f'genome_coverage/{sample}_genome_concordance.svg',
                     f'stitcher_plots/{sample}_stitcher_plot.svg'):
            assert (results / name).read_bytes() == sample.encode()


def test_manifest_only(tmp_path):
    manifest = tmp_path / 'manifest.csv'
    manifest.write_text('index,sample,output_name\n')
    output = tmp_path / 'output.tar'
    kive_collate.main(['--inputs', str(manifest), '--', str(output)])
    with tarfile.open(output) as archive:
        assert archive.getnames() == []


def test_manifest_last_is_rejected(tmp_path):
    manifest = tmp_path / 'manifest.csv'
    manifest.write_text('index,sample,output_name\n0,A,cascade_csv\n')
    data = tmp_path / 'data.csv'
    data.write_text('x,y\n1,2\n')
    output = tmp_path / 'output.tar'
    with pytest.raises(ValueError, match='missing required columns'):
        kive_collate.main(['--inputs', str(data), str(manifest), '--', str(output)])
    assert not output.exists()
