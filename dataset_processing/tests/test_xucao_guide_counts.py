import runpy
import sys
from pathlib import Path
from types import SimpleNamespace

import anndata as ad
import pandas as pd
from scipy.io import mmwrite
from scipy.sparse import csr_matrix


SCRIPT = (
    Path(__file__).resolve().parents[1]
    / 'snakemake/subworkflows/XuCao2023/XuCao2023.py'
)


def test_xucao_writes_sparse_guide_counts(tmp_path, monkeypatch):
    inputs = tmp_path / 'XuCao2023'
    inputs.mkdir()
    cells = ['cell_b', 'cell_a']
    guides = ['guide_c', 'guide_b', 'guide_a']
    expected = pd.DataFrame([[0, 2, 5], [7, 0, 1]], index=cells, columns=guides)
    for suffix, names, counts in [
        ('whole_tx', ['MT-CO1', 'RPS3'], [[1, 3], [4, 2]]),
        ('nascent_tx', ['MT-CO1', 'RPS3'], [[0, 1], [1, 0]]),
        ('sgRNA', guides, expected.T),
    ]:
        prefix = inputs / f'GSM6752591_on_target_{suffix}'
        mmwrite(f'{prefix}_count_matrix.mtx', csr_matrix(counts))
        Path(f'{prefix}.Barcodes.tsv').write_text('\n'.join(cells) + '\n')
        Path(f'{prefix}.Genes.tsv').write_text('\n'.join(names) + '\n')
    pd.DataFrame(
        {
            'target_genes': ['GENE', 'NO-TARGET'],
            'target': ['guide_a', 'guide_c'],
            'UMI_counts': [4, 6],
            'nascent_UMI_counts': [1, 1],
            'nascent_ratio': [0.25, 1 / 6],
            'gRNA_UMI_counts': [7, 8],
            'nascent_MT_ratio': [0, 1],
            'Cell_cycle_phase': ['G1', 'S'],
            'whole_exon_ratio': [1, 1],
            'new_exon_ratio': [1, 1],
        },
        index=cells,
    ).to_csv(inputs / 'GSM6752591_on_target_cell_metadata.csv')

    output = tmp_path / 'XuCao2023.h5ad'
    snakemake = SimpleNamespace(config={'TEMPDIR': tmp_path}, output=[output])
    monkeypatch.setitem(
        sys.modules, 'chembl_webresource_client.new_client', SimpleNamespace(new_client=None)
    )
    monkeypatch.setattr(sys, 'path', sys.path.copy())
    runpy.run_path(str(SCRIPT), init_globals={'snakemake': snakemake})

    actual = ad.read_h5ad(output).obsm['sgRNA_counts']
    expected.index.name = 'cell_barcode'
    pd.testing.assert_frame_equal(actual, expected)
