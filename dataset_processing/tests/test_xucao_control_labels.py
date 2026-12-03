import runpy
import sys
from pathlib import Path
from types import SimpleNamespace

import anndata as ad
import pandas as pd
import scipy.io
from scipy.sparse import coo_matrix


SCRIPT = Path(__file__).resolve().parents[1] / 'snakemake/subworkflows/XuCao2023/XuCao2023.py'


def test_xucao_labels_control_with_copy_on_write(tmp_path, monkeypatch):
    cells = ['treated_cell', 'control_cell']
    metadata = pd.DataFrame(
        {
            'target_genes': ['GENE', 'NO-TARGET'],
            'target': ['guide_1', 'NO-TARGET_1'],
            'UMI_counts': [4, 6],
            'nascent_UMI_counts': [1, 1],
            'nascent_ratio': [0.25, 1 / 6],
            'gRNA_UMI_counts': [1, 1],
            'nascent_MT_ratio': [0, 1],
            'Cell_cycle_phase': ['G1', 'S'],
            'whole_exon_ratio': [1, 1],
            'new_exon_ratio': [1, 1],
        },
        index=cells,
    )
    inputs = tmp_path / 'XuCao2023'
    inputs.mkdir()
    metadata.to_csv(inputs / 'GSM6752591_on_target_cell_metadata.csv')
    for modality, features in [
        ('whole_tx', ['MT-CO1', 'RPS3']),
        ('nascent_tx', ['MT-CO1', 'RPS3']),
        ('sgRNA', ['guide_1', 'NO-TARGET_1']),
    ]:
        prefix = inputs / f'GSM6752591_on_target_{modality}'
        scipy.io.mmwrite(f'{prefix}_count_matrix.mtx', coo_matrix([[1, 0], [0, 1]]))
        Path(f'{prefix}.Barcodes.tsv').write_text('\n'.join(cells) + '\n')
        Path(f'{prefix}.Genes.tsv').write_text('\n'.join(features) + '\n')

    output = tmp_path / 'XuCao2023.h5ad'
    monkeypatch.setitem(
        sys.modules, 'chembl_webresource_client.new_client', SimpleNamespace(new_client=None)
    )
    monkeypatch.setattr(sys, 'path', sys.path.copy())
    snakemake = SimpleNamespace(config={'TEMPDIR': tmp_path}, output=[output])
    with pd.option_context('mode.copy_on_write', True):
        runpy.run_path(str(SCRIPT), init_globals={'snakemake': snakemake})

    obs = ad.read_h5ad(output).obs
    assert obs['perturbation'].tolist() == ['GENE', 'control']
    assert obs['nperts'].tolist() == [1, 0]
    assert obs['guide_id'].tolist() == ['guide_1', 'NO-TARGET_1']
