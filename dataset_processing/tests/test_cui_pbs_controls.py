import runpy
import sys
from pathlib import Path
from types import SimpleNamespace

import anndata as ad
import pandas as pd
from scipy.sparse import csr_matrix


SCRIPT = Path(__file__).resolve().parents[1] / 'snakemake/subworkflows/CuiHacohen2023/CuiHacohen2023.py'


def test_cui_labels_pbs_controls_with_copy_on_write(tmp_path, monkeypatch):
    obs = pd.DataFrame(
        {'sample': ['PBS', 'IL2'], 'orig.ident': ['mouse1', 'mouse2']},
        index=['pbs_cell', 'il2_cell'],
    )
    var = pd.DataFrame(index=['mt-Co1', 'Rps3'])
    source = tmp_path / 'input.h5ad'
    output = tmp_path / 'output.h5ad'
    ad.AnnData(csr_matrix([[1, 2], [3, 4]]), obs=obs, var=var).write_h5ad(source)
    monkeypatch.setitem(
        sys.modules, 'chembl_webresource_client.new_client', SimpleNamespace(new_client=None)
    )
    monkeypatch.setattr(sys, 'path', sys.path.copy())
    snakemake = SimpleNamespace(config={'TEMPDIR': tmp_path}, input=[source], output=[output])
    with pd.option_context('mode.copy_on_write', True):
        runpy.run_path(str(SCRIPT), init_globals={'snakemake': snakemake})

    obs = ad.read_h5ad(output).obs
    assert obs['perturbation'].tolist() == ['control', 'IL2']
    assert obs['nperts'].tolist() == [0, 1]
    assert obs['cytokine_family'].tolist() == ['Control', 'Common beta chain/IL13/TSLP']
