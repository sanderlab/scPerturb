import sys
from types import SimpleNamespace

import anndata as ad
import pandas as pd
import pytest


@pytest.mark.parametrize('tissue_type', ['primary', 'cell_line', 'organoid'])
def test_assert_annotations_with_cell_barcodes(tissue_type, monkeypatch):
    monkeypatch.setitem(
        sys.modules, 'chembl_webresource_client.new_client', SimpleNamespace(new_client=None)
    )
    from utils import assert_annotations

    obs = pd.DataFrame(
        {
            'disease': ['healthy'], 'cancer': [False], 'tissue_type': [tissue_type],
            'perturbation': ['control'], 'organism': ['human'], 'perturbation_type': ['CRISPRi'],
            'ncounts': [1], 'ngenes': [1], 'nperts': [0], 'percent_mito': [0], 'percent_ribo': [0],
            'cell_line': ['example line'],
        },
        index=pd.Index(['cell_a'], name='cell_barcode'),
    )
    var = pd.DataFrame({'ncounts': [1], 'ncells': [1]}, index=['GENE'])
    adata = ad.AnnData(obs=obs, var=var)
    assert_annotations(adata)
    if tissue_type != 'primary':
        del adata.obs['cell_line']
        with pytest.raises(AssertionError, match='cell_line'):
            assert_annotations(adata)
