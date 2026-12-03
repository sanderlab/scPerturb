import sys
from types import SimpleNamespace

import anndata as ad
import numpy as np
import pandas as pd


def test_annotate_qc_counts_only_targeted_perturbations(monkeypatch):
    monkeypatch.setitem(
        sys.modules, 'chembl_webresource_client.new_client', SimpleNamespace(new_client=None)
    )
    from utils import annotate_qc

    adata = ad.AnnData(
        np.ones((4, 1)),
        obs=pd.DataFrame(
            {'perturbation': ['control', 'GENE', 'GENE_OTHER', None], 'tissue_type': 'primary'},
            index=['control-cell', 'single-cell', 'double-cell', 'unassigned-cell'],
        ),
        var=pd.DataFrame(index=['mt-Co1']),
    )

    annotate_qc(adata, species='mouse')

    assert adata.obs['nperts'].tolist() == [0, 1, 2, 0]
