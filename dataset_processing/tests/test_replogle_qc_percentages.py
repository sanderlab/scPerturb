import sys
from types import SimpleNamespace

import anndata as ad
import numpy as np
import pandas as pd
import pytest


@pytest.mark.parametrize(
    ("column", "expected"),
    [("percent_mito", [20.0, 0.0]), ("percent_ribo", [30.0, 50.0])],
)
def test_replogle_exports_qc_percentages(monkeypatch, column, expected):
    monkeypatch.setitem(
        sys.modules, "chembl_webresource_client.new_client", SimpleNamespace(new_client=None)
    )
    from dataset_processing.scripts import ReplogleWeissman2022 as replogle

    source = ad.AnnData(
        np.array([[2, 3, 5], [0, 2, 2]]),
        obs=pd.DataFrame(
            {"gene": ["non-targeting", "ACTB"], "mitopercent": [0.2, 0.0]}, index=["a", "b"]
        ),
        var=pd.DataFrame({"gene_name": ["MT-ND1", "RPS6", "ACTB"]}, index=["m", "r", "a"]),
    )
    written = []

    def capture_output(adata, path, name, add_h5):
        written.append(adata.obs[column].to_numpy())

    monkeypatch.setattr(replogle.sc, "read_h5ad", lambda path: source.copy())
    monkeypatch.setattr(replogle.utils, "write_as_singles", capture_output)
    replogle.process_ReplogleWeissman2022()

    assert len(written) == 3
    np.testing.assert_allclose(written, [expected] * 3)
