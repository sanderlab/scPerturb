import sys
from types import SimpleNamespace

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy.sparse import csr_matrix


@pytest.mark.parametrize(
    ("tissue_type", "expected"),
    [("primary", [40.0, 25.0]), ("tissue", [40.0, 25.0]), ("cell_line", None), (None, None)],
)
def test_annotate_qc_hemoglobin_for_primary_tissue(monkeypatch, tissue_type, expected):
    monkeypatch.setitem(
        sys.modules, "chembl_webresource_client.new_client", SimpleNamespace(new_client=None)
    )
    from utils import annotate_qc

    obs = pd.DataFrame({"perturbation": ["control", "control"]}, index=["a", "b"])
    if tissue_type is not None:
        obs["tissue_type"] = tissue_type
    data = ad.AnnData(
        csr_matrix(np.array([[3, 1, 6], [0, 1, 3]])),
        obs=obs,
        var=pd.DataFrame(index=["Hba-a1", "Hbb-bs", "Actb"]),
    )

    annotate_qc(data, species="mouse")

    if expected is None:
        assert "percent_hemo" not in data.obs
    else:
        np.testing.assert_allclose(data.obs["percent_hemo"], expected)
