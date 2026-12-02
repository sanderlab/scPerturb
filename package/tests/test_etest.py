import numpy as np
import pandas as pd
from anndata import AnnData

from scperturb import etest


def test_etest_without_multiple_testing_correction(monkeypatch):
    adata = AnnData(
        np.zeros((6, 1)),
        obs=pd.DataFrame(
            {"perturbation": ["control"] * 2 + ["near"] * 2 + ["far"] * 2},
            index=[f"cell_{i}" for i in range(6)],
        ),
    )
    adata.obsm["X_pca"] = np.array([[0], [1], [0], [1], [8], [9]])
    monkeypatch.setattr(np.random, "permutation", lambda labels: np.roll(labels, 1))

    result = etest(
        adata,
        dist="euclidean",
        alpha=0.5,
        runs=4,
        n_jobs=1,
        correction_method=None,
        verbose=False,
    )

    assert result.index.tolist() == ["control", "far", "near"]
    assert result["pvalue"].tolist() == [1.0, 0.25, 1.0]
    assert result["significant"].tolist() == [False, True, False]
    pd.testing.assert_series_equal(result["pvalue_adj"], result["pvalue"], check_names=False)
    pd.testing.assert_series_equal(result["significant_adj"], result["significant"], check_names=False)
