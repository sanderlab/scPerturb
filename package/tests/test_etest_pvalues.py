import anndata as ad
import numpy as np
import pandas as pd
import pytest

from scperturb import etest


def test_etest_counts_observed_assignment_in_permutation_pvalue(monkeypatch):
    labels = np.array(["control", "control", "treated", "treated"])
    adata = ad.AnnData(
        np.zeros((4, 1)),
        obs=pd.DataFrame({"perturbation": labels}, index=["a", "b", "c", "d"]),
        obsm={"X_pca": np.array([[0.0], [1.0], [10.0], [11.0]])},
    )
    # Five of the 101 sampled assignments tie the observed statistic.
    assignments = iter([labels] * 5 + [labels[[0, 2, 1, 3]]] * 96)
    monkeypatch.setattr(np.random, "permutation", lambda _: next(assignments))

    result = etest(
        adata, dist="euclidean", runs=101, n_jobs=1, correction_method="bonferroni", verbose=False
    )

    assert result.loc["treated", "pvalue"] == pytest.approx(6 / 102)
    assert not result.loc["treated", "significant"]
    assert result.loc["treated", "pvalue_adj"] == pytest.approx(12 / 102)
    assert result.loc["control", "pvalue"] == 1.0
