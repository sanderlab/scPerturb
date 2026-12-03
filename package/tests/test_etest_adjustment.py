import anndata as ad
import numpy as np
import pytest

from scperturb import etest


@pytest.mark.parametrize("control", ["control", ["control_a", "control_b"]])
@pytest.mark.parametrize("method", ["bonferroni", "holm-sidak"])
def test_etest_adjusts_only_tested_groups(monkeypatch, control, method):
    control_labels = [control, control] if isinstance(control, str) else control
    adata = ad.AnnData(np.array([[0.0], [0.0], [10.0], [10.0], [0.0], [0.0]]))
    adata.obs["perturbation"] = control_labels + ["far", "far", "near", "near"]
    adata.obsm["X_pca"] = adata.X.copy()
    orders = iter([[0, 1, 2, 3]] * 4 + [[0, 2, 1, 3]] * 196)
    monkeypatch.setattr(np.random, "permutation", lambda labels: labels[next(orders)])

    result = etest(adata, control=control, dist="euclidean", runs=100, n_jobs=1,
                   correction_method=method, verbose=False)

    p = result.loc["far", "pvalue"]
    assert 0 < p < result.loc["near", "pvalue"]
    adjusted = 2 * p if method == "bonferroni" else 1 - (1 - p) ** 2
    assert result.loc["far", "pvalue_adj"] == pytest.approx(adjusted)
    assert result.loc["far", "significant_adj"] == (adjusted <= 0.05)
    assert result.loc["near", "pvalue_adj"] == 1.0
    assert (result.loc[control_labels, "pvalue_adj"] == 1.0).all()
    assert not result.loc[control_labels, "significant_adj"].any()


def test_etest_keeps_control_row_when_there_are_no_tests():
    adata = ad.AnnData(np.array([[0.0], [1.0]]))
    adata.obs["perturbation"] = ["control", "control"]
    adata.obsm["X_pca"] = adata.X.copy()

    result = etest(adata, runs=2, n_jobs=1, verbose=False)

    assert result.index.tolist() == ["control"]
    assert result.loc["control", "pvalue_adj"] == 1.0
    assert not result.loc["control", "significant_adj"]
