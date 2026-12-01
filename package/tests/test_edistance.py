import anndata as ad
import numpy as np
import pandas as pd
import pytest

import scperturb


def _make_variance_shift_adata() -> ad.AnnData:
    rng = np.random.default_rng(0)
    x_ctrl = rng.normal(0.0, 0.2, size=(80, 10))
    x_ctrl -= x_ctrl.mean(axis=0, keepdims=True)
    x_pert = rng.normal(0.0, 4.0, size=(80, 10))
    x_pert -= x_pert.mean(axis=0, keepdims=True)

    obs = pd.DataFrame(
        {"perturbation": ["control"] * 80 + ["pertA"] * 80},
        index=[f"cell_{i}" for i in range(160)],
    )
    adata = ad.AnnData(X=np.zeros((160, 5)), obs=obs)
    adata.obsm["X_pca"] = np.vstack([x_ctrl, x_pert])
    return adata


def test_edist_default_uses_euclidean_and_detects_spread_shift():
    adata = _make_variance_shift_adata()

    estats_unbiased = scperturb.edist(
        adata, obs_key="perturbation", sample_correct=True, n_jobs=1, verbose=False
    )
    estats_vstat = scperturb.edist(
        adata, obs_key="perturbation", sample_correct=False, n_jobs=1, verbose=False
    )
    ed_to_c = scperturb.edist_to_control(
        adata,
        obs_key="perturbation",
        control="control",
        sample_correct=True,
        n_jobs=1,
        verbose=False,
    )

    assert estats_vstat.loc["control", "pertA"] > 5.0
    assert estats_unbiased.loc["control", "pertA"] > 5.0
    assert float(ed_to_c.loc["pertA", "distance"]) == pytest.approx(
        float(estats_unbiased.loc["control", "pertA"])
    )


def test_etest_default_detects_equal_mean_distribution_shift():
    adata = _make_variance_shift_adata()
    np.random.seed(0)
    tab = scperturb.etest(
        adata,
        obs_key="perturbation",
        control="control",
        runs=200,
        n_jobs=1,
        verbose=False,
    )

    assert tab.loc["pertA", "edist"] > 5.0
    assert bool(tab.loc["pertA", "significant_adj"]) is True
