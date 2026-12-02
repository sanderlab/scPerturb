import numpy as np
import pandas as pd
import pytest
from anndata import AnnData

from scperturb import edist_to_control


@pytest.mark.parametrize(
    "sample_correct, expected",
    [(True, [6, 8 / 3, 0.8]), (False, [5.4, 2.4, 3])],
)
def test_edist_to_control_pools_control_cells(sample_correct, expected):
    adata = AnnData(
        np.zeros((7, 1)),
        obs=pd.DataFrame(
            {"perturbation": ["control_a"] * 2 + ["control_b"] * 3 + ["treated"] * 2},
            index=[f"cell_{i}" for i in range(7)],
        ),
    )
    adata.obsm["X_pca"] = np.array([[0], [2], [8], [10], [11], [4], [6]])

    result = edist_to_control(
        adata,
        control=["control_a", "control_b"],
        dist="euclidean",
        sample_correct=sample_correct,
        n_jobs=1,
        verbose=False,
    )

    np.testing.assert_allclose(
        result.loc[["control_a", "control_b", "treated"], "distance"], expected
    )


@pytest.mark.parametrize("sample_correct, expected", [(True, -0.5), (False, 0.5)])
def test_edist_to_control_excludes_cosine_self_distances(sample_correct, expected):
    adata = AnnData(
        np.zeros((4, 1)),
        obs=pd.DataFrame(
            {"perturbation": ["control", "control", "treated", "treated"]},
            index=["cell_0", "cell_1", "cell_2", "cell_3"],
        ),
    )
    adata.obsm["X_pca"] = np.array([[0, 0], [1, 0], [1, 0], [0, 1]])

    result = edist_to_control(
        adata, dist="cosine", sample_correct=sample_correct, n_jobs=1, verbose=False
    )

    np.testing.assert_allclose(result["distance"], [0, expected])
