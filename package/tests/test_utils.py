import anndata as ad
import numpy as np
import pandas as pd

from scperturb import equal_subsampling


def test_equal_subsampling_ignores_unused_categories():
    adata = ad.AnnData(
        np.arange(1, 7).reshape(-1, 1),
        obs=pd.DataFrame(
            {
                "group": pd.Categorical(
                    ["a", "a", "a", "b", "b", None], categories=["a", "b", "unused"]
                ),
            },
            index=[f"cell{i}" for i in range(6)],
        ),
    )

    sampled = equal_subsampling(adata, "group")

    assert sampled.obs["group"].value_counts().to_dict() == {"a": 2, "b": 2}
    assert sampled.obs_names.is_unique


def test_equal_subsampling_no_observed_groups():
    adata = ad.AnnData(
        np.ones((1, 1)),
        obs=pd.DataFrame(
            {"group": pd.Categorical([None], categories=["unused"])},
            index=["cell0"],
        ),
    )

    sampled = equal_subsampling(adata, "group")

    assert sampled.shape == (0, 1)
