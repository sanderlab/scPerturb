import anndata as ad
import numpy as np
import pandas as pd

from scperturb import equal_subsampling


def test_equal_subsampling_preserves_reused_barcodes():
    adata = ad.AnnData(
        np.arange(1, 5).reshape(-1, 1),
        obs=pd.DataFrame(
            {"sample": ["a", "a", "b", "b"]},
            index=["shared", "only_a", "shared", "only_b"],
        ),
    )

    sampled = equal_subsampling(adata, "sample")

    assert sorted(zip(sampled.obs["sample"], sampled.obs_names, sampled.X[:, 0])) == [
        ("a", "only_a", 2),
        ("a", "shared", 1),
        ("b", "only_b", 4),
        ("b", "shared", 3),
    ]
