import anndata as ad
import numpy as np
import pandas as pd

from scperturb import equal_subsampling


def test_equal_subsampling_discards_all_groups_below_threshold():
    counts = np.arange(8).reshape(4, 2)
    adata = ad.AnnData(
        counts,
        obs=pd.DataFrame(
            {"perturbation": ["control", "control", "treated", "treated"]},
            index=["cell1", "cell2", "cell3", "cell4"],
        ),
        var=pd.DataFrame(index=["gene1", "gene2"]),
        layers={"counts": counts.copy()},
    )

    result = equal_subsampling(adata, "perturbation", N_min=3)

    assert result.shape == (0, 2)
    assert not result.is_view
    assert result.var_names.equals(adata.var_names)
    assert result.obs.columns.equals(adata.obs.columns)
    assert result.layers["counts"].shape == (0, 2)
