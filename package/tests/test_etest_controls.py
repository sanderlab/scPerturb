import numpy as np
import pandas as pd
import pytest
from anndata import AnnData

from scperturb import etest


@pytest.mark.parametrize(
    ("control", "message"),
    [
        ("typo", "typo"),
        ("unused", "unused"),
        (["control", "typo"], "typo"),
        ([], "at least one control group"),
    ],
)
def test_etest_rejects_control_groups_without_cells(control, message):
    adata = AnnData(
        np.zeros((4, 1)),
        obs=pd.DataFrame(
            {
                "perturbation": pd.Categorical(
                    ["control", "control", "treated", "treated"],
                    categories=["control", "treated", "unused"],
                )
            },
            index=["a", "b", "c", "d"],
        ),
    )
    adata.obsm["X_pca"] = np.arange(4).reshape(-1, 1)

    with pytest.raises(ValueError, match=message):
        etest(adata, control=control, runs=1, n_jobs=1, verbose=False)
