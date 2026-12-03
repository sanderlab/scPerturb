import numpy as np
import pytest
from anndata import AnnData

from scperturb import etest


@pytest.mark.parametrize(
    ("labels", "message"),
    [
        (["control", "control", "treated"], "treated"),
        (["control", "treated", "treated"], "pooled control"),
    ],
)
def test_sample_corrected_etest_rejects_single_cell_groups(labels, message):
    adata = AnnData(np.zeros((3, 1)))
    adata.obs["perturbation"] = labels
    adata.obsm["X_pca"] = np.arange(3).reshape(-1, 1)

    with pytest.raises(ValueError, match=message):
        etest(adata, dist="euclidean", runs=4, n_jobs=1, verbose=False)

    result = etest(
        adata, dist="euclidean", runs=4, n_jobs=1, verbose=False, sample_correct=False
    )
    assert result.loc["treated", "edist"] == pytest.approx(2.5)


def test_sample_corrected_etest_accepts_two_pooled_control_cells():
    adata = AnnData(np.zeros((4, 1)))
    adata.obs["perturbation"] = ["control_a", "control_b", "treated", "treated"]
    adata.obsm["X_pca"] = np.arange(4).reshape(-1, 1)

    result = etest(
        adata, control=["control_a", "control_b"], dist="euclidean", runs=4,
        n_jobs=1, verbose=False,
    )
    assert result.loc["treated", "edist"] == pytest.approx(2.0)
