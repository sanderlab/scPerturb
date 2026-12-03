import sys
from types import SimpleNamespace

from pathlib import Path

import anndata as ad
import numpy as np
import pytest
from scipy.sparse import csr_matrix


@pytest.mark.parametrize(
    ("name", "parent_exists"),
    [
        ("K562_essential", True),
        ("ReplogleWeissman2022/K562_essential", True),
        ("ReplogleWeissman2022/K562_essential", False),
    ],
)
def test_write_as_singles_h5ad_path(tmp_path, monkeypatch, name, parent_exists):
    monkeypatch.setitem(sys.modules, "chembl_webresource_client.new_client", SimpleNamespace(new_client=None))
    from utils import write_as_singles

    destination = tmp_path / name
    if parent_exists:
        destination.parent.mkdir(parents=True, exist_ok=True)
    adata = ad.AnnData(csr_matrix([[2, 1], [0, 3]]))

    write_as_singles(adata, tmp_path, name, add_h5=True)

    saved = ad.read_h5ad(destination / f"{Path(name).name}.h5ad")
    np.testing.assert_array_equal(saved.X.toarray(), adata.X.toarray())
    assert saved.obs_names.equals(adata.obs_names)
    assert saved.var_names.equals(adata.var_names)
    assert (destination / "counts.mtx.gz").is_file()
