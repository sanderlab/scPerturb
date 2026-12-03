import sys
from types import SimpleNamespace

import anndata as ad
import numpy as np
import pandas as pd

def test_replogle_uses_rpe1_metadata_for_rpe1_input(monkeypatch):
    monkeypatch.setitem(sys.modules, "chembl_webresource_client.new_client", SimpleNamespace(new_client=None))
    from dataset_processing.scripts import ReplogleWeissman2022 as replogle

    metadata = {}

    def read_h5ad(path):
        return ad.AnnData(
            np.array([[2, 1], [3, 0]]),
            obs=pd.DataFrame({"gene": ["non-targeting", "RPS6"]}, index=["a", "b"]),
            var=pd.DataFrame({"gene_name": ["RPS6", "ACTB"]}, index=["id1", "id2"]),
        )

    def capture_output(adata, path, name, add_h5):
        metadata[name] = adata.obs[["cell_line", "disease", "cancer", "age"]]

    monkeypatch.setattr(replogle.sc, "read_h5ad", read_h5ad)
    monkeypatch.setattr(replogle.utils, "write_as_singles", capture_output)
    replogle.process_ReplogleWeissman2022()

    expected = {
        "K562_essential": ("K562", "chronic myeloid leukemia", True, 53),
        "K562_gwps": ("K562", "chronic myeloid leukemia", True, 53),
        "rpe1": ("hTERT-RPE1", "healthy", False, 1),
    }
    for screen, row in expected.items():
        assert list(metadata[f"ReplogleWeissman2022/{screen}"].itertuples(index=False, name=None)) == [row] * 2
