import sys
from types import SimpleNamespace

import anndata as ad
import numpy as np
import pandas as pd


def test_replogle_keeps_source_symbols_for_disambiguated_features(monkeypatch):
    monkeypatch.setitem(
        sys.modules, "chembl_webresource_client.new_client", SimpleNamespace(new_client=None)
    )
    from dataset_processing.scripts import ReplogleWeissman2022 as replogle

    gene_ids = ["ENSG00000284024", "ENSG00000187522", "ENSG00000075624"]
    symbols = ["HSPA14", "HSPA14", "ACTB"]
    source = ad.AnnData(
        np.array([[1, 3, 5], [2, 4, 6]]),
        obs=pd.DataFrame({"gene": ["HSPA14", "ACTB"], "mitopercent": [0.2, 0.0]}, index=["a", "b"]),
        var=pd.DataFrame({"gene_name": symbols}, index=gene_ids),
    )
    written = []

    def capture_output(adata, path, name, add_h5):
        written.append(adata)

    monkeypatch.setattr(replogle.sc, "read_h5ad", lambda path: source.copy())
    monkeypatch.setattr(replogle.utils, "write_as_singles", capture_output)
    replogle.process_ReplogleWeissman2022()

    assert len(written) == 3
    for adata in written:
        assert adata.var["gene_symbol"].tolist() == symbols
        assert adata.var["ensembl_id"].tolist() == gene_ids
        assert adata.var_names.tolist() == [f"HSPA14_{gene_ids[0]}", f"HSPA14_{gene_ids[1]}", "ACTB"]
        np.testing.assert_array_equal(adata.X, source.X)
