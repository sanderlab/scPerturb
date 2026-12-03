import sys
from types import SimpleNamespace

import numpy as np


def test_cluster_matrix_orders_rows_by_euclidean_distance(monkeypatch):
    monkeypatch.setitem(
        sys.modules, "chembl_webresource_client.new_client", SimpleNamespace(new_client=None)
    )
    from utils import cluster_matrix

    matrix = np.array([[0, 0], [10, 2], [1, 0]])

    order = cluster_matrix(matrix, method="single", return_order=True)

    np.testing.assert_array_equal(order, [1, 0, 2])
