import runpy
import sys

import requests


def test_utils_loads_when_chembl_is_unreachable(monkeypatch):
    monkeypatch.delitem(sys.modules, "chembl_webresource_client.new_client", raising=False)

    def fail_request(url, *args, **kwargs):
        raise requests.ConnectionError(f"Network disabled: {url}")

    monkeypatch.setattr(requests, "get", fail_request)
    utils = runpy.run_path("utils.py")
    assert callable(utils["write_as_singles"])
