import pytest

from modules.download.ena import ENA


def test_count_uses_dedicated_count_endpoint(tmp_path, monkeypatch: pytest.MonkeyPatch):
    ena = ENA("Helicobacter pylori", tmp_path / "genomes")
    monkeypatch.setattr(ena, "get_taxid", lambda: "210")

    captured = {}

    class FakeResponse:
        text = "count\n9097"

        def raise_for_status(self):
            pass

    def fake_get(url, params=None, timeout=None):
        captured["url"] = url
        captured["params"] = params
        return FakeResponse()

    import modules.download.ena as ena_module

    monkeypatch.setattr(ena_module.requests, "get", fake_get)

    assert ena.count() == 9097
    assert captured["url"].endswith("/count")
    assert captured["params"]["query"] == "tax_eq(210)"
