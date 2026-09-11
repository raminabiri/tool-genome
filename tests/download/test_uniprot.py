from pathlib import Path

from modules.download.uniprot import UniProt


def test_build_search_url_without_limit():
    uniprot = UniProt("Helicobacter pylori", "proteins")
    url = uniprot.build_search_url()
    assert "size=" not in url
    assert "organism_name" in url


def test_build_search_url_with_limit():
    uniprot = UniProt("Helicobacter pylori", "proteins")
    url = uniprot.build_search_url(max_results=5)
    assert "size=5" in url


def test_download_without_execute_returns_plan(tmp_path: Path):
    uniprot = UniProt("Helicobacter pylori", tmp_path)
    plan = uniprot.download(execute=False)
    assert plan["execute"] is False
    assert plan["data_type"] == "protein_sequences"


def test_download_writes_fasta_file(tmp_path: Path, monkeypatch):
    uniprot = UniProt("Helicobacter pylori", tmp_path)

    class FakeResponse:
        def read(self):
            return b">sp|X|Y\nMKT\n"

        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

    import modules.download.uniprot as uniprot_module

    monkeypatch.setattr(uniprot_module, "urlopen", lambda url, timeout=None: FakeResponse())

    out = uniprot.download(execute=True, max_results=1)
    assert out.exists()
    assert out.read_bytes() == b">sp|X|Y\nMKT\n"
