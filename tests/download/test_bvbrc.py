from pathlib import Path

from modules.download.bvbrc import BVBRC


def test_build_query_url_keeps_rql_syntax_literal():
    # Regression test: an earlier version ran the *entire* RQL expression
    # through urllib.parse.quote, which also percent-encodes "(", ")" and
    # "," -- BV-BRC then rejects the query with 400 Bad Request. Only the
    # organism value itself should be percent-encoded.
    bvbrc = BVBRC("Helicobacter pylori", "genomes")
    url = bvbrc.build_query_url()

    assert "eq(genome_name,Helicobacter%20pylori)" in url
    assert "%28" not in url  # encoded "("
    assert "%2C" not in url  # encoded ","


def test_build_query_url_includes_limit_when_given():
    bvbrc = BVBRC("Helicobacter pylori", "genomes")
    url = bvbrc.build_query_url(max_genomes=5)
    assert "limit(5)" in url


def test_get_sends_a_non_default_user_agent(monkeypatch):
    # Regression test: BV-BRC returns 403 for Python urllib's default
    # User-Agent string.
    captured = {}

    class FakeResponse:
        def read(self):
            return b"[]"

        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

    def fake_urlopen(request, timeout=None):
        captured["headers"] = dict(request.header_items())
        return FakeResponse()

    import modules.download.bvbrc as bvbrc_module

    monkeypatch.setattr(bvbrc_module, "urlopen", fake_urlopen)

    BVBRC._get("https://www.bv-brc.org/api/genome/?eq(genome_name,x)")

    user_agent = captured["headers"].get("User-agent", "")
    assert user_agent and "python-urllib" not in user_agent.lower()


def test_download_without_execute_returns_plan(tmp_path: Path):
    bvbrc = BVBRC("Helicobacter pylori", tmp_path)
    plan = bvbrc.download(execute=False)
    assert plan["execute"] is False
    assert plan["source"] == "bvbrc"


def test_download_fetches_sequence_per_genome(tmp_path: Path, monkeypatch):
    bvbrc = BVBRC("Helicobacter pylori", tmp_path)

    responses = {
        bvbrc.build_query_url(2): b'[{"genome_id": "102608.4"}, {"genome_id": "102608.5"}]',
    }

    def fake_get(url, accept="application/json"):
        if url in responses:
            return responses[url]
        assert "genome_sequence" in url
        return b">seq\nACGT\n"

    monkeypatch.setattr(BVBRC, "_get", staticmethod(fake_get))

    outputs = bvbrc.download(execute=True, max_genomes=2)

    assert len(outputs) == 2
    assert all(path.exists() for path in outputs)
