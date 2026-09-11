from pathlib import Path

from modules.toxin_antitoxin.database import (
    TADatabaseConfig,
    _retag_fasta,
    build_blast_db,
    download_reference_fasta,
)


def test_retag_fasta_removes_whitespace_from_description(tmp_path: Path):
    raw = tmp_path / "type_II_T.fas"
    raw.write_text(
        ">TADB|T1 gi|123|ref|NP_1.1| hypothetical protein ABC [Some organism]\nACGT\n",
        encoding="utf-8",
    )

    lines = _retag_fasta(raw, "toxin", "type_II")

    assert lines[0].startswith(">toxin|type_II|1|")
    assert " " not in lines[0]  # blastn's sseqid would truncate at the first space otherwise
    assert lines[1] == "ACGT"


def test_download_reference_fasta_combines_and_retags(tmp_path: Path, monkeypatch):
    def fake_urlretrieve(url, path):
        role = "T" if url.endswith("_T.fas") else "AT"
        path.write_text(f">raw header for {role}\nACGT\n", encoding="utf-8")

    import modules.toxin_antitoxin.database as database_module

    monkeypatch.setattr(database_module, "urlretrieve", fake_urlretrieve)

    config = TADatabaseConfig(output_root=tmp_path, ta_types=("type_II",))
    combined = download_reference_fasta(config)

    text = combined.read_text(encoding="utf-8")
    assert ">toxin|type_II|1|" in text
    assert ">antitoxin|type_II|1|" in text


def test_download_reference_fasta_is_idempotent(tmp_path: Path, monkeypatch):
    calls = []

    def fake_urlretrieve(url, path):
        calls.append(url)
        path.write_text(">h\nACGT\n", encoding="utf-8")

    import modules.toxin_antitoxin.database as database_module

    monkeypatch.setattr(database_module, "urlretrieve", fake_urlretrieve)

    config = TADatabaseConfig(output_root=tmp_path, ta_types=("type_II",))
    download_reference_fasta(config)
    first_call_count = len(calls)
    download_reference_fasta(config)

    assert len(calls) == first_call_count  # second call skipped the download entirely


def test_build_blast_db_raises_on_failure(tmp_path: Path, monkeypatch):
    fasta = tmp_path / "ref.fna"
    fasta.write_text(">x\nACGT\n", encoding="utf-8")

    import subprocess

    import modules.toxin_antitoxin.database as database_module

    def fake_run(cmd, capture_output, text):
        return subprocess.CompletedProcess(cmd, 1, stderr="boom")

    monkeypatch.setattr(database_module.subprocess, "run", fake_run)

    try:
        build_blast_db(fasta)
        assert False, "expected RuntimeError"
    except RuntimeError as exc:
        assert "boom" in str(exc)
