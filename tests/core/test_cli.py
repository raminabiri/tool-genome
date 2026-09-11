from pathlib import Path

import pytest
import yaml

import modules.core.cli as cli_module
from modules.core.cli import (
    ask_databases,
    ask_project_name,
    ask_selected_stages,
    download_genomes,
    run_wizard,
    slugify_project_name,
)
from modules.core.runner import PipelineRunResult


def make_input_fn(answers):
    queue = list(answers)

    def input_fn(prompt):
        if not queue:
            raise AssertionError(f"Wizard asked more questions than scripted (prompt: {prompt!r})")
        return queue.pop(0)

    return input_fn


def test_slugify_project_name_normalizes_spelling_variants():
    # This is exactly the bug that produced 4 different projects/ folders
    # for the same organism: "Helicobacter pylori", "HELICOBACTER PYLORI",
    # and "helicobacter_pylori" must all resolve to one slug.
    assert slugify_project_name("Helicobacter pylori") == "helicobacter_pylori"
    assert slugify_project_name("HELICOBACTER PYLORI") == "helicobacter_pylori"
    assert slugify_project_name("helicobacter_pylori") == "helicobacter_pylori"
    assert slugify_project_name("  Helicobacter   pylori!! ") == "helicobacter_pylori"


def test_ask_project_name_accepts_suggested_default():
    input_fn = make_input_fn([""])
    assert ask_project_name("helicobacter_pylori", input_fn) == "helicobacter_pylori"


def test_ask_project_name_slugifies_custom_input():
    input_fn = make_input_fn(["My Custom Project"])
    assert ask_project_name("default_slug", input_fn) == "my_custom_project"


def test_ask_databases_parses_comma_separated_indices():
    input_fn = make_input_fn(["1,2"])
    assert ask_databases(input_fn) == ("ncbi", "ena")


def test_ask_databases_ignores_invalid_tokens():
    input_fn = make_input_fn(["1,foo,99"])
    assert ask_databases(input_fn) == ("ncbi",)


def test_ask_selected_stages_empty_input_uses_defaults():
    input_fn = make_input_fn([""])
    assert set(ask_selected_stages(input_fn)) == {"annotation", "amr", "virulence"}


def test_ask_selected_stages_custom_selection():
    input_fn = make_input_fn(["2"])
    assert ask_selected_stages(input_fn) == ("annotation",)


def test_ask_selected_stages_qc_alone_selects_nothing():
    input_fn = make_input_fn(["1"])
    assert ask_selected_stages(input_fn) == ()


def test_ask_selected_stages_all_shortcut():
    input_fn = make_input_fn(["5"])
    assert set(ask_selected_stages(input_fn)) == {"annotation", "amr", "virulence"}


def test_download_genomes_ncbi(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    calls = {}

    class FakeNCBI:
        def __init__(self, organism, genome_dir, conda_env=None):
            calls["organism"] = organism
            calls["genome_dir"] = genome_dir

        def download_limited(self, max_genomes, execute=False):
            calls["max_genomes"] = max_genomes
            calls["execute"] = execute
            return ["GCF_000001.1", "GCF_000002.1"]

    monkeypatch.setattr(cli_module, "NCBI", FakeNCBI)

    genome_dir = tmp_path / "genomes"
    download_genomes("Helicobacter pylori", ("ncbi",), 2, genome_dir)

    assert calls == {
        "organism": "Helicobacter pylori",
        "genome_dir": genome_dir,
        "max_genomes": 2,
        "execute": True,
    }


def test_download_genomes_ena_copies_files_into_genome_dir(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    genome_dir = tmp_path / "genomes"
    ena_output = tmp_path / "ena" / "genomes"
    ena_output.mkdir(parents=True)
    (ena_output / "ACC1.fasta").write_text(">ACC1\nACGT\n", encoding="utf-8")

    class FakeEna:
        def __init__(self, organism, genome_dir_arg):
            self.genome_output = ena_output

        def search(self):
            import pandas as pd

            return pd.DataFrame({"accession": ["ACC1"]})

        def download(self, accessions):
            calls["downloaded_accessions"] = list(accessions)

    calls = {}
    monkeypatch.setattr(cli_module, "ENA", FakeEna)

    download_genomes("Helicobacter pylori", ("ena",), 1, genome_dir)

    assert calls["downloaded_accessions"] == ["ACC1"]
    assert (genome_dir / "ACC1.fasta").exists()


def test_download_genomes_unwired_database_does_not_crash(tmp_path: Path, capsys):
    genome_dir = tmp_path / "genomes"
    download_genomes("Helicobacter pylori", ("gtdb",), 1, genome_dir)
    captured = capsys.readouterr()
    assert "not fully wired" in captured.out


def test_run_wizard_existing_data_flow(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    monkeypatch.setattr(cli_module, "PROJECTS_DIR", tmp_path)

    fake_result = PipelineRunResult(
        project="demo", discovered=1, valid=1, qc_pass=1, qc_fail=0
    )
    captured_kwargs = {}

    def fake_run_existing_project(config_path, **kwargs):
        captured_kwargs["config_path"] = config_path
        captured_kwargs.update(kwargs)
        return fake_result

    monkeypatch.setattr(cli_module, "run_existing_project", fake_run_existing_project)

    input_fn = make_input_fn(
        [
            "Helicobacter pylori",       # organism
            "demo",                      # project name (overrides the suggested slug)
            "1",                          # existing data
            "",                            # accept default input path
            "2",                           # how many genomes to process
            "",                            # accept default stages
        ]
    )

    result = run_wizard(input_fn)

    assert result is fake_result
    config_path = captured_kwargs["config_path"]
    assert config_path.exists()
    config = yaml.safe_load(config_path.read_text(encoding="utf-8"))
    assert config["project"]["name"] == "demo"
    assert config["project"]["organism"] == "Helicobacter pylori"
    assert config["data_mode"] == "existing"

    assert captured_kwargs["limit"] == 2
    assert captured_kwargs["execute_annotation"] is True
    assert captured_kwargs["execute_amr"] is True
    assert captured_kwargs["execute_virulence"] is True
    assert captured_kwargs["amr_organism"] == "Helicobacter_pylori"


def test_run_wizard_download_flow_invokes_ncbi_with_limit(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    monkeypatch.setattr(cli_module, "PROJECTS_DIR", tmp_path)
    monkeypatch.setattr(cli_module, "run_existing_project", lambda config_path, **kwargs: (
        PipelineRunResult(project="demo2", discovered=0, valid=0, qc_pass=0, qc_fail=0)
    ))

    calls = {}

    class FakeNCBI:
        def __init__(self, organism, genome_dir, conda_env=None):
            pass

        def download_limited(self, max_genomes, execute=False):
            calls["max_genomes"] = max_genomes
            calls["execute"] = execute
            return []

    monkeypatch.setattr(cli_module, "NCBI", FakeNCBI)

    input_fn = make_input_fn(
        [
            "Helicobacter pylori",        # organism
            "demo2",                      # project name (overrides the suggested slug)
            "2",                            # download
            "1",                            # database: ncbi
            "3",                            # genome count
            "",                              # accept default stages
        ]
    )

    run_wizard(input_fn)

    assert calls == {"max_genomes": 3, "execute": True}
