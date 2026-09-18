from pathlib import Path

import pytest
import yaml

import modules.core.cli as cli_module
from modules.core.cli import (
    ask_databases,
    ask_project_name,
    ask_selected_stages,
    describe_available_downloads,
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


def test_read_genome_list_skips_blanks_and_comments(tmp_path: Path):
    from modules.core.cli import read_genome_list

    list_file = tmp_path / "genomes.txt"
    list_file.write_text(
        "GCA_000011725.1\n"
        "\n"
        "# a full-line comment\n"
        "GCA_000020245.1  # trailing comment\n"
        "   \n",
        encoding="utf-8",
    )

    assert read_genome_list(list_file) == ("GCA_000011725.1", "GCA_000020245.1")


def test_ask_genome_selection_by_count():
    from modules.core.cli import ask_genome_selection

    input_fn = make_input_fn(["1", "3"])
    count, genome_ids = ask_genome_selection(input_fn)
    assert count == 3
    assert genome_ids is None


def test_ask_genome_selection_default_choice_is_count():
    from modules.core.cli import ask_genome_selection

    input_fn = make_input_fn(["", "2"])
    count, genome_ids = ask_genome_selection(input_fn)
    assert count == 2
    assert genome_ids is None


def test_ask_genome_selection_by_list_file(tmp_path: Path):
    from modules.core.cli import ask_genome_selection

    list_file = tmp_path / "genomes.txt"
    list_file.write_text("GCA_1\nGCA_2\n", encoding="utf-8")

    input_fn = make_input_fn(["2", str(list_file)])
    count, genome_ids = ask_genome_selection(input_fn)
    assert count is None
    assert genome_ids == ("GCA_1", "GCA_2")


def test_ask_genome_selection_reprompts_on_missing_file(tmp_path: Path):
    from modules.core.cli import ask_genome_selection

    list_file = tmp_path / "genomes.txt"
    list_file.write_text("GCA_1\n", encoding="utf-8")

    input_fn = make_input_fn(["2", str(tmp_path / "missing.txt"), str(list_file)])
    count, genome_ids = ask_genome_selection(input_fn)
    assert genome_ids == ("GCA_1",)


def test_ask_genome_selection_shows_no_level_option_without_classifications():
    from modules.core.cli import ask_genome_selection

    input_fn = make_input_fn(["1", "2"])
    count, genome_ids = ask_genome_selection(input_fn)
    assert count == 2
    assert genome_ids is None


def test_ask_genome_selection_by_assembly_level():
    from modules.core.cli import ask_genome_selection
    from modules.qc.assembly_classification import AssemblyClassification, LEVEL_COMPLETE, LEVEL_CONTIG

    classifications = (
        AssemblyClassification("G001", Path("g1.fna"), LEVEL_COMPLETE),
        AssemblyClassification("G002", Path("g2.fna"), LEVEL_COMPLETE),
        AssemblyClassification("G003", Path("g3.fna"), LEVEL_CONTIG),
    )

    input_fn = make_input_fn(["3", "1"])
    count, genome_ids = ask_genome_selection(input_fn, classifications=classifications)

    assert count is None
    assert genome_ids == ("G001", "G002")


def test_ask_genome_selection_by_assembly_level_multiple_levels():
    from modules.core.cli import ask_genome_selection
    from modules.qc.assembly_classification import AssemblyClassification, LEVEL_COMPLETE, LEVEL_CONTIG

    classifications = (
        AssemblyClassification("G001", Path("g1.fna"), LEVEL_COMPLETE),
        AssemblyClassification("G002", Path("g2.fna"), LEVEL_CONTIG),
    )

    input_fn = make_input_fn(["3", "1,2"])
    count, genome_ids = ask_genome_selection(input_fn, classifications=classifications)

    assert count is None
    assert set(genome_ids) == {"G001", "G002"}


def test_ask_genome_selection_by_assembly_level_reprompts_on_invalid_input():
    from modules.core.cli import ask_genome_selection
    from modules.qc.assembly_classification import AssemblyClassification, LEVEL_COMPLETE

    classifications = (AssemblyClassification("G001", Path("g1.fna"), LEVEL_COMPLETE),)

    input_fn = make_input_fn(["3", "99", "1"])
    count, genome_ids = ask_genome_selection(input_fn, classifications=classifications)

    assert genome_ids == ("G001",)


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
    from modules.core.pipeline_stages import PIPELINE_STAGES

    all_choice = str(len(PIPELINE_STAGES) + 2)
    input_fn = make_input_fn([all_choice])
    assert set(ask_selected_stages(input_fn)) == {stage.key for stage in PIPELINE_STAGES}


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

        def fetch_biosample_metadata(self, accessions):
            calls["biosample_accessions"] = accessions
            return {}

    monkeypatch.setattr(cli_module, "NCBI", FakeNCBI)

    genome_dir = tmp_path / "genomes"
    download_genomes("Helicobacter pylori", ("ncbi",), 2, genome_dir)

    assert calls == {
        "organism": "Helicobacter pylori",
        "genome_dir": genome_dir,
        "max_genomes": 2,
        "execute": True,
        "biosample_accessions": ["GCF_000001.1", "GCF_000002.1"],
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


def test_describe_available_downloads_shows_counts(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys):
    class FakeENA:
        def __init__(self, organism, genome_dir):
            pass

        def count(self):
            return 9097

    class FakeSRA:
        def __init__(self, organism, output_dir, conda_env=None):
            pass

        def count_runs(self):
            return 42

    class FakeGTDB:
        def __init__(self, organism, genome_dir):
            pass

        def count_matches(self):
            return 633

    monkeypatch.setattr(cli_module, "ENA", FakeENA)
    monkeypatch.setattr(cli_module, "SRA", FakeSRA)
    monkeypatch.setattr(cli_module, "GTDB", FakeGTDB)

    describe_available_downloads("Helicobacter pylori", ("ena", "sra", "gtdb", "ncbi"), tmp_path / "genomes")

    out = capsys.readouterr().out
    assert "9097" in out
    assert "42" in out
    assert "633" in out
    assert "NCBI" in out and "not shown" in out


def test_describe_available_downloads_does_not_crash_on_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys
):
    class BrokenENA:
        def __init__(self, organism, genome_dir):
            pass

        def count(self):
            raise RuntimeError("network down")

    monkeypatch.setattr(cli_module, "ENA", BrokenENA)

    describe_available_downloads("Helicobacter pylori", ("ena",), tmp_path / "genomes")

    out = capsys.readouterr().out
    assert "could not check" in out


def test_run_wizard_existing_data_reports_found_genome_count(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys
):
    monkeypatch.setattr(cli_module, "PROJECTS_DIR", tmp_path)
    monkeypatch.setattr(
        cli_module,
        "run_existing_project",
        lambda config_path, **kwargs: PipelineRunResult(
            project="demo", discovered=0, valid=0, qc_pass=0, qc_fail=0
        ),
    )

    project_root = tmp_path / "helicobacter_pylori"
    genomes_dir = project_root / "input" / "genomes"
    genomes_dir.mkdir(parents=True)
    (genomes_dir / "g1.fasta").write_text(">g1\nACGT\n", encoding="utf-8")
    (genomes_dir / "g2.fasta").write_text(">g2\nACGT\n", encoding="utf-8")

    input_fn = make_input_fn(
        [
            "Helicobacter pylori",  # organism
            "",                       # accept suggested project name (slug)
            "1",                      # existing data
            "",                       # accept default input path
            "1",                      # select genomes by count
            "1",                      # how many genomes to process
            "0",                      # no analysis stages
        ]
    )

    run_wizard(input_fn)

    out = capsys.readouterr().out
    assert "2 genome file(s) found" in out


def test_download_genomes_unwired_database_does_not_crash(tmp_path: Path, capsys):
    genome_dir = tmp_path / "genomes"
    download_genomes("Helicobacter pylori", ("img",), 1, genome_dir)
    captured = capsys.readouterr()
    assert "not fully wired" in captured.out


def test_download_genomes_gtdb(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    calls = {}

    class FakeGTDB:
        def __init__(self, organism, genome_dir, ncbi_conda_env=None):
            calls["organism"] = organism
            calls["genome_dir"] = genome_dir

        def download_limited(self, max_genomes, execute=False):
            calls["max_genomes"] = max_genomes
            calls["execute"] = execute
            return ["GCF_000307795.1"]

    class FakeNCBI:
        def __init__(self, organism, genome_dir, conda_env=None):
            pass

        def fetch_biosample_metadata(self, accessions):
            calls["biosample_accessions"] = accessions
            return {}

    monkeypatch.setattr(cli_module, "GTDB", FakeGTDB)
    monkeypatch.setattr(cli_module, "NCBI", FakeNCBI)

    genome_dir = tmp_path / "genomes"
    download_genomes("Helicobacter pylori", ("gtdb",), 1, genome_dir)

    assert calls == {
        "organism": "Helicobacter pylori",
        "genome_dir": genome_dir,
        "max_genomes": 1,
        "execute": True,
        "biosample_accessions": ["GCF_000307795.1"],
    }


def test_download_genomes_ncbi_writes_real_biosample_metadata(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    class FakeNCBI:
        def __init__(self, organism, genome_dir, conda_env=None):
            pass

        def download_limited(self, max_genomes, execute=False):
            return ["GCF_000020245.1"]

        def fetch_biosample_metadata(self, accessions):
            return {"GCF_000020245.1": {"collection_date": "missing", "geo_loc_name": "Peru: Shimaa"}}

    monkeypatch.setattr(cli_module, "NCBI", FakeNCBI)

    genome_dir = tmp_path / "genomes"
    download_genomes("Helicobacter pylori", ("ncbi",), 1, genome_dir)

    metadata_file = genome_dir.parent / "metadata" / "biosample_metadata.tsv"
    assert metadata_file.is_file()
    assert "Peru: Shimaa" in metadata_file.read_text(encoding="utf-8")


def test_download_genomes_ncbi_biosample_fetch_failure_is_best_effort(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys
):
    """A real BioSample fetch failure (network/conda issue) must never take
    down the actual genome download that already succeeded."""

    class FakeNCBI:
        def __init__(self, organism, genome_dir, conda_env=None):
            pass

        def download_limited(self, max_genomes, execute=False):
            return ["GCF_000020245.1"]

        def fetch_biosample_metadata(self, accessions):
            raise RuntimeError("network unreachable")

    monkeypatch.setattr(cli_module, "NCBI", FakeNCBI)

    genome_dir = tmp_path / "genomes"
    download_genomes("Helicobacter pylori", ("ncbi",), 1, genome_dir)  # must not raise

    assert "could not fetch real BioSample metadata" in capsys.readouterr().out


def test_download_genomes_bvbrc(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    calls = {}

    class FakeBVBRC:
        def __init__(self, organism, genome_dir):
            calls["organism"] = organism
            calls["genome_dir"] = genome_dir

        def download(self, execute=False, max_genomes=None):
            calls["execute"] = execute
            calls["max_genomes"] = max_genomes
            return [genome_dir / "102608.4.fna"]

    monkeypatch.setattr(cli_module, "BVBRC", FakeBVBRC)

    genome_dir = tmp_path / "genomes"
    download_genomes("Helicobacter pylori", ("bvbrc",), 1, genome_dir)

    assert calls == {
        "organism": "Helicobacter pylori",
        "genome_dir": genome_dir,
        "execute": True,
        "max_genomes": 1,
    }


def test_download_genomes_sra_writes_outside_genome_dir(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    calls = {}

    class FakeSRA:
        def __init__(self, organism, output_dir, conda_env=None):
            calls["output_dir"] = output_dir

        def download_limited(self, max_runs, execute=False):
            calls["max_runs"] = max_runs
            calls["execute"] = execute
            return ["DRR014836"]

    monkeypatch.setattr(cli_module, "SRA", FakeSRA)

    genome_dir = tmp_path / "genomes"
    download_genomes("Helicobacter pylori", ("sra",), 1, genome_dir)

    assert calls["output_dir"] == tmp_path / "reads"
    assert calls["max_runs"] == 1
    assert calls["execute"] is True


def test_download_genomes_uniprot_writes_outside_genome_dir(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    calls = {}

    class FakeUniProt:
        def __init__(self, organism, output_dir):
            calls["output_dir"] = output_dir

        def download(self, execute=False, max_results=None):
            calls["execute"] = execute
            calls["max_results"] = max_results
            return calls["output_dir"] / "uniprot_proteins.fasta"

    monkeypatch.setattr(cli_module, "UniProt", FakeUniProt)

    genome_dir = tmp_path / "genomes"
    download_genomes("Helicobacter pylori", ("uniprot",), 3, genome_dir)

    assert calls["output_dir"] == tmp_path / "proteins"
    assert calls["max_results"] == 3
    assert calls["execute"] is True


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
            "1",                           # select genomes by count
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


def test_ask_pfge_enzymes_by_number():
    from modules.core.cli import ask_pfge_enzymes

    input_fn = make_input_fn(["1"])
    enzymes = ask_pfge_enzymes(input_fn)

    assert enzymes == ("NotI",)


def test_ask_pfge_enzymes_multiple_by_number():
    from modules.core.cli import ask_pfge_enzymes

    input_fn = make_input_fn(["1,2"])
    enzymes = ask_pfge_enzymes(input_fn)

    assert enzymes == ("NotI", "XbaI")


def test_ask_pfge_enzymes_by_real_name():
    from modules.core.cli import ask_pfge_enzymes

    input_fn = make_input_fn(["AscI"])
    enzymes = ask_pfge_enzymes(input_fn)

    assert enzymes == ("AscI",)


def test_ask_pfge_enzymes_skips_fake_name():
    from modules.core.cli import ask_pfge_enzymes

    input_fn = make_input_fn(["NotARealEnzyme123,NotI"])
    enzymes = ask_pfge_enzymes(input_fn)

    assert enzymes == ("NotI",)


def test_ask_pfge_enzymes_empty_input_returns_empty():
    from modules.core.cli import ask_pfge_enzymes

    input_fn = make_input_fn([""])
    enzymes = ask_pfge_enzymes(input_fn)

    assert enzymes == ()
