from pathlib import Path

from modules.amr.abricate_screen import (
    AbricateScreenConfig,
    execute_abricate_screen,
    parse_abricate_tsv,
    plan_abricate_screen,
)

HEADER = "FILE\tSEQUENCE\tSTART\tEND\tSTRAND\tGENE\tCOVERAGE\tCOVERAGE_MAP\tGAPS\t%COVERAGE\t%IDENTITY\tDATABASE\tACCESSION\tPRODUCT\tRESISTANCE"


def _row(gene: str, product: str, resistance: str) -> str:
    return f"genome.fna\tcontig1\t1\t100\t+\t{gene}\t1-100/100\t===============\t0/0\t100.00\t98.50\tcard\tACC1\t{product}\t{resistance}"


def test_plan_builds_abricate_command(tmp_path: Path):
    config = AbricateScreenConfig(output_root=tmp_path / "amr", database="card")
    plan = plan_abricate_screen("G001", tmp_path / "G001.fna", config)

    assert plan.command == ("abricate", "--db", "card", str(tmp_path / "G001.fna"))
    assert plan.output_file == tmp_path / "amr" / "G001.card.tsv"


def test_plan_includes_thresholds_and_conda_env(tmp_path: Path):
    config = AbricateScreenConfig(
        output_root=tmp_path / "amr",
        database="vfdb",
        conda_env="genomepipe_tools",
        min_coverage=80.0,
        min_identity=90.0,
    )
    plan = plan_abricate_screen("G001", tmp_path / "G001.fna", config)

    assert plan.command[0].endswith("conda")
    assert plan.command[1:5] == ("run", "-n", "genomepipe_tools", "--no-capture-output")
    assert "--mincov" in plan.command
    assert "--minid" in plan.command


def test_execute_abricate_screen_saves_stdout_to_file(tmp_path: Path):
    config = AbricateScreenConfig(output_root=tmp_path / "amr", database="card")
    plan = plan_abricate_screen("G001", tmp_path / "G001.fna", config)

    source = tmp_path / "fake_abricate_output.tsv"
    source.write_text(HEADER + "\n" + _row("mexA", "efflux pump", "FLUOROQUINOLONE") + "\n", encoding="utf-8")

    fake_plan = plan.__class__(
        genome_id=plan.genome_id,
        input_fasta=plan.input_fasta,
        output_file=plan.output_file,
        command=("cat", str(source)),
    )

    result = execute_abricate_screen(fake_plan)

    assert result.executed is True
    assert result.returncode == 0
    assert plan.output_file.exists()
    assert "mexA" in plan.output_file.read_text(encoding="utf-8")


def test_parse_abricate_tsv(tmp_path: Path):
    tsv = tmp_path / "G001.card.tsv"
    tsv.write_text(HEADER + "\n" + _row("mexA", "multidrug efflux pump", "FLUOROQUINOLONE") + "\n", encoding="utf-8")

    hits = parse_abricate_tsv("G001", tsv, "card")

    assert len(hits) == 1
    hit = hits[0]
    assert hit.gene_symbol == "mexA"
    assert hit.sequence_name == "multidrug efflux pump"
    assert hit.drug_class == "FLUOROQUINOLONE"
    assert hit.method == "ABRICATE:card"
    assert hit.percent_identity == 98.5
    assert hit.contig == "contig1"


def test_parse_abricate_tsv_missing_file_returns_empty():
    assert parse_abricate_tsv("G001", None, "card") == ()
