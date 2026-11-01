import gzip
from pathlib import Path

from modules.genome_comparison.snippy_screen import (
    SnippyConfig,
    execute_snippy,
    parse_snps_tab,
    parse_snps_txt,
    SNIPPY_GZIP_FILES,
    plan_snippy,
    prune_snippy_output,
    unpacked_core_inputs,
    write_variant_summary,
)

# Real `snippy` output, captured from an actual run comparing two real
# H. pylori assemblies (GCA_000008525.1 as reference GenBank, GCA_000008785.1
# as the --ctgs query) -- not hand-typed.
REAL_SNPS_TAB_HEADER = "CHROM\tPOS\tTYPE\tREF\tALT\tEVIDENCE\tFTYPE\tSTRAND\tNT_POS\tAA_POS\tEFFECT\tLOCUS_TAG\tGENE\tPRODUCT"
REAL_SNPS_TAB_ROW = (
    "contig_1\t346\tsnp\tC\tT\tT:16 C:0\tCDS\t-\t288/417\t96/138\t"
    "synonymous_variant c.288G>A p.Thr96Thr\tGCIJCM_00001\tnusB\ttranscription antitermination factor NusB"
)

REAL_SNPS_TXT = (
    "DateTime\t2026-09-12T17:55:44\n"
    "ReadFiles\tfake_reads.fq\n"
    "Reference\t/path/to/reference.gbff\n"
    "ReferenceSize\t1667867\n"
    "Software\tsnippy 4.6.0\n"
    "Variant-COMPLEX\t13080\n"
    "Variant-DEL\t289\n"
    "Variant-INS\t318\n"
    "Variant-MNP\t1\n"
    "Variant-SNP\t34239\n"
    "VariantTotal\t47927\n"
)


def test_plan_snippy_builds_ctgs_command(tmp_path: Path):
    config = SnippyConfig(output_root=tmp_path / "snippy")
    plan = plan_snippy("G001", tmp_path / "ref.gbff", tmp_path / "G001.fna", config)

    assert "--ctgs" in plan.command
    assert str(tmp_path / "G001.fna") in plan.command
    assert "--ref" in plan.command
    assert str(tmp_path / "ref.gbff") in plan.command
    assert plan.output_dir == tmp_path / "snippy" / "G001"
    assert "--mincov" in plan.command and "10" in plan.command


def test_plan_snippy_wraps_conda_env(tmp_path: Path):
    config = SnippyConfig(output_root=tmp_path / "snippy", conda_env="snippy_env")
    plan = plan_snippy("G001", tmp_path / "ref.fna", tmp_path / "G001.fna", config)

    assert plan.command[0].endswith("conda")
    assert plan.command[1:5] == ("run", "-n", "snippy_env", "--no-capture-output")


def test_execute_snippy_runs_command(tmp_path: Path):
    config = SnippyConfig(output_root=tmp_path / "snippy")
    plan = plan_snippy("G001", tmp_path / "ref.fna", tmp_path / "G001.fna", config)
    fake_plan = plan.__class__(
        genome_id=plan.genome_id, reference=plan.reference, query_fasta=plan.query_fasta,
        output_dir=plan.output_dir, command=("true",),
    )

    result = execute_snippy(fake_plan)

    assert result.executed is True
    assert result.returncode == 0


def test_parse_snps_tab_real_row(tmp_path: Path):
    tab = tmp_path / "snps.tab"
    tab.write_text(REAL_SNPS_TAB_HEADER + "\n" + REAL_SNPS_TAB_ROW + "\n", encoding="utf-8")

    records = parse_snps_tab("G001", tab)

    assert len(records) == 1
    record = records[0]
    assert record.chrom == "contig_1"
    assert record.pos == "346"
    assert record.variant_type == "snp"
    assert record.gene == "nusB"
    assert "synonymous_variant" in record.effect
    assert record.product == "transcription antitermination factor NusB"


def test_parse_snps_tab_missing_file_returns_empty():
    assert parse_snps_tab("G001", None) == ()


def test_parse_snps_txt_real_format(tmp_path: Path):
    txt = tmp_path / "snps.txt"
    txt.write_text(REAL_SNPS_TXT, encoding="utf-8")

    summary = parse_snps_txt("G001", txt)

    assert summary is not None
    assert summary.total == 47927
    assert summary.variant_counts["Variant-SNP"] == 34239
    assert summary.variant_counts["Variant-DEL"] == 289


def test_write_variant_summary(tmp_path: Path):
    txt = tmp_path / "snps.txt"
    txt.write_text(REAL_SNPS_TXT, encoding="utf-8")
    summary = parse_snps_txt("G001", txt)

    output = tmp_path / "variant_summary.tsv"
    write_variant_summary((summary,), output)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t")[0] == "genome_id"
    assert "VariantTotal" in lines[0]
    assert lines[1].split("\t")[0] == "G001"
    assert lines[1].endswith("47927")


def test_prune_snippy_output_keeps_only_needed_files(tmp_path: Path):
    out = tmp_path / "g1"
    (out / "reference" / "genomes").mkdir(parents=True)
    (out / "reference" / "genomes" / "ref.fa").write_text(">r\nA\n")
    for name in ("snps.txt", "snps.log", *SNIPPY_GZIP_FILES, "snps.bam", "snps.raw.vcf", "fake_reads.fq"):
        (out / name).write_text(f"{name} content\n")
    (out / "ref.fa").symlink_to(out / "reference" / "genomes" / "ref.fa")

    prune_snippy_output(out)

    assert {path.name for path in out.iterdir()} == {
        "snps.txt", "snps.log", "snps.vcf.gz", "snps.tab.gz", "snps.aligned.fa.gz",
    }
    assert gzip.decompress((out / "snps.vcf.gz").read_bytes()) == b"snps.vcf content\n"


def test_unpacked_core_inputs_is_temporary(tmp_path: Path):
    out = tmp_path / "g1"
    out.mkdir()
    for name in SNIPPY_GZIP_FILES:
        (out / f"{name}.gz").write_bytes(gzip.compress(f"{name} content\n".encode()))

    with unpacked_core_inputs((out,)):
        assert (out / "snps.vcf").read_text() == "snps.vcf content\n"
        assert (out / "snps.aligned.fa").read_text() == "snps.aligned.fa content\n"
        assert not (out / "snps.tab").exists()

    assert not (out / "snps.vcf").exists()
    assert not (out / "snps.aligned.fa").exists()
    assert (out / "snps.vcf.gz").is_file()
