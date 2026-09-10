from pathlib import Path

from modules.annotation.output_validator import validate_annotation_output
from modules.annotation.tool_profiles import get_tool_profile


def test_validator_accepts_bakta_specific_extensions(tmp_path: Path):
    for ext in ("gff3", "gbff", "faa", "fna"):
        (tmp_path / f"genome.{ext}").write_text("x")

    profile = get_tool_profile("bakta")
    result = validate_annotation_output("genome", tmp_path, profile.core_outputs)

    assert result.valid is True
    assert result.missing_files == ()


def test_validator_rejects_prokka_extensions_for_bakta_output(tmp_path: Path):
    # Bakta never produces .gff/.gbk; validating with Prokka's extensions
    # against real Bakta output must report them missing.
    for ext in ("gff3", "gbff", "faa", "fna"):
        (tmp_path / f"genome.{ext}").write_text("x")

    prokka_profile = get_tool_profile("prokka")
    result = validate_annotation_output("genome", tmp_path, prokka_profile.core_outputs)

    assert result.valid is False
    assert set(result.missing_files) == {"gff", "gbk"}
