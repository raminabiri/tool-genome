import gzip
from pathlib import Path

from modules.antimicrobial_peptides.hits import parse_amp_predictions
from modules.antimicrobial_peptides.screen import AMPScreenConfig, plan_amp_screen


def test_plan_amp_screen_builds_macrel_contigs_command(tmp_path: Path):
    fasta = tmp_path / "G001.fna"
    config = AMPScreenConfig(output_root=tmp_path / "amp")

    plan = plan_amp_screen("G001", fasta, config)

    assert plan.command[:3] == ("macrel", "contigs", "--fasta")
    assert str(fasta) in plan.command
    assert "--force" in plan.command
    assert plan.command[-2:] == ("--outtag", "G001")
    assert plan.output_file == tmp_path / "amp" / "G001.prediction.gz"


def test_parse_amp_predictions_reads_macrel_output(tmp_path: Path):
    prediction_file = tmp_path / "G001.prediction.gz"
    with gzip.open(prediction_file, "wt", encoding="utf-8") as handle:
        handle.write(
            "# Macrel version 1.2\n"
            "Access\tSequence\tAMP_family\tAMP_probability\tHemolytic\tHemolytic_probability\n"
            "pep1\tMKKLL\tCDP\t0.97\tNonHemo\t0.03\n"
        )

    candidates = parse_amp_predictions("G001", prediction_file)

    assert len(candidates) == 1
    assert candidates[0].genome_id == "G001"
    assert candidates[0].sequence == "MKKLL"
    assert candidates[0].amp_probability == 0.97
