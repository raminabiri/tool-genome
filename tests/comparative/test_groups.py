from pathlib import Path

from modules.comparative.groups import load_comparison_groups_tsv, write_comparison_groups_tsv


def test_load_comparison_groups_tsv(tmp_path: Path):
    path = tmp_path / "groups.tsv"
    path.write_text(
        "genome_id\tgroup_name\tvalue\n"
        "G001\tclinical\ttrue\n"
        "G002\tclinical\tfalse\n"
        "G001\tresistant\tyes\n"
        "G002\tresistant\t0\n",
        encoding="utf-8",
    )

    groups = load_comparison_groups_tsv(path)

    assert groups == {
        "clinical": {"G001": True, "G002": False},
        "resistant": {"G001": True, "G002": False},
    }


def test_load_comparison_groups_tsv_missing_file_returns_empty():
    assert load_comparison_groups_tsv(Path("/does/not/exist.tsv")) == {}


def test_load_comparison_groups_tsv_skips_blank_rows(tmp_path: Path):
    path = tmp_path / "groups.tsv"
    path.write_text("genome_id\tgroup_name\tvalue\nG001\tclinical\ttrue\n\n", encoding="utf-8")

    groups = load_comparison_groups_tsv(path)

    assert groups == {"clinical": {"G001": True}}


def test_write_and_reload_comparison_groups_roundtrip(tmp_path: Path):
    groups = {"clinical": {"G001": True, "G002": False}}
    path = tmp_path / "groups.tsv"

    write_comparison_groups_tsv(groups, path)
    reloaded = load_comparison_groups_tsv(path)

    assert reloaded == groups
