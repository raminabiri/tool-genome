from pathlib import Path

from modules.virulence.pathogenicity_islands import (
    ContigSpan,
    IslandPathConfig,
    execute_islandpath,
    merge_contigs_genbank,
    to_contig_position,
    write_contig_islands,
    parse_islandpath_output,
    plan_islandpath,
    write_pathogenicity_islands,
)


def test_plan_islandpath_builds_command(tmp_path: Path):
    config = IslandPathConfig(output_root=tmp_path / "islands")
    plan = plan_islandpath("G001", tmp_path / "G001.gbff", config)

    assert plan.command == ("islandpath",)
    assert plan.genbank_file == tmp_path / "G001.gbff"
    assert plan.output_file == tmp_path / "islands" / "G001.islands.tsv"


def test_plan_islandpath_wraps_conda_env(tmp_path: Path):
    config = IslandPathConfig(output_root=tmp_path / "islands", conda_env="islandpath_env")
    plan = plan_islandpath("G001", tmp_path / "G001.gbff", config)

    assert plan.command[0].endswith("conda")
    assert plan.command[1:5] == ("run", "-n", "islandpath_env", "--no-capture-output")


def _write_two_contig_gbff(path: Path) -> None:
    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqFeature import FeatureLocation, SeqFeature
    from Bio.SeqRecord import SeqRecord

    records = []
    for name, length in (("contig_1", 1000), ("contig_2", 600)):
        record = SeqRecord(Seq(("ATG" + "GCA" * 400)[:length]), id=name, name=name)
        record.annotations["molecule_type"] = "DNA"
        record.features.append(SeqFeature(FeatureLocation(0, 300, strand=1), type="CDS"))
        records.append(record)
    SeqIO.write(records, str(path), "genbank")


def test_merge_contigs_genbank_concatenates_and_shifts_features(tmp_path: Path):
    from Bio import SeqIO

    gbff = tmp_path / "G001.gbff"
    _write_two_contig_gbff(gbff)
    spans = merge_contigs_genbank(gbff, tmp_path / "merged.gbk")

    assert spans == (ContigSpan("contig_1", 0, 1000), ContigSpan("contig_2", 1000, 600))
    merged = SeqIO.read(str(tmp_path / "merged.gbk"), "genbank")
    assert len(merged.seq) == 1600
    assert sorted(int(f.location.start) for f in merged.features if f.type == "CDS") == [0, 1000]


def test_to_contig_position_maps_back_to_local_coordinates():
    spans = (ContigSpan("c1", 0, 1000), ContigSpan("c2", 1000, 600))
    assert to_contig_position(1, spans) == ("c1", 1)
    assert to_contig_position(1000, spans) == ("c1", 1000)
    assert to_contig_position(1001, spans) == ("c2", 1)


def test_write_contig_islands_keeps_junction_spanning_length(tmp_path: Path):
    raw = tmp_path / "raw.txt"
    raw.write_text("GI_1\t101\t300\nGI_2\t901\t1100\n", encoding="utf-8")
    out = tmp_path / "G001.islands.tsv"
    write_contig_islands(raw, (ContigSpan("c1", 0, 1000), ContigSpan("c2", 1000, 600)), out)

    islands = parse_islandpath_output("G001", out)
    assert (islands[0].contig, islands[0].start, islands[0].end, islands[0].length) == ("c1", 101, 300, 200)
    assert (islands[1].contig, islands[1].end_contig, islands[1].start, islands[1].end) == ("c1", "c2", 901, 100)
    assert islands[1].length == 200


def test_execute_islandpath_runs_tool_on_merged_genome(tmp_path: Path):
    gbff = tmp_path / "G001.gbff"
    _write_two_contig_gbff(gbff)
    fake_tool = tmp_path / "fake_dimob.sh"
    # Stand-in for Dimob.pl <input.gbk> <output.txt>: one island at merged 1001..1200.
    fake_tool.write_text('#!/bin/sh\ngrep -q "^LOCUS       merged" "$1" && printf "GI_1\\t1001\\t1200\\n" > "$2"\n')
    fake_tool.chmod(0o755)
    config = IslandPathConfig(output_root=tmp_path / "islands", executable=str(fake_tool))
    plan = plan_islandpath("G001", gbff, config)

    result = execute_islandpath(plan)

    assert result.returncode == 0
    islands = parse_islandpath_output("G001", plan.output_file)
    assert [(i.contig, i.start, i.end) for i in islands] == [("contig_2", 1, 200)]
    assert list((tmp_path / "islands").iterdir()) == [plan.output_file]  # temp files cleaned up


def test_execute_islandpath_failure_writes_no_output(tmp_path: Path):
    gbff = tmp_path / "G001.gbff"
    _write_two_contig_gbff(gbff)
    config = IslandPathConfig(output_root=tmp_path / "islands", executable="false")
    plan = plan_islandpath("G001", gbff, config)

    assert execute_islandpath(plan).returncode != 0
    assert not plan.output_file.exists()


def test_parse_islandpath_output(tmp_path: Path):
    output_file = tmp_path / "G001.islands.txt"
    output_file.write_text(
        "contig1\t1000\t5000\nGI_2\t8000\t9500\n",
        encoding="utf-8",
    )

    islands = parse_islandpath_output("G001", output_file)

    assert len(islands) == 2
    first = islands[0]
    assert first.genome_id == "G001"
    assert first.start == 1000 and first.end == 5000
    assert first.length == 4001


def test_parse_islandpath_output_missing_file_returns_empty():
    assert parse_islandpath_output("G001", None) == ()


def test_write_pathogenicity_islands(tmp_path: Path):
    output_file = tmp_path / "raw.txt"
    output_file.write_text("contig1\t100\t200\n", encoding="utf-8")
    islands = parse_islandpath_output("G001", output_file)

    output = tmp_path / "islands.tsv"
    write_pathogenicity_islands(islands, output)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == ["genome_id", "island_id", "contig", "start", "end", "end_contig", "length"]
    assert lines[1].split("\t")[0] == "G001"
