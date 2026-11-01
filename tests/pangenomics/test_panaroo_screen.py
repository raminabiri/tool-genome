from dataclasses import replace
from pathlib import Path

from modules.pangenomics.panaroo_screen import PanarooConfig, execute_panaroo, plan_panaroo


def test_plan_panaroo_builds_command(tmp_path: Path):
    gffs = (tmp_path / "g1.gff3", tmp_path / "g2.gff3")
    config = PanarooConfig(output_root=tmp_path / "pan", clean_mode="strict", threads=4)

    plan = plan_panaroo(gffs, config)

    assert plan.command[0] == "panaroo"
    assert "-i" in plan.command
    assert str(gffs[0]) in plan.command
    assert str(gffs[1]) in plan.command
    assert "--clean-mode" in plan.command and "strict" in plan.command
    assert "-t" in plan.command and "4" in plan.command
    assert plan.output_dir == tmp_path / "pan"


def test_plan_panaroo_wraps_conda_env(tmp_path: Path):
    config = PanarooConfig(output_root=tmp_path / "pan", conda_env="panaroo_env")
    plan = plan_panaroo((tmp_path / "g1.gff3",), config)

    assert plan.command[0].endswith("conda")
    assert plan.command[1:5] == ("run", "-n", "panaroo_env", "--no-capture-output")


def test_execute_panaroo_runs_command(tmp_path: Path):
    config = PanarooConfig(output_root=tmp_path / "pan")
    plan = plan_panaroo((tmp_path / "g1.gff3",), config)
    fake_plan = plan.__class__(gff_paths=plan.gff_paths, output_dir=plan.output_dir, command=("true",))

    result = execute_panaroo(fake_plan)

    assert result.executed is True
    assert result.returncode == 0


def test_plan_panaroo_removes_invalid_genes_by_default(tmp_path: Path):
    gffs = (tmp_path / "a.gff3", tmp_path / "b.gff3")
    assert "--remove-invalid-genes" in plan_panaroo(gffs, PanarooConfig(output_root=tmp_path / "pan")).command
    assert "--remove-invalid-genes" not in plan_panaroo(
        gffs, PanarooConfig(output_root=tmp_path / "pan", remove_invalid_genes=False)).command


def _fake_tools(tmp_path: Path, monkeypatch, fail_batch: str | None = None) -> Path:
    """`panaroo`/`panaroo-merge` stand-ins on PATH that log their calls."""
    import os

    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    calls = tmp_path / "calls.txt"
    panaroo = bin_dir / "panaroo"
    fail = f'case "$*" in *{fail_batch}*) exit 1;; esac\n' if fail_batch else ""
    panaroo.write_text(f'#!/bin/sh\necho "panaroo $*" >> {calls}\n{fail}exit 0\n')
    merge = bin_dir / "panaroo-merge"
    merge.write_text(f'#!/bin/sh\necho "merge $*" >> {calls}\nexit 0\n')
    for tool in (panaroo, merge):
        tool.chmod(0o755)
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ['PATH']}")
    return calls


def test_split_batches_is_even_and_reproducible(tmp_path: Path):
    from modules.pangenomics.panaroo_screen import split_batches

    gffs = tuple(tmp_path / f"g{i:04d}.gff3" for i in range(1525))
    batches = split_batches(gffs, 400)
    assert len(batches) == 4 and sorted(len(b) for b in batches) == [381, 381, 381, 382]
    assert sorted(p for b in batches for p in b) == sorted(gffs)
    assert batches == split_batches(tuple(reversed(gffs)), 400)


def test_batched_run_merges_and_resumes_only_unfinished_batches(tmp_path: Path, monkeypatch):
    from modules.pangenomics.panaroo_screen import execute_panaroo_batched

    gffs = tuple(tmp_path / f"g{i}.gff3" for i in range(10))
    config = PanarooConfig(output_root=tmp_path / "pan", threads=2)

    calls = _fake_tools(tmp_path, monkeypatch, fail_batch="batch_01")
    assert execute_panaroo_batched(gffs, config, batch_size=4).returncode == 1
    assert (tmp_path / "pan" / "batches" / "batch_00" / ".panaroo_done").is_file()

    calls.unlink()
    import shutil
    shutil.rmtree(tmp_path / "bin")
    calls = _fake_tools(tmp_path, monkeypatch)
    assert execute_panaroo_batched(gffs, config, batch_size=4).returncode == 0
    lines = calls.read_text().splitlines()
    assert [l.split(" -o ")[1].split()[0].rsplit("/", 1)[1] for l in lines if l.startswith("panaroo ")] == [
        "batch_01", "batch_02"]
    assert lines[-1].startswith("merge -d") and lines[-1].count("batch_0") == 3


def test_small_sets_run_panaroo_once_without_batches(tmp_path: Path, monkeypatch):
    from modules.pangenomics.panaroo_screen import execute_panaroo_batched

    calls = _fake_tools(tmp_path, monkeypatch)
    gffs = tuple(tmp_path / f"g{i}.gff3" for i in range(3))
    assert execute_panaroo_batched(gffs, PanarooConfig(output_root=tmp_path / "pan"), batch_size=4).returncode == 0
    assert len(calls.read_text().splitlines()) == 1 and not (tmp_path / "pan" / "batches").exists()


def test_merge_uses_merge_threads_when_set(tmp_path: Path):
    from modules.pangenomics.panaroo_screen import plan_panaroo_merge
    config = PanarooConfig(output_root=tmp_path, threads=12)
    assert plan_panaroo_merge([tmp_path], config)[-1] == "12"
    assert plan_panaroo_merge([tmp_path], replace(config, merge_threads=4))[-1] == "4"


def test_ppanggolin_writes_panaroo_compatible_outputs(tmp_path: Path, monkeypatch):
    import modules.pangenomics.ppanggolin_screen as pp
    from modules.pangenomics.pangenome_stats import parse_summary_statistics
    gffs = tuple(tmp_path / f"genome_g{i}.gff3" for i in range(8))

    def fake_command(anno_list, out_dir, tmp_dir, config):
        assert anno_list.read_text().splitlines()[0] == f"genome_g0\t{gffs[0]}"
        rtab = "Gene\\t" + "\\t".join(p.stem for p in gffs) + "\\ncoreA" + "\\t1" * 8 + "\\nshellB" + "\\t1" * 4 + "\\t0" * 4 + "\\ncloudC" + "\\t0" * 7 + "\\t1\\n"
        return ["sh", "-c", f"mkdir -p {out_dir} && printf '{rtab}' > {out_dir}/gene_presence_absence.Rtab"
                            f" && echo csv > {out_dir}/matrix.csv"]
    monkeypatch.setattr(pp, "ppanggolin_command", fake_command)
    monkeypatch.setattr(pp, "write_command", lambda out_dir, config: ["true"])

    result = pp.execute_ppanggolin(gffs, pp.PpanggolinConfig(output_root=tmp_path / "pan", conda_env=None))
    assert result.returncode == 0
    stats = parse_summary_statistics(tmp_path / "pan" / "summary_statistics.txt")
    assert (stats.core_genes, stats.shell_genes, stats.cloud_genes, stats.total_genes) == (1, 1, 1, 3)
    assert (tmp_path / "pan" / "gene_presence_absence.Rtab").read_text().startswith("Gene\tgenome_g0")
    assert (tmp_path / "pan" / "gene_presence_absence.csv").is_file()


def test_ppanggolin_failure_is_reported(tmp_path: Path, monkeypatch):
    import modules.pangenomics.ppanggolin_screen as pp
    monkeypatch.setattr(pp, "ppanggolin_command", lambda *a: ["sh", "-c", "echo boom; exit 3"])
    result = pp.execute_ppanggolin((tmp_path / "a.gff3",), pp.PpanggolinConfig(output_root=tmp_path, conda_env=None))
    assert result.returncode == 3 and "boom" in result.stderr


def test_ppanggolin_builds_without_flat_files_then_writes_single_process(tmp_path: Path):
    import modules.pangenomics.ppanggolin_screen as pp
    config = pp.PpanggolinConfig(output_root=tmp_path, conda_env=None, threads=12)
    assert "--no_flat_files" in pp.ppanggolin_command(tmp_path / "a", tmp_path / "o", tmp_path / "t", config)
    write = pp.write_command(tmp_path / "o", config)
    assert write[:2] == ["ppanggolin", "write_pangenome"] and write[write.index("-c") + 1] == "1"
