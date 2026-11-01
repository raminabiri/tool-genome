import os
from types import SimpleNamespace

from modules.utils.step_reuse import LEDGER_NAME, StepReuse


def _tool(output, returncode=0, text="result\n"):
    calls = []

    def execute():
        calls.append(output)
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(text)
        return SimpleNamespace(returncode=returncode)

    return execute, calls


def test_completed_step_is_reused_on_next_run(tmp_path):
    out = tmp_path / "vf" / "g1.vfdb.tsv"
    execute, calls = _tool(out)
    assert StepReuse(True).run(out, execute) == 0
    reuse = StepReuse(True)
    assert reuse.run(out, execute) == 0
    assert len(calls) == 1
    assert reuse.reused == 1


def test_reuse_disabled_always_runs(tmp_path):
    out = tmp_path / "vf" / "g1.vfdb.tsv"
    execute, calls = _tool(out)
    StepReuse(False).run(out, execute)
    StepReuse(False).run(out, execute)
    assert len(calls) == 2


def test_failed_step_is_not_recorded(tmp_path):
    out = tmp_path / "vf" / "g1.vfdb.tsv"
    failing, _ = _tool(out, returncode=1)
    assert StepReuse(True).run(out, failing) == 1
    execute, calls = _tool(out)
    StepReuse(True).run(out, execute)
    assert len(calls) == 1


def test_empty_output_counts_as_completed(tmp_path):
    out = tmp_path / "islands" / "g1.islands.txt"
    execute, calls = _tool(out, text="")
    StepReuse(True).run(out, execute)
    StepReuse(True).run(out, execute)
    assert len(calls) == 1


def test_pre_ledger_directory_reuses_all_but_newest_file(tmp_path):
    directory = tmp_path / "vf"
    directory.mkdir()
    old, newest = directory / "g1.vfdb.tsv", directory / "g2.vfdb.tsv"
    old.write_text("x")
    newest.write_text("partial")
    os.utime(old, (1000, 1000))
    os.utime(newest, (2000, 2000))

    reuse = StepReuse(True)
    run_old, old_calls = _tool(old)
    run_newest, newest_calls = _tool(newest)
    reuse.run(old, run_old)
    reuse.run(newest, run_newest)

    assert old_calls == [] and len(newest_calls) == 1
    assert sorted((directory / LEDGER_NAME).read_text().split()) == ["g1.vfdb.tsv", "g2.vfdb.tsv"]


def test_first_new_result_does_not_hide_pre_ledger_files(tmp_path):
    directory = tmp_path / "vf"
    directory.mkdir()
    for name, mtime in (("g1.vfdb.tsv", 1000), ("g2.vfdb.tsv", 2000)):
        (directory / name).write_text("x")
        os.utime(directory / name, (mtime, mtime))

    reuse = StepReuse(True)
    new_out = directory / "g3.vfdb.tsv"
    run_new, _ = _tool(new_out)
    reuse.run(new_out, run_new)

    run_g1, g1_calls = _tool(directory / "g1.vfdb.tsv")
    StepReuse(True).run(directory / "g1.vfdb.tsv", run_g1)
    assert g1_calls == []


def test_shared_ledger_dir_for_per_genome_output_dirs(tmp_path):
    root = tmp_path / "snippy"
    out = root / "g1" / "snps.txt"
    execute, calls = _tool(out)
    assert StepReuse(True).run(out, execute, ledger_dir=root) == 0
    assert (root / LEDGER_NAME).read_text() == "g1/snps.txt\n"
    assert not (root / "g1" / LEDGER_NAME).exists()
    reuse = StepReuse(True)
    assert reuse.run(out, execute, ledger_dir=root) == 0
    assert len(calls) == 1
    assert reuse.reused == 1


def test_shared_ledger_ignores_unlisted_genome_dir(tmp_path):
    # A genome dir left by a killed run has files but no ledger entry.
    root = tmp_path / "snippy"
    out = root / "g1" / "snps.txt"
    out.parent.mkdir(parents=True)
    out.write_text("partial\n")
    execute, calls = _tool(out)
    StepReuse(True).run(out, execute, ledger_dir=root)
    assert len(calls) == 1
