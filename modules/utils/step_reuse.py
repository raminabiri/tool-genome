"""Resume support for the per-genome screens of phases 3-7 (virulence,
toxin-antitoxin, defense, mobile elements, MLST).

Each tool writes one output file per genome. A step only counts as done
once its tool exited successfully: its output's name is then appended to
`_completed.txt` in the output directory. On a later run with reuse on,
a genome whose output is listed (and still exists) is skipped instead of
recomputed, so a reboot mid-phase no longer restarts the phase from 1.

Output directories written before this ledger existed are bootstrapped
from the files already there, except the most recently modified one:
that is the genome that was running when the old run died, and its file
may be incomplete, so it is recomputed.
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Any, Callable

logger = logging.getLogger(__name__)

LEDGER_NAME = "_completed.txt"


class StepReuse:
    def __init__(self, enabled: bool) -> None:
        self.enabled = enabled
        self.reused = 0
        self._ledgers: dict[Path, set[str]] = {}

    def _ledger(self, directory: Path) -> set[str]:
        if directory not in self._ledgers:
            ledger_file = directory / LEDGER_NAME
            if ledger_file.is_file():
                done = set(ledger_file.read_text(encoding="utf-8").split())
            else:
                done = self._bootstrap(directory, ledger_file)
            self._ledgers[directory] = done
        return self._ledgers[directory]

    @staticmethod
    def _bootstrap(directory: Path, ledger_file: Path) -> set[str]:
        if not directory.is_dir():
            return set()
        files = [path for path in directory.iterdir() if path.is_file() and path.name != LEDGER_NAME]
        if not files:
            return set()
        newest = max(files, key=lambda path: path.stat().st_mtime)
        done = {path.name for path in files if path != newest}
        ledger_file.write_text("".join(f"{name}\n" for name in sorted(done)), encoding="utf-8")
        logger.info(
            "Resume: %s had %d result(s) from an earlier run; reusing them, recomputing %s (possibly incomplete)",
            directory, len(done), newest.name,
        )
        return done

    def run(self, output_file: Path, execute: Callable[[], Any], ledger_dir: Path | None = None) -> int:
        """Return the step's returncode: 0 without running when an earlier
        completed result is reused, else whatever `execute()` returns.

        `ledger_dir` keeps one ledger for tools that write a directory per
        genome (snippy): entries are then paths relative to it, e.g.
        `GENOME/snps.txt`, instead of a ledger inside every genome dir."""
        directory = ledger_dir if ledger_dir is not None else output_file.parent
        entry = output_file.relative_to(directory).as_posix()
        # Load (or bootstrap) the ledger BEFORE anything is appended to
        # it, so a pre-ledger directory's earlier results are not lost.
        done = self._ledger(directory) if self.enabled else None
        if done is not None and output_file.is_file() and entry in done:
            self.reused += 1
            return 0
        returncode = execute().returncode
        if returncode == 0 and output_file.is_file():
            directory.mkdir(parents=True, exist_ok=True)
            with (directory / LEDGER_NAME).open("a", encoding="utf-8") as handle:
                handle.write(f"{entry}\n")
            if done is not None:
                done.add(entry)
        return returncode
