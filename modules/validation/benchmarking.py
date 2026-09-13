"""Lightweight stage-timing utility, Genomepipe Phase 18.7.

Uses only Python's stdlib `time.perf_counter()` -- no profiling
dependency added. Callers wrap a block of pipeline work in `timed_stage`
and get back a real elapsed-wall-time measurement; `write_benchmark_report`
saves a set of such measurements as a TSV for later comparison across runs
or machines.
"""

from __future__ import annotations

import time
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class StageTiming:
    stage: str
    elapsed_seconds: float
    item_count: int = 0

    @property
    def seconds_per_item(self) -> float | None:
        if self.item_count <= 0:
            return None
        return self.elapsed_seconds / self.item_count


@contextmanager
def timed_stage(stage: str, timings: list[StageTiming], item_count: int = 0):
    start = time.perf_counter()
    try:
        yield
    finally:
        elapsed = time.perf_counter() - start
        timings.append(StageTiming(stage=stage, elapsed_seconds=elapsed, item_count=item_count))


def write_benchmark_report(timings: tuple[StageTiming, ...], output: Path) -> Path:
    output.parent.mkdir(parents=True, exist_ok=True)
    lines = ["stage\telapsed_seconds\titem_count\tseconds_per_item"]
    for timing in timings:
        per_item = timing.seconds_per_item
        per_item_str = f"{per_item:.6f}" if per_item is not None else ""
        lines.append(f"{timing.stage}\t{timing.elapsed_seconds:.6f}\t{timing.item_count}\t{per_item_str}")
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return output
