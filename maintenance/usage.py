"""Best-effort local accounting. Instrumentation never changes stage outcomes."""
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path
import json
import os
import threading
import time
import warnings


def report_last(phases):
    return sorted(phases, key=lambda n:(n == 18,n))


@contextmanager
def measure(root, stage):
    started = time.monotonic()
    stamp = datetime.now(timezone.utc).isoformat(timespec="seconds")
    before = os.times()
    memory = []
    stop = threading.Event()
    watcher = None
    try:
        import psutil
        proc = psutil.Process()
        def sample():
            try:
                total = 0
                for item in [proc, *proc.children(recursive=True)]:
                    try:
                        total += item.memory_info().rss
                    except psutil.Error:
                        pass
                memory[:] = [max(total, memory[0] if memory else 0)]
            except psutil.Error:
                pass
        def monitor():
            while not stop.wait(2):
                sample()
        sample()
        watcher = threading.Thread(target=monitor, daemon=True)
        watcher.start()
    except Exception:
        watcher = None
    outcome = "Interrupted or failed"
    try:
        yield
        outcome = "Returned"
    finally:
        stop.set()
        try:
            if watcher:
                watcher.join(timeout=.3)
            after = os.times()
            version = Path(__file__).resolve().parents[1]/"VERSION"
            row = {"Release":version.read_text().strip(),"UTC":stamp,"Stage":stage,
                   "Status":outcome,"Elapsed s":round(time.monotonic()-started,3),
                   "CPU s":round(sum(after[:4])-sum(before[:4]),3),
                   "Peak sampled MiB":round(memory[0]/2**20,1) if memory else None}
            path = root/"output/logs/stage_usage.jsonl"
            path.parent.mkdir(parents=True,exist_ok=True)
            if path.is_symlink() or not path.resolve().is_relative_to(root.resolve()):
                raise ValueError("Invalid metrics location")
            with path.open("a", encoding="utf8") as stream:
                stream.write(json.dumps(row)+"\n")
        except Exception as exc:
            warnings.warn(f"Stage metrics unavailable: {exc}")
