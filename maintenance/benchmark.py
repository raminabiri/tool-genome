"""Linux-only synthetic CSV audit timing, isolated interpreter per trial."""
import json
from pathlib import Path
import platform
import resource
import subprocess
import sys
import tempfile
import time

if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as folder:
        data = Path(folder)/"inventory.csv"
        data.write_text("item,color\n" + "".join(f"{i},blue\n" for i in range(10000)))
        times = []
        for trial in range(5):
            start = time.perf_counter()
            out = Path(folder)/str(trial)
            subprocess.run([sys.executable, "-m", "table_audit.audit", str(data), str(out),
                            "--key", "item"], check=True)
            times.append(round(time.perf_counter()-start, 4))
            if json.loads((out/"audit.json").read_text())["complete_rows"] != 10000:
                raise RuntimeError("Row count mismatch")
        usage = resource.getrusage(resource.RUSAGE_CHILDREN)
        print(json.dumps(dict(python=platform.python_version(), system=platform.system(),
              architecture=platform.machine(), wall_seconds=times, max_rss_KiB=usage.ru_maxrss,
              child_cpu_s=round(usage.ru_utime+usage.ru_stime, 4)), indent=2))
