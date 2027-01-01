"""Read-only project inventory and offline reports. Never executes extensions."""
import csv
from collections import Counter
from datetime import datetime, timezone
import hashlib
from html import escape
from io import BytesIO
import json
from pathlib import Path
import zipfile

from modules.core.pipeline_phases import PHASE_OUTPUT_MARKERS, PHASE_SHORT_LABELS, PHASE_HARD_PREREQUISITES

ROOT = Path(__file__).resolve().parents[1]
DEFAULTS = {"Coverage": "Compare stored counts with the current file inventory.",
            "Dependencies": "Check declared prerequisites and output timestamps.",
            "Versions": "Show recorded tool versions and database inventory.",
            "Performance": "Compare observed time, CPU and memory across releases."}


def inside(base, path):
    base = base.resolve()
    path = path.resolve()
    if not path.is_relative_to(base):
        raise ValueError("Path outside the selected folder")
    return path


def output_dir(root):
    return inside(root, root / "output")


def table_files(root):
    """Index summary tables only. Avoid walking per-record trees."""
    root = root.resolve()
    out = output_dir(root)
    for base in (out, root / "input", root):
        if not base.is_dir() or base.is_symlink():
            continue
        dirs = [base]
        if base != root:
            dirs.extend(d for d in base.iterdir() if not d.is_symlink() and d.is_dir())
        for folder in dirs:
            for f in folder.iterdir():
                if not f.name.startswith(("GCA_", "GCF_")) and f.suffix.lower() in {".tsv",".csv"} and not f.is_symlink() and f.is_file():
                    yield f.relative_to(root).as_posix()


def records(path):
    with path.open(encoding="utf-8-sig",newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def extension(spec):
    if not isinstance(spec,dict) or set(spec) != {"name","table"} or not all(isinstance(v,str) for v in spec.values()):
        raise ValueError("Expected name and table strings")
    path = Path(spec["table"])
    if not spec["name"].strip() or len(spec["name"])>60 or path.is_absolute() or ".." in path.parts or path.suffix.lower() not in (".tsv",".csv"):
        raise ValueError("Use a short name and a relative CSV or TSV path")
    return spec


def inspect_file(path):
    if not path.is_file():
        return "Missing"
    if not path.stat().st_size:
        return "Empty"
    if path.suffix == ".tsv":
        with path.open("rb") as stream:
            if not stream.readline().strip():
                return "Empty header"
            if not stream.readline().strip():
                return "Header only"
    return "Present"


def inventory(root, inputs, enabled=None, plugins=()):
    root = root.resolve()
    out = output_dir(root)
    enabled = set(DEFAULTS if enabled is None else enabled)
    report = {"Release": (ROOT/"VERSION").read_text().strip(),
              "Checked UTC": datetime.now(timezone.utc).isoformat(timespec="seconds"),
              "Scope":"File and metadata checks only. Presence does not establish scientific validity."}
    files = {n: inside(out,out/f) for n,f in PHASE_OUTPUT_MARKERS.items()}
    draft = files[18]
    stages = []
    for n,path in files.items():
        state = inspect_file(path)
        row = {"Stage":PHASE_SHORT_LABELS[n], "File":state,
               "Bytes":path.stat().st_size if path.is_file() else 0}
        if "Dependencies" in enabled:
            dep = PHASE_HARD_PREREQUISITES.get(n)
            row["Requires"] = PHASE_SHORT_LABELS[dep] if dep else "—"
            notes = []
            if dep and inspect_file(files[dep]) != "Present":
                notes.append("Check prerequisite")
            if dep and files[dep].is_file() and path.is_file() and files[dep].stat().st_mtime > path.stat().st_mtime:
                notes.append("Prerequisite newer")
            if path.is_file() and draft.is_file() and path.stat().st_mtime > draft.stat().st_mtime:
                notes.append("Newer than draft")
            row["Review"] = ", ".join(notes) or "—"
        stages.append(row)
    report["Stages"] = stages
    ml = inside(out, out/"ml_prediction")
    summaries = [p for p in ml.glob("*/summary.txt") if p.resolve().is_relative_to(ml) and p.is_file() and p.stat().st_size]
    report["ML summaries"] = len(summaries)
    if "Coverage" in enabled:
        selected = inside(root,root/"non_redundant_genome_ids.txt")
        ids = set(selected.read_text().split()) if selected.is_file() else None
        qc = inside(out,out/"qc/qc_report.tsv")
        statuses = Counter(r.get("status") for r in records(qc)) if qc.is_file() else None
        counts = {"Input files":inputs,"Non-redundant IDs":len(ids) if ids is not None else None,
                  "Input minus IDs":inputs-len(ids) if ids is not None else None,
                  "QC pass":statuses["PASS"] if statuses is not None else None,
                  "QC fail":statuses["FAIL"] if statuses is not None else None}
        report["Coverage"] = counts
        sets = {}
        for n in (13,1,19):
            if files[n].is_file():
                rows = [r.get("genome_id") for r in records(files[n])]
                sets[n] = {v for v in rows if v}
                counts[PHASE_SHORT_LABELS[n]+" unique IDs"] = len(sets[n])
                counts[PHASE_SHORT_LABELS[n]+" repeated or blank IDs"] = len(rows)-len(sets[n])
        if 13 in sets:
            for n in (1,19):
                if n in sets:
                    counts[PHASE_SHORT_LABELS[n]+" missing vs integration"] = len(sets[13]-sets[n])
    if "Versions" in enabled:
        versions = inside(out,out/"manuscript/tool_versions.tsv")
        report["Recorded tools"] = [{k:r.get(k,"") for k in ("tool","version","environment")} for r in records(versions)] if versions.is_file() else []
        db = ROOT/"databases"
        report["Database inventory"] = []
        if db.is_dir():
            for folder in sorted(db.iterdir()):
                if folder.is_dir() and not folder.is_symlink():
                    tag = next((folder/f for f in ("VERSION","version.txt") if (folder/f).is_file() and not (folder/f).is_symlink()),None)
                    version = "Unknown"
                    if tag:
                        with tag.open(errors="replace") as f:
                            version = f.readline(140).strip() or "Unknown"
                    report["Database inventory"].append({"Database":folder.name,"Local version":version})
    if "Performance" in enabled:
        log = inside(out,out/"logs/stage_usage.jsonl")
        report["Stage usage"] = []
        if log.is_file():
            with log.open() as f:
                for line in f:
                    try:
                        r = json.loads(line)
                        report["Stage usage"].append({k:r[k] for k in ("Release","UTC","Stage","Status","Elapsed s","CPU s","Peak sampled MiB")})
                    except (KeyError,ValueError,TypeError):
                        continue
    if plugins:
        report["Report extensions"] = []
        allowed = set(table_files(root))
        for plugin in plugins:
            spec = extension(plugin)
            table = spec["table"]
            row = {"Report":spec["name"],"Rows":None,"Columns":None}
            if table in allowed:
                with inside(root,root/table).open(encoding="utf-8-sig",newline="") as f:
                    reader = csv.reader(f,delimiter="\t" if table.endswith(".tsv") else ",")
                    row.update(Rows=0,Columns=len(next(reader,[])))
                    row["Rows"] = sum(1 for _ in reader)
            report["Report extensions"].append(row)
    return report


def html_report(report):
    def e(v):
        return escape(str(v if v is not None else "Unknown"))
    parts = ['<!doctype html><meta charset="utf-8"><title>Genomepipe | Project review</title>',
             '<style>body{font:18px Georgia,serif;max-width:1100px;margin:4% auto;color:#123356}summary{cursor:pointer;font-weight:bold;color:#076a61;padding:14px}table{border-collapse:collapse;width:100%}td,th{padding:8px;border-bottom:1px solid #cadcea;text-align:left}th{background:#e4f1fc}</style><h1>Genomepipe · Project review</h1>']
    for name,value in report.items():
        if isinstance(value,dict):
            value = [{"Measure":k,"Count":v} for k,v in value.items()]
        if not isinstance(value,list):
            parts.append(f"<p><b>{e(name)}</b> · {e(value)}</p>")
            continue
        parts.append(f"<details open><summary>{e(name)}</summary>")
        if value:
            parts.append("<table><thead><tr>"+"".join(f"<th>{e(k)}</th>" for k in value[0])+"</tr></thead><tbody>")
            for row in value:
                parts.append("<tr>"+"".join(f"<td>{e(row[k])}</td>" for k in value[0])+"</tr>")
            parts.append("</tbody></table>")
        else:
            parts.append("<p>No records available</p>")
        parts.append("</details>")
    return "".join(parts)


def package(report,root,include_draft=False):
    data={"review.html":html_report(report).encode(),"review.json":json.dumps(report,indent=2).encode()}
    if include_draft:
        out = output_dir(root)
        for name in ("manuscript.md","review_checklist.tsv","numbers.tsv","tool_versions.tsv"):
            path = inside(out,out/"manuscript"/name)
            if path.is_file():
                if path.stat().st_size>25_000_000:
                    raise ValueError("Draft attachment exceeds 25 MB")
                data[name]=path.read_bytes()
    data["SHA256SUMS"]="".join(hashlib.sha256(v).hexdigest()+"  "+k+"\n" for k,v in data.items()).encode()
    buffer=BytesIO()
    with zipfile.ZipFile(buffer,"w",zipfile.ZIP_DEFLATED) as archive:
        for name,content in data.items():
            archive.writestr(name,content)
    return buffer.getvalue()
