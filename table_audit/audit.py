"""Read-only, single-table audit. No row data in reports."""
import argparse
import csv
import hashlib
import json
import platform
import time
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

VERSION = "1.0"
MISSING = ("", "na", "n/a", "null", "missing", "not determined")


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def audit(path, key=None, consistent=()):
    start = time.perf_counter()
    if consistent and not key:
        raise ValueError("Consistency checks require --key")
    checksum = digest(path)
    sep = "\t" if path.suffix.lower() == ".tsv" else ","
    seen, keys, conflicts = set(), {}, set()
    blanks = Counter()
    rows = duplicates = repeated = incomplete = 0
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, delimiter=sep, strict=True)
        names = [s.strip() for s in next(reader, [])]
        if not names or not all(names) or len(set(names)) != len(names):
            raise ValueError("Expected unique, nonempty column names")
        for name in ([key] if key else []) + list(consistent):
            if name not in names:
                raise ValueError(f"Unknown column {name}")
        for row in reader:
            if len(row) != len(names):
                raise ValueError(f"Wrong column count at line {reader.line_num}")
            rows += 1
            fingerprint = hashlib.sha256(json.dumps(row).encode()).digest()
            duplicates += fingerprint in seen
            seen.add(fingerprint)
            fields = {n: (None if v.strip().casefold() in MISSING else v.strip())
                      for n, v in zip(names, row)}
            missing = [n for n in names if fields[n] is None]
            blanks.update(missing)
            incomplete += bool(missing)
            if key and fields[key] is not None:
                ident = fields[key]
                repeated += ident in keys
                prior = keys.setdefault(ident, {})
                for col in consistent:
                    value = fields[col]
                    if value is not None and prior.setdefault(col, value) != value:
                        conflicts.add(ident)
    if digest(path) != checksum:
        raise ValueError("Input changed during audit")
    return dict(version=VERSION, python=platform.python_version(),
                utc=datetime.now(timezone.utc).isoformat(), source=path.name,
                sha256=checksum, script_sha256=digest(Path(__file__)),
                delimiter=sep, key=key, consistent=list(consistent), missing_tokens=MISSING,
                rows=rows, complete_rows=rows-incomplete,
                missing={n: blanks[n] for n in names}, duplicate_rows=duplicates,
                repeated_key_rows=repeated if key else None,
                conflicting_keys=len(conflicts) if consistent else None,
                seconds=round(time.perf_counter()-start, 6))


def summarize(result):
    summary = (f"## Data quality\n\nOf {result['rows']} records, "
               f"{result['complete_rows']} had values in every column. "
               f"Exact duplicates accounted for {result['duplicate_rows']} "
               "additional records. No records were removed.\n")
    if result["key"]:
        summary += f"Additional records with repeated nonmissing keys: {result['repeated_key_rows']}.\n"
    if result["consistent"]:
        summary += f"Keys with conflicting nonmissing metadata: {result['conflicting_keys']}.\n"
    return summary


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("table", type=Path)
    cli.add_argument("destination", type=Path, help="New report directory")
    cli.add_argument("--key")
    cli.add_argument("--consistent", action="append", default=[])
    args = cli.parse_args()
    try:
        result = audit(args.table, args.key, args.consistent)
        summary = summarize(result)
        args.destination.mkdir()
        (args.destination / "audit.json").write_text(json.dumps(result, indent=2), encoding="utf8")
        (args.destination / "summary.md").write_text(summary, encoding="utf8")
    except (ValueError, OSError, csv.Error) as error:
        cli.error(str(error))


if __name__ == "__main__":
    main()
