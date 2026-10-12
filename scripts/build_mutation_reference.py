"""Extract reference gene sequences (sense orientation) from a reference
genome FASTA, to build a point-mutation catalog's reference_genes.fna
for ANY organism (see modules/amr/point_mutations.py).

Usage:
    .venv/bin/python scripts/build_mutation_reference.py --genome REF.fna \
        --gene NAME:CONTIG:START:END:STRAND [--gene ...] -o reference_genes.fna

START/END are 1-based inclusive (as in Bakta/GFF); STRAND is + or -.
CONTIG may be the FASTA record id or its 1-based index ("1" = first).
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from modules.amr.point_mutations import read_fasta, reverse_complement  # noqa: E402


def extract(records: dict[str, str], spec: str) -> tuple[str, str]:
    name, contig, start, end, strand = spec.split(":")
    ids = list(records)
    seq = records[ids[int(contig) - 1]] if contig.isdigit() and contig not in records else records[contig]
    piece = seq[int(start) - 1:int(end)]
    return name, reverse_complement(piece) if strand == "-" else piece


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--genome", required=True, type=Path)
    parser.add_argument("--gene", action="append", required=True)
    parser.add_argument("-o", "--output", required=True, type=Path)
    args = parser.parse_args(argv)

    records = read_fasta(args.genome)
    lines = []
    for spec in args.gene:
        name, seq = extract(records, spec)
        lines.append(f">{name} {spec}")
        lines.extend(seq[i:i + 70] for i in range(0, len(seq), 70))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"wrote {len(args.gene)} gene(s) to {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
