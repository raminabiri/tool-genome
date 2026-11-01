"""UFBoot support values from an unfinished IQ-TREE run's checkpoint.

IQ-TREE writes its support-annotated tree only when the run finishes. When
a long run has to be stopped (e.g. UFBoot convergence would take days
more), its checkpoint still holds the current best ML tree and the current
UFBoot tree sample; this maps that sample's split frequencies onto the
best tree -- the same numbers IQ-TREE would print had it stopped there.
Identical sequences IQ-TREE set aside are re-attached with zero branch
lengths next to the copy that stayed, as IQ-TREE itself does at the end.

    python scripts/ufboot_from_checkpoint.py <phylogeny_dir> [--prefix tree] [--out FILE]

Pure string processing (no recursion): trees of ~1,500 taxa are deep
caterpillars that overflow recursive Newick parsers.
"""

from __future__ import annotations

import argparse
import gzip
import re
from collections import Counter
from pathlib import Path

_TOKEN = re.compile(r"[(),;]|[^(),;]+")
_BOOT_LINE = re.compile(r"^ \d+: ")
_IGNORED = re.compile(r"^NOTE: (\S+) \(identical to (\S+)\) is ignored but added at the end")


def read_checkpoint(path: Path) -> tuple[str, list[tuple[int, str]]]:
    """(best tree newick, [(weight, bootstrap newick), ...]) with integer
    taxon labels, from the PhyloTree and UFBoot sections."""
    best, boots, section = None, [], None
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if not line.startswith(" "):
                section = line.rstrip().rstrip(":")
                continue
            if section == "PhyloTree" and line.startswith(" newick: "):
                best = line[len(" newick: "):].strip()
            elif section == "UFBoot" and _BOOT_LINE.match(line):
                # " 000: <n> <logl> <logl> <newick>": one line per replicate,
                # holding that replicate's best tree so far.
                boots.append((1, line.split()[-1]))
    if best is None or not boots:
        raise ValueError(f"{path}: no PhyloTree/UFBoot section")
    return best, boots


def read_taxon_names(uniqueseq_phy: Path) -> list[str]:
    """Taxon order IQ-TREE indexes the checkpoint by (sequential PHYLIP)."""
    names = []
    with uniqueseq_phy.open(encoding="utf-8") as handle:
        handle.readline()
        for line in handle:
            if line.strip():
                names.append(line.split(None, 1)[0])
    return names


def read_ignored_duplicates(log_path: Path) -> dict[str, list[str]]:
    """{kept copy: [ignored identical copies]} from IQ-TREE's log."""
    kept: dict[str, list[str]] = {}
    for line in log_path.read_text(encoding="utf-8", errors="replace").splitlines():
        match = _IGNORED.match(line)
        if match and match.group(1) not in kept.setdefault(match.group(2), []):
            kept[match.group(2)].append(match.group(1))
    return kept


def _leaf_index(token: str) -> int:
    return int(token.split(":", 1)[0])


def _canonical(mask: int, full: int) -> int:
    # Unrooted split: name it by the side without taxon 0.
    return full ^ mask if mask & 1 else mask


def split_counts(boots: list[tuple[int, str]], n_taxa: int) -> tuple[Counter, int]:
    full = (1 << n_taxa) - 1
    counts: Counter = Counter()
    total = 0
    for weight, newick in boots:
        total += weight
        stack: list[int] = [0]
        for token in _TOKEN.findall(newick):
            if token == "(":
                stack.append(0)
            elif token == ")":
                mask = stack.pop()
                stack[-1] |= mask
                counts[_canonical(mask, full)] += weight
            elif token not in ",;":
                stack[-1] |= 1 << _leaf_index(token)
    return counts, total


def annotate(best: str, names: list[str], counts: Counter, total: int,
             duplicates: dict[str, list[str]]) -> str:
    """Best tree with taxon names, support (0-100) on internal branches and
    ignored duplicates re-attached."""
    full = (1 << len(names)) - 1
    out: list[str] = []
    stack: list[int] = [0]
    previous = None
    for token in _TOKEN.findall(best):
        after_close, previous = previous == ")", token
        if token == "(":
            stack.append(0)
            out.append(token)
        elif token == ")":
            mask = stack.pop()
            stack[-1] |= mask
            out.append(")")
            if 1 < bin(mask).count("1") < len(names) - 1:
                out.append(str(round(100 * counts[_canonical(mask, full)] / total)))
        elif token in ",;":
            out.append(token)
        elif after_close:  # "[label]:length" of an internal branch; old label replaced
            _, colon, length = token.partition(":")
            out.append(colon + length)
        else:
            index, _, length = token.partition(":")
            stack[-1] |= 1 << int(index)
            name = names[int(index)]
            extra = duplicates.get(name, [])
            leaf = f"({','.join(f'{n}:0' for n in [name, *extra])})" if extra else name
            out.append(leaf + (f":{length}" if length else ""))
    return "".join(out)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("phylogeny_dir", type=Path)
    parser.add_argument("--prefix", default="tree")
    parser.add_argument("--out", type=Path)
    parser.add_argument("--names-from", type=Path,
                        help="sequential PHYLIP giving taxon order when IQ-TREE wrote no "
                             "<prefix>.uniqueseq.phy (no identical sequences): the input alignment")
    args = parser.parse_args()
    root, prefix = args.phylogeny_dir, args.prefix
    best, boots = read_checkpoint(root / f"{prefix}.ckp.gz")
    unique = root / f"{prefix}.uniqueseq.phy"
    if not unique.is_file() and args.names_from is None:
        raise SystemExit(f"no {unique}: pass --names-from <input alignment>")
    names = read_taxon_names(unique if unique.is_file() else args.names_from)
    counts, total = split_counts(boots, len(names))
    duplicates = read_ignored_duplicates(root / f"{prefix}.log")
    out = args.out or root / f"{prefix}.ufboot_checkpoint.treefile"
    out.write_text(annotate(best, names, counts, total, duplicates) + "\n", encoding="utf-8")
    print(f"{out}: {len(names)} taxa (+{sum(map(len, duplicates.values()))} duplicates), {total} UFBoot trees")


if __name__ == "__main__":
    main()
