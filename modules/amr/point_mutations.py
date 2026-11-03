"""Catalog-driven point-mutation / loss-of-function resistance screening,
extending Phase 4 (AMR) for ANY organism.

AMRFinderPlus only knows the point mutations NCBI has curated for its
own short list of organisms (and, even for those, not every clinically
relevant site -- e.g. for H. pylori it has gyrA/pbp1A but not the 23S
rRNA clarithromycin sites or rdxA/frxA metronidazole loss-of-function).
This module fills that gap without hardcoding any species: everything
organism-specific lives in a catalog directory

    modules/amr/mutation_catalogs/<Organism_name>/
        catalog.tsv           -- which sites/genes, which drug, evidence
        reference_genes.fna   -- reference gene sequences, sense strand
                                 (build with scripts/build_mutation_reference.py)

and a new organism is supported by adding a new directory, no code.

catalog.tsv columns (tab-separated, '#' lines are comments):
    gene        record id in reference_genes.fna
    molecule    rna (nucleotide positions) | cds (amino-acid positions)
    effect      substitution | region | loss_of_function
    position    1-based position in the REFERENCE sequence (nt for rna,
                codon/aa for cds); "START-END" for effect=region; empty
                for loss_of_function
    ref         reference base/residue (checked against the FASTA on load,
                so a numbering mistake fails loudly instead of silently)
    alt         comma-separated resistant bases/residues, or "*" = any change
    label       literature name used in output symbols (e.g. A2143G uses
                the field's usual numbering even when it differs from the
                reference sequence's own)
    drug        drug name(s)
    drug_class  AMRFinderPlus-style class (e.g. MACROLIDE, QUINOLONE)
    evidence    e.g. established | candidate -- carried through, not judged
    note        free text / source

Each genome is aligned against the reference genes with blastn (one call
per genome); every HSP copy is checked (multi-copy rRNA operons), and a
site is reported mutant if ANY copy carries a resistant allele, with the
copy counts kept in the output. Per-site wild-type / missing calls are
written too, because prevalence needs a real denominator.
"""

from __future__ import annotations

import csv
import subprocess
from dataclasses import dataclass, field
from pathlib import Path

from modules.amr.hits import AMRHit
from modules.utils.conda_exec import resolve_conda_executable

CATALOG_ROOT = Path(__file__).resolve().parent / "mutation_catalogs"

_COMPLEMENT = str.maketrans("ACGTNacgtn-", "TGCANtgcan-")
_CODON_TABLE = {
    a + b + c: aa
    for (a, b, c), aa in zip(
        ((x, y, z) for x in "TCAG" for y in "TCAG" for z in "TCAG"),
        "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    )
}
_BLAST_FIELDS = "qseqid sseqid pident length qstart qend sstart send qlen evalue bitscore qseq sseq"

LOF_MIN_PROTEIN_FRACTION = 0.9   # protein shorter than this (vs reference) = premature stop
MIN_HSP_COVERAGE = 0.5           # ignore tiny local hits (paralog fragments)


def reverse_complement(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def translate(seq: str) -> str:
    seq = seq.upper()
    return "".join(_CODON_TABLE.get(seq[i:i + 3], "X") for i in range(0, len(seq) - 2, 3))


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, list[str]] = {}
    current = None
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                current = line[1:].split()[0]
                records[current] = []
            elif current is not None:
                records[current].append(line)
    return {key: "".join(parts).upper() for key, parts in records.items()}


# ------------------------------------------------------------------ catalog

@dataclass(frozen=True)
class CatalogEntry:
    gene: str
    molecule: str
    effect: str
    start: int | None
    end: int | None
    ref: str
    alts: tuple[str, ...]
    label: str
    drug: str
    drug_class: str
    evidence: str
    note: str = ""
    # How much resistance this one change buys: "high" (enough on its own to
    # cross a clinical breakpoint) or "low" (shifts the MIC, and usually
    # needs company at the same site). Blank is read as "high".
    level: str = "high"

    @property
    def site_id(self) -> str:
        if self.label:
            return f"{self.gene}_{self.label}"
        if self.effect == "loss_of_function":
            return f"{self.gene}_LoF"
        return f"{self.gene}_{self.ref}{self.start}"


@dataclass(frozen=True)
class MutationCatalog:
    organism: str
    entries: tuple[CatalogEntry, ...]
    references: dict[str, str] = field(repr=False)
    reference_fasta: Path = Path()


def catalog_dir_for(organism: str | None, root: Path = CATALOG_ROOT) -> Path | None:
    """Species catalog first ("Helicobacter pylori" -> Helicobacter_pylori),
    then genus-level ("Campylobacter jejuni" -> Campylobacter); None if
    this organism has no catalog yet (screening is then simply skipped)."""
    if not organism:
        return None
    words = organism.replace("_", " ").split()
    for candidate in ("_".join(words[:2]), words[0] if words else ""):
        if candidate and (root / candidate / "catalog.tsv").is_file():
            return root / candidate
    return None


def _parse_position(text: str) -> tuple[int | None, int | None]:
    text = text.strip()
    if not text:
        return None, None
    if "-" in text:
        start, end = text.split("-", 1)
        return int(start), int(end)
    return int(text), int(text)


def load_catalog(directory: Path) -> MutationCatalog:
    reference_fasta = directory / "reference_genes.fna"
    references = read_fasta(reference_fasta)
    entries: list[CatalogEntry] = []
    with (directory / "catalog.tsv").open("r", encoding="utf-8", newline="") as handle:
        rows = csv.DictReader((line for line in handle if not line.startswith("#")), delimiter="\t")
        for row in rows:
            start, end = _parse_position(row.get("position", ""))
            entry = CatalogEntry(
                gene=row["gene"].strip(),
                molecule=row["molecule"].strip().lower(),
                effect=row["effect"].strip().lower(),
                start=start,
                end=end,
                ref=row.get("ref", "").strip().upper(),
                alts=tuple(a.strip().upper() for a in row.get("alt", "").split(",") if a.strip()),
                label=row.get("label", "").strip(),
                drug=row.get("drug", "").strip(),
                drug_class=row.get("drug_class", "").strip().upper(),
                evidence=row.get("evidence", "").strip(),
                note=row.get("note", "").strip(),
                level=(row.get("level") or "high").strip().lower(),
            )
            _validate_entry(entry, references)
            entries.append(entry)
    return MutationCatalog(directory.name, tuple(entries), references, reference_fasta)


def _validate_entry(entry: CatalogEntry, references: dict[str, str]) -> None:
    if entry.gene not in references:
        raise ValueError(f"catalog gene {entry.gene!r} not in reference_genes.fna")
    if entry.molecule not in ("rna", "cds") or entry.effect not in ("substitution", "region", "loss_of_function"):
        raise ValueError(f"catalog row {entry.site_id}: bad molecule/effect")
    if entry.effect != "substitution" or not entry.ref:
        return
    seq = references[entry.gene]
    observed = seq[entry.start - 1] if entry.molecule == "rna" else translate(seq)[entry.start - 1]
    if observed != entry.ref:
        raise ValueError(
            f"catalog row {entry.site_id}: reference has {observed!r} at {entry.start}, catalog says {entry.ref!r}"
        )


# ------------------------------------------------------------------ alignment

@dataclass(frozen=True)
class HSP:
    gene: str
    contig: str
    pident: float
    qstart: int
    qend: int
    qlen: int
    qseq: str
    sseq: str

    @property
    def coverage(self) -> float:
        return (self.qend - self.qstart + 1) / self.qlen if self.qlen else 0.0

    def subject_at(self, position: int) -> str | None:
        """Subject base aligned to reference position (1-based); '-' for a
        deletion, None if this HSP doesn't span it."""
        if not self.qstart <= position <= self.qend:
            return None
        q = self.qstart - 1
        for qc, sc in zip(self.qseq, self.sseq):
            if qc != "-":
                q += 1
                if q == position:
                    return sc
        return None

    def codon_at(self, codon: int) -> str | None:
        """Subject codon for reference codon number (1-based). None if not
        spanned; contains '-' or is longer than 3 when an indel hits it."""
        first, last = 3 * codon - 2, 3 * codon
        if not (self.qstart <= first and last <= self.qend):
            return None
        q = self.qstart - 1
        out: list[str] = []
        for qc, sc in zip(self.qseq, self.sseq):
            if qc != "-":
                q += 1
            if first <= q <= last and not (qc == "-" and q == last):
                out.append(sc)
            if q > last:
                break
        return "".join(out)


def parse_blast_tabular(text: str) -> tuple[HSP, ...]:
    hsps = []
    for line in text.splitlines():
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 13:
            continue
        hsps.append(HSP(
            gene=parts[0], contig=parts[1], pident=float(parts[2]),
            qstart=int(parts[4]), qend=int(parts[5]), qlen=int(parts[8]),
            qseq=parts[11].upper(), sseq=parts[12].upper(),
        ))
    return tuple(hsps)


def blast_command(catalog: MutationCatalog, genome_fasta: Path, conda_env: str | None) -> list[str]:
    command = [
        "blastn", "-query", str(catalog.reference_fasta), "-subject", str(genome_fasta),
        "-outfmt", f"6 {_BLAST_FIELDS}", "-evalue", "1e-20", "-max_target_seqs", "50",
        "-dust", "no",
    ]
    if conda_env:
        command = [resolve_conda_executable(), "run", "-n", conda_env, "--no-capture-output", *command]
    return command


def run_blast(catalog: MutationCatalog, genome_fasta: Path, conda_env: str | None) -> tuple[tuple[HSP, ...], str]:
    completed = subprocess.run(blast_command(catalog, genome_fasta, conda_env), capture_output=True, text=True)
    if completed.returncode != 0:
        return (), completed.stderr[-2000:] or f"blastn exited {completed.returncode}"
    return parse_blast_tabular(completed.stdout), ""


# ------------------------------------------------------------------ calling

@dataclass(frozen=True)
class SiteCall:
    genome_id: str
    site_id: str
    gene: str
    status: str          # resistant | wild_type | other_change | missing
    observed: str        # e.g. "G" / "K" / "Q50*" / "absent"
    copies_resistant: int
    copies_total: int
    entry: CatalogEntry


def _good_hsps(hsps: tuple[HSP, ...], gene: str) -> list[HSP]:
    return [h for h in hsps if h.gene == gene and h.coverage >= MIN_HSP_COVERAGE]


def _call_substitution(entry: CatalogEntry, hsps: list[HSP], reference: str) -> tuple[str, str, int, int]:
    observed_values: list[str] = []
    resistant = 0
    for hsp in hsps:
        if entry.molecule == "rna":
            value = hsp.subject_at(entry.start)
        else:
            codon = hsp.codon_at(entry.start)
            value = None if codon is None else ("indel" if len(codon) != 3 or "-" in codon else translate(codon))
        if value is None:
            continue
        observed_values.append(value)
        if value != entry.ref and (entry.alts == ("*",) or value in entry.alts):
            resistant += 1
    if not observed_values:
        return "missing", "", 0, 0
    distinct = ",".join(sorted(set(observed_values)))
    if resistant:
        return "resistant", distinct, resistant, len(observed_values)
    if all(v == entry.ref for v in observed_values):
        return "wild_type", distinct, 0, len(observed_values)
    return "other_change", distinct, 0, len(observed_values)


def _call_region(entry: CatalogEntry, hsps: list[HSP], reference: str) -> tuple[str, str, int, int]:
    ref_protein = translate(reference) if entry.molecule == "cds" else reference
    changes_per_copy: list[list[str]] = []
    for hsp in hsps:
        changes: list[str] = []
        spanned = False
        for pos in range(entry.start, entry.end + 1):
            if entry.molecule == "cds":
                codon = hsp.codon_at(pos)
                value = None if codon is None else ("X" if len(codon) != 3 or "-" in codon else translate(codon))
            else:
                value = hsp.subject_at(pos)
            if value is None:
                continue
            spanned = True
            if value != ref_protein[pos - 1]:
                changes.append(f"{ref_protein[pos - 1]}{pos}{value}")
        if spanned:
            changes_per_copy.append(changes)
    if not changes_per_copy:
        return "missing", "", 0, 0
    mutant = [c for c in changes_per_copy if c]
    if mutant:
        return "resistant", ";".join(sorted({x for c in mutant for x in c})), len(mutant), len(changes_per_copy)
    return "wild_type", "", 0, len(changes_per_copy)


def _call_loss_of_function(entry: CatalogEntry, hsps: list[HSP], reference: str) -> tuple[str, str, int, int]:
    if not hsps:
        return "missing", "absent", 0, 0
    best = max(hsps, key=lambda h: (h.coverage, h.pident))
    if best.coverage < 0.95:
        return "missing", f"partial({best.coverage:.0%})", 0, 1
    subject = best.sseq.replace("-", "")
    ref_len = len(reference) // 3
    protein = translate(subject)
    stop = protein.find("*")
    if 0 <= stop < LOF_MIN_PROTEIN_FRACTION * (ref_len - 1):
        return "resistant", f"{translate(reference)[stop]}{stop + 1}*", 1, 1
    shift_at = first_frameshift(best)
    if shift_at is not None and shift_at < LOF_MIN_PROTEIN_FRACTION * len(reference):
        return "resistant", f"frameshift@{shift_at}", 1, 1
    return "wild_type", "intact", 0, 1


def first_frameshift(hsp: HSP) -> int | None:
    """Reference position where the net indel length first stops being a
    multiple of 3 (and stays so to the end of the alignment); None if the
    reading frame is intact or restored (compensating indels)."""
    offset = 0
    q = hsp.qstart - 1
    first_shift = None
    for qc, sc in zip(hsp.qseq, hsp.sseq):
        if qc != "-":
            q += 1
        if qc == "-":
            offset += 1
        elif sc == "-":
            offset -= 1
        else:
            continue
        if offset % 3 and first_shift is None:
            first_shift = q
        elif offset % 3 == 0:
            first_shift = None
    return first_shift


_CALLERS = {
    "substitution": _call_substitution,
    "region": _call_region,
    "loss_of_function": _call_loss_of_function,
}


def call_sites(genome_id: str, catalog: MutationCatalog, hsps: tuple[HSP, ...]) -> tuple[SiteCall, ...]:
    calls = []
    for entry in catalog.entries:
        reference = catalog.references[entry.gene]
        status, observed, n_res, n_total = _CALLERS[entry.effect](entry, _good_hsps(hsps, entry.gene), reference)
        calls.append(SiteCall(genome_id, entry.site_id, entry.gene, status, observed, n_res, n_total, entry))
    return tuple(calls)


def calls_to_hits(calls: tuple[SiteCall, ...]) -> tuple[AMRHit, ...]:
    """Resistant calls as AMRHit rows, so they flow into the same
    amr_hits / genotype matrix / report as AMRFinderPlus + abricate."""
    hits = []
    for call in calls:
        if call.status != "resistant":
            continue
        entry = call.entry
        if entry.effect == "substitution":
            symbol = f"{entry.gene}_{entry.label}" if entry.label else f"{entry.gene}_{entry.ref}{entry.start}{call.observed}"
        elif entry.effect == "region":
            symbol = f"{entry.gene}_{entry.label or 'region'}"
        else:
            symbol = f"{entry.gene}_LoF"
        hits.append(AMRHit(
            genome_id=call.genome_id,
            gene_symbol=symbol,
            sequence_name=f"{entry.drug} {entry.effect} ({call.observed}; {call.copies_resistant}/{call.copies_total} copies; {entry.evidence})",
            element_type="AMR",
            element_subtype="POINT" if entry.effect != "loss_of_function" else "LOSS_OF_FUNCTION",
            drug_class=entry.drug_class,
            subclass=entry.drug.upper(),
            method="POINT_CATALOG",
            percent_coverage=100.0,
            percent_identity=0.0,
        ))
    return tuple(hits)


# ------------------------------------------------------------------ per-genome files

CALL_HEADER = ["genome_id", "site_id", "gene", "status", "observed", "copies_resistant", "copies_total",
               "drug", "drug_class", "evidence"]


def write_site_calls(calls: tuple[SiteCall, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    lines = ["\t".join(CALL_HEADER)]
    for c in calls:
        lines.append("\t".join([
            c.genome_id, c.site_id, c.gene, c.status, c.observed, str(c.copies_resistant), str(c.copies_total),
            c.entry.drug, c.entry.drug_class, c.entry.evidence,
        ]))
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")


def read_site_calls(path: Path, catalog: MutationCatalog) -> tuple[SiteCall, ...] | None:
    """Re-reads a per-genome call file written for the SAME catalog (all
    site ids present); None if missing/stale, so the genome is redone."""
    if not path.is_file():
        return None
    by_site = {e.site_id: e for e in catalog.entries}
    with path.open("r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if {r["site_id"] for r in rows} != set(by_site):
        return None
    return tuple(
        SiteCall(r["genome_id"], r["site_id"], r["gene"], r["status"], r["observed"],
                 int(r["copies_resistant"]), int(r["copies_total"]), by_site[r["site_id"]])
        for r in rows
    )


@dataclass(frozen=True)
class MutationScreenResult:
    genome_id: str
    calls: tuple[SiteCall, ...]
    error: str = ""
    reused: bool = False


def screen_genome(
    genome_id: str,
    genome_fasta: Path,
    catalog: MutationCatalog,
    output_root: Path,
    conda_env: str | None = None,
    reuse_existing: bool = True,
) -> MutationScreenResult:
    out = output_root / f"{genome_id}.tsv"
    if reuse_existing:
        existing = read_site_calls(out, catalog)
        if existing is not None:
            return MutationScreenResult(genome_id, existing, reused=True)
    hsps, error = run_blast(catalog, genome_fasta, conda_env)
    if error:
        return MutationScreenResult(genome_id, (), error=error)
    calls = call_sites(genome_id, catalog, hsps)
    write_site_calls(calls, out)
    return MutationScreenResult(genome_id, calls)


def write_all_site_calls(calls: tuple[SiteCall, ...], output: Path) -> None:
    write_site_calls(calls, output)
