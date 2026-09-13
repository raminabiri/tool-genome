"""Unified per-genome integrated data model, Genomepipe Phase 17.1-17.4.

Builds ONE combined row per genome by reading the pipeline's own real
per-genome summary/report files already written by earlier phases:
17.2 (AMR + virulence + TA + CRISPR/R-M), 17.3 (pangenome + typing +
phylogeny), 17.4 (plasmid/MGE + phenotype) -- a real, decoupled join
over real output files this pipeline already produces, not a live
cross-phase object graph threaded through one giant function. Any file
that doesn't exist (that phase wasn't run for this project) is simply
skipped -- every field defaults to a neutral value (0 / "") rather than
erroring, since not every project runs every phase.
"""

from __future__ import annotations

from dataclasses import dataclass, fields
from pathlib import Path

from modules.pangenomics.gene_presence_absence import (
    CATEGORY_CORE,
    classify_pangenome_genes,
    parse_presence_absence_rtab,
)


@dataclass(frozen=True)
class IntegratedGenomeRow:
    genome_id: str
    amr_gene_count: int = 0
    mechanism_hit_count: int = 0
    virulence_gene_count: int = 0
    ta_pair_count: int = 0
    crispr_arrays: int = 0
    cas_types: str = ""
    rm_mechanisms: str = ""
    plasmid_replicons: str = ""
    is_elements: int = 0
    prophage_hallmark_genes: int = 0
    genomic_islands: int = 0
    pangenome_core_genes: int = 0
    pangenome_accessory_genes: int = 0
    mlst_scheme: str = ""
    mlst_st: str = ""
    lineage_id: str = ""
    cluster_id: str = ""
    plasmid_contig_count: int = 0
    collection_date: str = ""
    geo_location: str = ""


def _read_tsv_rows(path: Path) -> tuple[dict[str, str], ...]:
    if not path.is_file():
        return ()
    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines:
        return ()
    header = lines[0].split("\t")
    rows = []
    for line in lines[1:]:
        if not line.strip():
            continue
        fields_values = line.split("\t")
        rows.append(dict(zip(header, fields_values)))
    return tuple(rows)


def _to_int(value: str | None) -> int:
    try:
        return int(value) if value else 0
    except ValueError:
        return 0


def _pangenome_counts_per_genome(
    rtab_path: Path, genome_ids: tuple[str, ...],
) -> tuple[dict[str, int], dict[str, int]]:
    # Real behavior (see modules.pangenomics.gene_presence_absence /
    # runner.py's Phase 10 section): Panaroo's OWN saved Rtab file on
    # disk still has its real "genome_<genome_id>" column names -- the
    # remapping back to this pipeline's genome_id only happens in-memory
    # inside the runner's Phase 10 section, it is not rewritten to the
    # file. Rebuild the same real mapping here from the known genome_ids
    # so a genome's real pangenome counts aren't silently lost to 0.
    genome_id_by_column = {f"genome_{genome_id}": genome_id for genome_id in genome_ids}
    matrix = parse_presence_absence_rtab(rtab_path, genome_id_by_column)
    if matrix is None:
        return {}, {}

    category_by_gene = {c.gene: c.category for c in classify_pangenome_genes(matrix)}
    core_counts: dict[str, int] = {genome_id: 0 for genome_id in matrix.genome_ids}
    accessory_counts: dict[str, int] = {genome_id: 0 for genome_id in matrix.genome_ids}

    for gene, presence in matrix.genes.items():
        is_core = category_by_gene.get(gene) == CATEGORY_CORE
        for genome_id, is_present in presence.items():
            if not is_present:
                continue
            if is_core:
                core_counts[genome_id] = core_counts.get(genome_id, 0) + 1
            else:
                accessory_counts[genome_id] = accessory_counts.get(genome_id, 0) + 1

    return core_counts, accessory_counts


def build_integrated_rows(output_root: Path, genome_ids: tuple[str, ...]) -> tuple[IntegratedGenomeRow, ...]:
    amr_counts = {
        r["genome_id"]: _to_int(r.get("total_amr_genes"))
        for r in _read_tsv_rows(output_root / "amr" / "amr_report.tsv")
    }
    mechanism_counts: dict[str, int] = {}
    for r in _read_tsv_rows(output_root / "amr" / "mechanism_hits.tsv"):
        genome_id = r.get("genome_id", "")
        if genome_id:
            mechanism_counts[genome_id] = mechanism_counts.get(genome_id, 0) + 1

    virulence_counts = {
        r["genome_id"]: _to_int(r.get("total_virulence_genes"))
        for r in _read_tsv_rows(output_root / "virulence" / "virulence_report.tsv")
    }
    ta_counts = {
        r["genome_id"]: _to_int(r.get("total_ta_pairs"))
        for r in _read_tsv_rows(output_root / "toxin_antitoxin" / "ta_report.tsv")
    }
    defense_by_genome = {r["genome_id"]: r for r in _read_tsv_rows(output_root / "defense" / "defense_report.tsv")}
    mge_by_genome = {
        r["genome_id"]: r for r in _read_tsv_rows(output_root / "mobile_elements" / "mobile_element_report.tsv")
    }
    mlst_by_genome = {r["genome_id"]: r for r in _read_tsv_rows(output_root / "typing" / "mlst_calls.tsv")}
    lineage_by_genome = {
        r["genome_id"]: r for r in _read_tsv_rows(output_root / "phylogeny" / "lineage_assignments.tsv")
    }
    plasmid_by_genome = {
        r["genome_id"]: r for r in _read_tsv_rows(output_root / "plasmid_hgt" / "plasmid_classification.tsv")
    }
    epi_by_genome = {r["genome_id"]: r for r in _read_tsv_rows(output_root / "epidemiology" / "epi_metadata.tsv")}
    pangenome_core, pangenome_accessory = _pangenome_counts_per_genome(
        output_root / "pangenomics" / "gene_presence_absence.Rtab", genome_ids,
    )

    rows = []
    for genome_id in genome_ids:
        defense_row = defense_by_genome.get(genome_id, {})
        mge_row = mge_by_genome.get(genome_id, {})
        mlst_row = mlst_by_genome.get(genome_id, {})
        lineage_row = lineage_by_genome.get(genome_id, {})
        plasmid_row = plasmid_by_genome.get(genome_id, {})
        epi_row = epi_by_genome.get(genome_id, {})

        rows.append(IntegratedGenomeRow(
            genome_id=genome_id,
            amr_gene_count=amr_counts.get(genome_id, 0),
            mechanism_hit_count=mechanism_counts.get(genome_id, 0),
            virulence_gene_count=virulence_counts.get(genome_id, 0),
            ta_pair_count=ta_counts.get(genome_id, 0),
            crispr_arrays=_to_int(defense_row.get("crispr_arrays")),
            cas_types=defense_row.get("cas_types", ""),
            rm_mechanisms=defense_row.get("rm_mechanisms", ""),
            plasmid_replicons=mge_row.get("plasmid_replicons", ""),
            is_elements=_to_int(mge_row.get("is_elements")),
            prophage_hallmark_genes=_to_int(mge_row.get("prophage_hallmark_genes")),
            genomic_islands=_to_int(mge_row.get("genomic_islands")),
            pangenome_core_genes=pangenome_core.get(genome_id, 0),
            pangenome_accessory_genes=pangenome_accessory.get(genome_id, 0),
            mlst_scheme=mlst_row.get("scheme", ""),
            mlst_st=mlst_row.get("st", ""),
            lineage_id=lineage_row.get("lineage_id", ""),
            cluster_id=lineage_row.get("cluster_id", ""),
            plasmid_contig_count=_to_int(plasmid_row.get("plasmid_contig_count")),
            collection_date=epi_row.get("collection_date", ""),
            geo_location=epi_row.get("geo_location", ""),
        ))
    return tuple(rows)


def write_integrated_rows(rows: tuple[IntegratedGenomeRow, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    field_names = [f.name for f in fields(IntegratedGenomeRow)]
    lines = ["\t".join(field_names)]
    for row in rows:
        lines.append("\t".join(str(getattr(row, name)) for name in field_names))
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
