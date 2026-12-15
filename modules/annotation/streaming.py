"""Memory-safe annotation outputs: one genome at a time.

The in-memory build (build_gene_catalog + build_functional_annotations)
holds every CDS of every genome at once; at ~9000 genomes that is tens of
GB and the process is OOM-killed. This writes the same three TSV files
(same columns, same order) while holding a single genome in memory.
"""

from __future__ import annotations

from pathlib import Path

from .functional_annotation import parse_gff_functional_annotations
from .functional_category import COG_CATEGORY_NAMES, summarize_functional_categories
from .gene_catalog import parse_gff_genes


def stream_annotation_outputs(rows, feature_types, annotation_root: Path) -> tuple[int, int, int]:
    annotation_root.mkdir(parents=True, exist_ok=True)
    letters = sorted(COG_CATEGORY_NAMES)
    catalog_entries = functional_entries = category_genomes = 0
    with (
        (annotation_root / "gene_catalog.tsv").open("w", encoding="utf-8") as gc,
        (annotation_root / "functional_annotation.tsv").open("w", encoding="utf-8") as fa,
        (annotation_root / "functional_category_summary.tsv").open("w", encoding="utf-8") as fc,
    ):
        gc.write("\t".join(["genome_id", "contig", "feature_type", "start", "end", "strand", "locus_tag", "gene", "product"]) + "\n")
        fa.write("\t".join(["genome_id", "locus_tag", "gene", "product", "cog", "go", "kegg"]) + "\n")
        fc.write("\t".join(["genome_id", "total_genes", "genes_with_category", *letters]) + "\n")
        for row in rows:
            genes = parse_gff_genes(row.genome_id, row.gff_path, feature_types)
            for e in genes:
                gc.write("\t".join([e.genome_id, e.contig, e.feature_type, str(e.start), str(e.end), e.strand, e.locus_tag, e.gene, e.product]) + "\n")
            catalog_entries += len(genes)
            del genes
            funcs = parse_gff_functional_annotations(row.genome_id, row.gff_path, feature_types)
            for e in funcs:
                fa.write("\t".join([e.genome_id, e.locus_tag, e.gene, e.product, ",".join(e.cog), ",".join(e.go), ",".join(e.kegg)]) + "\n")
            functional_entries += len(funcs)
            if funcs:
                s = summarize_functional_categories(row.genome_id, funcs)
                fc.write("\t".join([s.genome_id, str(s.total_genes), str(s.genes_with_category), *[str(s.category_counts.get(l, 0)) for l in letters]]) + "\n")
                category_genomes += 1
            del funcs
    return catalog_entries, functional_entries, category_genomes
