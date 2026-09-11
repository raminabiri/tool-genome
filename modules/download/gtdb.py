"""GTDB-guided genome download adapter.

GTDB's own bulk downloads only offer ALL representative genomes bundled
into one multi-gigabyte archive (genomic_files_reps/gtdb_genomes_reps.tar.gz)
-- there is no endpoint to fetch just N genomes for one species directly
from GTDB. What GTDB uniquely provides is a taxonomically curated,
dereplicated species assignment: its metadata/taxonomy TSV maps each
genome to an exact GTDB taxonomy string (e.g. "s__Helicobacter pylori")
using real NCBI accessions underneath (RS_/GB_-prefixed GCF_/GCA_
accessions). So this adapter uses GTDB only for species-accurate genome
*selection*; actual sequence retrieval reuses the already-working NCBI
accession-based download.
"""

from __future__ import annotations

import gzip
from pathlib import Path
from urllib.request import urlretrieve

from .ncbi import NCBI


class GTDB:
    source = "gtdb"

    def __init__(self, organism, output_dir, release="latest", ncbi_conda_env=None):
        self.organism = str(organism)
        self.output_dir = Path(output_dir)
        self.release = release
        self.ncbi_conda_env = ncbi_conda_env

    def taxonomy_url(self):
        return f"https://data.gtdb.ecogenomic.org/releases/{self.release}/bac120_taxonomy.tsv.gz"

    def plan(self):
        return {
            "source": self.source,
            "organism": self.organism,
            "release": self.release,
            "taxonomy_url": self.taxonomy_url(),
            "output_dir": str(self.output_dir),
            "execute": False,
            "note": "Genome selection uses GTDB taxonomy; sequence download reuses NCBI by accession.",
        }

    def _taxonomy_file(self):
        self.output_dir.mkdir(parents=True, exist_ok=True)
        local_gz = self.output_dir / "gtdb_bac120_taxonomy.tsv.gz"
        if not local_gz.exists():
            urlretrieve(self.taxonomy_url(), local_gz)
        return local_gz

    def _matching_accessions(self):
        """Yields every species-exact match, un-limited (used by both
        list_accessions and count_matches so the matching rule lives in
        exactly one place)."""
        target = f"s__{self.organism}".strip().lower()
        with gzip.open(self._taxonomy_file(), "rt", encoding="utf-8") as handle:
            for line in handle:
                accession, _, taxonomy = line.strip().partition("\t")
                if not taxonomy:
                    continue
                species = taxonomy.rsplit(";", 1)[-1].strip().lower()
                if species == target:
                    yield accession.split("_", 1)[1]

    def list_accessions(self, limit):
        """Species-exact GTDB genome accessions for this organism (NCBI
        GCA_/GCF_ accessions, with GTDB's RS_/GB_ representative-genome
        prefix stripped)."""
        accessions = []
        for accession in self._matching_accessions():
            accessions.append(accession)
            if len(accessions) >= limit:
                break
        return accessions

    def count_matches(self):
        """Total species-exact matches available (downloads/reuses the
        same taxonomy file as list_accessions, so this is cheap once
        that's already been fetched for the current project)."""
        return sum(1 for _ in self._matching_accessions())

    def download_limited(self, max_genomes, execute=False):
        accessions = self.list_accessions(max_genomes)
        if not accessions:
            return []
        if not execute:
            return accessions
        ncbi = NCBI(self.organism, self.output_dir, conda_env=self.ncbi_conda_env)
        ncbi.download_accessions(accessions, execute=True)
        return accessions

    def download(self, execute=False):
        if not execute:
            return self.plan()
        raise NotImplementedError(
            "Use download_limited(max_genomes, execute=True) -- GTDB has no "
            "endpoint for downloading an unbounded/unspecified number of genomes."
        )
