"""NCBI SRA read-data adapter.

SRA stores raw sequencing reads rather than genome assemblies. Execution
uses SRA Toolkit (prefetch + fasterq-dump) and therefore needs run
accessions. Organism name -> run accessions has no NCBI SRA REST search
this codebase already uses elsewhere, but ENA mirrors all of SRA's read
metadata and has a clean public search API for it (no auth needed), so
that's used here purely for *discovering* accessions; the actual read
data still comes from SRA Toolkit.
"""

from pathlib import Path
from urllib.parse import quote
from urllib.request import urlopen
import subprocess
from modules.utils.conda_exec import resolve_conda_executable


class SRA:
    source = "sra"

    ENA_SEARCH_API = "https://www.ebi.ac.uk/ena/portal/api/search"
    ENA_COUNT_API = "https://www.ebi.ac.uk/ena/portal/api/count"

    def __init__(self, organism, output_dir, conda_env=None):
        self.organism = str(organism)
        self.output_dir = Path(output_dir)
        self.conda_env = conda_env

    def _wrap_conda(self, command):
        if self.conda_env:
            return [resolve_conda_executable(), "run", "-n", self.conda_env, "--no-capture-output", *command]
        return command

    def plan(self):
        return {
            "source": self.source,
            "organism": self.organism,
            "tool": "sra-tools",
            "output_dir": str(self.output_dir),
            "execute": False,
            "data_type": "raw_reads",
            "note": "SRA execution requires run or BioProject accessions; it is not an assembly download.",
        }

    def build_run_search_url(self, limit):
        query = quote(f'tax_name("{self.organism}")')
        return (
            f"{self.ENA_SEARCH_API}?result=read_run&query={query}"
            f"&fields=run_accession&format=tsv&limit={int(limit)}"
        )

    def count_runs(self):
        """Fast total-available run count via ENA's dedicated /count
        endpoint (typically sub-second)."""
        query = quote(f'tax_name("{self.organism}")')
        url = f"{self.ENA_COUNT_API}?result=read_run&query={query}"
        with urlopen(url, timeout=30) as response:
            lines = response.read().decode("utf-8").strip().splitlines()
        return int(lines[-1])

    def list_run_accessions(self, limit):
        """Real ENA/SRA run accessions for this organism (discovery only
        -- via ENA's public read_run search, since SRA itself has no
        equivalent REST search already used in this codebase)."""
        url = self.build_run_search_url(limit)
        with urlopen(url, timeout=60) as response:
            lines = response.read().decode("utf-8").splitlines()
        return [line.strip() for line in lines[1:] if line.strip()]

    def download(self, execute=False, accessions=None):
        if not execute:
            return self.plan()
        if not accessions:
            raise ValueError("SRA execution requires one or more run/BioProject accessions.")
        self.output_dir.mkdir(parents=True, exist_ok=True)
        results = []
        for accession in accessions:
            prefetch = subprocess.run(
                self._wrap_conda(["prefetch", str(accession), "--output-directory", str(self.output_dir)]),
                text=True,
            )
            if prefetch.returncode != 0:
                raise RuntimeError(f"prefetch failed for {accession}")
            fasterq = subprocess.run(
                self._wrap_conda(["fasterq-dump", str(accession), "--outdir", str(self.output_dir)]),
                text=True,
            )
            if fasterq.returncode != 0:
                raise RuntimeError(f"fasterq-dump failed for {accession}")
            results.append(accession)
        return results

    def download_limited(self, max_runs, execute=False):
        accessions = self.list_run_accessions(max_runs)
        if not accessions:
            return []
        if not execute:
            return accessions
        self.download(execute=True, accessions=accessions)
        return accessions
