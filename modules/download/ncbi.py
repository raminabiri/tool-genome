"""NCBI Datasets genome downloader.

The downloader is fully parameterized but is only executed when the top-level
runner explicitly enables execution. Assembly choices follow the NCBI Datasets
CLI: complete, chromosome, scaffold and contig. NCBI supports comma-separated
assembly levels, which maps directly to the six Genomepipe choices.
"""

from pathlib import Path
import json
import subprocess
import zipfile

from .filter import GenomeFilter
from .config import ASSEMBLY_CHOICES
from modules.utils.conda_exec import resolve_conda_executable


class NCBI:
    source = "ncbi"

    def __init__(self, organism, genome_dir, assembly_levels=(), assembly_source="all", conda_env=None):
        self.organism = str(organism)
        self.genome_dir = Path(genome_dir)
        self.assembly_levels = tuple(assembly_levels)
        self.assembly_source = assembly_source
        self.conda_env = conda_env
        self.metadata_file = self.genome_dir / "assembly_data_report.jsonl"

    def _wrap_conda(self, command):
        if self.conda_env:
            return [resolve_conda_executable(), "run", "-n", self.conda_env, "--no-capture-output", *command]
        return command

    def build_summary_command(self):
        cmd = ["datasets", "summary", "genome", "taxon", self.organism,
               "--as-json-lines", "--limit", "all"]
        if self.assembly_levels:
            cmd += ["--assembly-level", ",".join(self.assembly_levels)]
        if self.assembly_source != "all":
            cmd += ["--assembly-source", self.assembly_source]
        return self._wrap_conda(cmd)

    def build_download_command(self, output_zip):
        cmd = [
            "datasets", "download", "genome", "taxon", self.organism,
            "--filename", str(output_zip),
            "--dehydrated",
            "--include", "genome",
        ]
        if self.assembly_levels:
            cmd += ["--assembly-level", ",".join(self.assembly_levels)]
        if self.assembly_source != "all":
            cmd += ["--assembly-source", self.assembly_source]
        return self._wrap_conda(cmd)

    def plan(self):
        return {
            "source": self.source,
            "organism": self.organism,
            "assembly_levels": list(self.assembly_levels),
            "assembly_source": self.assembly_source,
            "summary_command": self.build_summary_command(),
            "output_dir": str(self.genome_dir),
            "execute": False,
        }

    def metadata(self):
        self.genome_dir.mkdir(parents=True, exist_ok=True)
        cmd = self.build_summary_command()
        with self.metadata_file.open("w", encoding="utf-8") as out:
            result = subprocess.run(cmd, stdout=out, stderr=subprocess.PIPE,
                                    text=True, timeout=300)
        if result.returncode != 0:
            raise RuntimeError(f"NCBI metadata failed: {result.stderr.strip()}")
        return self.metadata_file

    def download(self, execute=False):
        if not execute:
            return self.plan()

        self.genome_dir.mkdir(parents=True, exist_ok=True)
        output_zip = self.genome_dir / "ncbi_genomes.zip"
        cmd = self.build_download_command(output_zip)
        result = subprocess.run(cmd, text=True)
        if result.returncode != 0:
            raise RuntimeError("NCBI genome download failed")
        if not zipfile.is_zipfile(output_zip):
            raise RuntimeError("NCBI returned an invalid genome package")
        return output_zip

    def run(self, execute=False):
        if not execute:
            return self.plan()
        self.metadata()
        return self.download(execute=True)

    def build_summary_command_limited(self, limit):
        cmd = ["datasets", "summary", "genome", "taxon", self.organism,
               "--as-json-lines", "--limit", str(limit)]
        if self.assembly_levels:
            cmd += ["--assembly-level", ",".join(self.assembly_levels)]
        if self.assembly_source != "all":
            cmd += ["--assembly-source", self.assembly_source]
        return self._wrap_conda(cmd)

    def list_accessions(self, limit):
        """Fetch up to `limit` real assembly accessions for this organism.

        Uses NCBI datasets' own --limit on the summary command (a number,
        not just "all"), so this fetches exactly the requested count from
        NCBI directly rather than downloading everything and truncating
        client-side.
        """
        cmd = self.build_summary_command_limited(limit)
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
        if result.returncode != 0:
            raise RuntimeError(f"NCBI summary failed: {result.stderr.strip()}")
        accessions = []
        for line in result.stdout.splitlines():
            line = line.strip()
            if not line:
                continue
            record = json.loads(line)
            accession = record.get("accession")
            if accession:
                accessions.append(accession)
        return accessions

    def build_download_by_accession_command(self, accessions, output_zip):
        cmd = [
            "datasets", "download", "genome", "accession", ",".join(accessions),
            "--include", "genome",
            "--filename", str(output_zip),
        ]
        return self._wrap_conda(cmd)

    def download_accessions(self, accessions, execute=False):
        """Download exactly these accessions (not dehydrated -- for a
        caller-chosen small/specific set this is simpler than the
        dehydrate+rehydrate flow used by the unrestricted taxon download).
        """
        if not accessions:
            raise ValueError("download_accessions requires at least one accession")
        if not execute:
            return {
                "source": self.source,
                "accessions": list(accessions),
                "output_dir": str(self.genome_dir),
                "execute": False,
            }

        self.genome_dir.mkdir(parents=True, exist_ok=True)
        output_zip = self.genome_dir / "ncbi_genomes.zip"
        cmd = self.build_download_by_accession_command(accessions, output_zip)
        result = subprocess.run(cmd, text=True)
        if result.returncode != 0:
            raise RuntimeError("NCBI accession download failed")
        if not zipfile.is_zipfile(output_zip):
            raise RuntimeError("NCBI returned an invalid genome package")

        with zipfile.ZipFile(output_zip, "r") as archive:
            archive.extractall(self.genome_dir)
        return output_zip

    def download_limited(self, max_genomes, execute=False):
        """Search + download in one step, capped at `max_genomes` real
        accessions -- the safe entry point for interactive/limited runs."""
        accessions = self.list_accessions(max_genomes)
        if not accessions:
            return []
        if not execute:
            return accessions
        self.download_accessions(accessions, execute=True)
        return accessions

    def fetch_biosample_metadata(self, accessions):
        """Real BioSample collection_date/geo_loc_name for exactly these
        accessions, one combined `datasets summary genome accession ...`
        call -- no extra network round-trip beyond what list_accessions
        already made, since NCBI's own summary record already nests a
        "biosample" object under "assembly_info" (confirmed against this
        project's own real assembly_data_report.jsonl, same field path
        manuscripts/case_study/run_case_study.py parses by hand).
        Returns {accession: {"collection_date": str|None, "geo_loc_name":
        str|None}} -- both are None when NCBI's own record genuinely
        doesn't carry them, which is real and common (see
        modules.epidemiology.metadata's docstring); never invented here.
        """
        if not accessions:
            return {}
        cmd = self._wrap_conda([
            "datasets", "summary", "genome", "accession", ",".join(accessions),
            "--as-json-lines",
        ])
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
        if result.returncode != 0:
            raise RuntimeError(f"NCBI biosample metadata fetch failed: {result.stderr.strip()}")
        metadata = {}
        for line in result.stdout.splitlines():
            line = line.strip()
            if not line:
                continue
            record = json.loads(line)
            accession = record.get("accession")
            if not accession:
                continue
            biosample = (record.get("assembly_info") or {}).get("biosample", {}) or {}
            metadata[accession] = {
                "collection_date": biosample.get("collection_date"),
                "geo_loc_name": biosample.get("geo_loc_name"),
            }
        return metadata

    @staticmethod
    def assembly_levels_from_choice(choice):
        if choice not in ASSEMBLY_CHOICES:
            raise ValueError(f"Invalid assembly choice: {choice}")
        return ASSEMBLY_CHOICES[choice]
