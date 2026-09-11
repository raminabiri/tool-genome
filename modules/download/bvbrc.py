"""BV-BRC genome-sequence retrieval adapter."""

import json
from pathlib import Path
from urllib.parse import quote
from urllib.request import Request, urlopen


class BVBRC:
    source = "bvbrc"

    def __init__(self, organism, output_dir, assembly_levels=()):
        self.organism = str(organism)
        self.output_dir = Path(output_dir)
        self.assembly_levels = tuple(assembly_levels)

    def build_query_url(self, max_genomes=None):
        # BV-BRC's RQL syntax (eq(field,value)) needs its parentheses and
        # comma literal -- only the value itself gets percent-encoded, not
        # the whole expression.
        query = f"eq(genome_name,{quote(self.organism)})"
        url = f"https://www.bv-brc.org/api/genome/?{query}&http_accept=application/json"
        if max_genomes is not None:
            url += f"&limit({int(max_genomes)})"
        return url

    def plan(self):
        return {
            "source": self.source,
            "search_url": self.build_query_url(),
            "sequence_endpoint": "https://www.bv-brc.org/api/genome_sequence/",
            "assembly_levels": list(self.assembly_levels),
            "output_dir": str(self.output_dir),
            "execute": False,
        }

    @staticmethod
    def _get(url, accept="application/json"):
        # BV-BRC blocks Python urllib's default User-Agent (returns 403);
        # a real browser/curl-like one is required.
        request = Request(url, headers={"Accept": accept, "User-Agent": "Genomepipe/1.0"})
        with urlopen(request, timeout=300) as response:
            return response.read()

    def download(self, execute=False, max_genomes=None):
        if not execute:
            return self.plan()
        self.output_dir.mkdir(parents=True, exist_ok=True)
        payload = json.loads(self._get(self.build_query_url(max_genomes)).decode("utf-8"))
        genomes = payload if isinstance(payload, list) else payload.get("results", payload)
        outputs = []
        for genome in genomes:
            genome_id = genome.get("genome_id")
            if not genome_id:
                continue
            query = f"eq(genome_id,{quote(genome_id)})"
            url = (
                "https://www.bv-brc.org/api/genome_sequence/?"
                f"{query}&http_accept=application/dna+fasta"
            )
            out = self.output_dir / f"{genome_id}.fna"
            out.write_bytes(self._get(url, "application/dna+fasta"))
            outputs.append(out)
        return outputs


# Backward-compatible spelling.
BVBRc = BVBRC
