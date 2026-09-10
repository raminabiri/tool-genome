"""Tool-neutral annotation profiles for Genomepipe Phase 3.1.

Profiles describe capabilities and expected outputs; they do not execute tools.
"""

from dataclasses import dataclass


@dataclass(frozen=True)
class AnnotationToolProfile:
    name: str
    executable: str
    supported_outputs: tuple[str, ...]
    # Minimal subset of supported_outputs whose absence means the run failed.
    core_outputs: tuple[str, ...]
    # Generic category -> this tool's actual file extension, so callers can
    # ask for "the gff" or "the protein fasta" without knowing per-tool
    # naming (e.g. bakta's gff3/gbff vs prokka's gff/gbk).
    output_aliases: dict[str, str]
    supports_cpus: bool = True


TOOL_PROFILES = {
    "prokka": AnnotationToolProfile(
        name="prokka",
        executable="prokka",
        supported_outputs=("gff", "gbk", "faa", "fna", "tsv"),
        core_outputs=("gff", "gbk", "faa", "fna"),
        output_aliases={"gff": "gff", "genbank": "gbk", "protein": "faa", "nucleotide": "fna"},
    ),
    "bakta": AnnotationToolProfile(
        name="bakta",
        executable="bakta",
        supported_outputs=("gff3", "gbff", "faa", "ffn", "fna", "tsv"),
        core_outputs=("gff3", "gbff", "faa", "fna"),
        output_aliases={"gff": "gff3", "genbank": "gbff", "protein": "faa", "nucleotide": "fna"},
    ),
}


def get_tool_profile(tool: str) -> AnnotationToolProfile:
    key = tool.strip().lower()
    try:
        return TOOL_PROFILES[key]
    except KeyError as exc:
        raise ValueError(f"Unsupported annotation tool: {tool}") from exc
