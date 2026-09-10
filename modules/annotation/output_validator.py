from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class AnnotationValidationResult:
    genome_id: str
    valid: bool
    missing_files: tuple[str, ...] = ()


# Fallback used only when no tool-specific extensions are supplied.
REQUIRED_ANNOTATION_FILES = ("gff", "gbk", "faa", "fna")


def validate_annotation_output(
    genome_id: str,
    output_dir: Path,
    required_extensions: tuple[str, ...] = REQUIRED_ANNOTATION_FILES,
) -> AnnotationValidationResult:
    missing = tuple(
        extension
        for extension in required_extensions
        if not list(output_dir.glob(f"*.{extension}"))
    )
    return AnnotationValidationResult(
        genome_id=genome_id,
        valid=not missing,
        missing_files=missing,
    )
