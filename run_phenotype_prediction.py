"""Genotype -> phenotype prediction over a real Genomepipe project's
already-produced Phase 17 integration output (modules.ml_prediction) --
a user-requested addition, not part of the audited roadmap Excel.

Real phenotype labels (drug susceptibility, outbreak risk, virulence
potential -- whatever a caller has real lab/surveillance records for)
are ALWAYS supplied by the caller via --labels; this script never
invents or fetches them, same contract as epidemiology's epi_metadata.
No labeled dataset ships with this project today, so this has been
verified against real genomic FEATURES (this project's own real
integration output) but not against a real labeled outcome -- an
honest, documented gap, not a hidden one.

Usage:
    .venv/bin/python3 run_phenotype_prediction.py --project NAME \
        --target "AMR resistance" --labels /path/to/labels.tsv \
        [--model random_forest|logistic_regression]

labels.tsv: two columns, tab-separated, header "genome_id\tlabel" --
genome_id must match this project's own real genome_ids (as they
appear in integration/integrated_genome_data.tsv). --target is just a
name for record-keeping (e.g. "AMR resistance", "virulence potential")
-- it does not change what's computed; the same generic classifier runs
regardless, real labels always come from --labels. Results for
different targets are kept side by side under
output/ml_prediction/<slugified target>/, never overwriting each other.
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

from modules.core.cli import slugify_project_name  # noqa: E402
from modules.core.config import build_context  # noqa: E402
from modules.ml_prediction.classifier import MODEL_BUILDERS, train_and_evaluate  # noqa: E402
from modules.ml_prediction.feature_matrix import build_feature_matrix, load_integrated_rows  # noqa: E402
from modules.ml_prediction.ml_report import (  # noqa: E402
    write_feature_importances,
    write_predictions,
    write_summary,
)

PROJECTS_ROOT = ROOT / "projects"


def load_labels(path: Path) -> dict[str, str]:
    labels: dict[str, str] = {}
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None or "genome_id" not in reader.fieldnames or "label" not in reader.fieldnames:
            raise SystemExit(f"{path} must have a header line: genome_id\\tlabel")
        for row in reader:
            genome_id = row["genome_id"].strip()
            label = row["label"].strip()
            if genome_id and label:
                labels[genome_id] = label
    return labels


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--project", required=True, help="Project name under projects/")
    parser.add_argument("--target", default="prediction", help='Name for this target, e.g. "AMR resistance"')
    parser.add_argument("--labels", required=True, type=Path, help="Real phenotype labels TSV (genome_id, label)")
    parser.add_argument("--model", default="random_forest", choices=sorted(MODEL_BUILDERS))
    args = parser.parse_args()

    project_root = PROJECTS_ROOT / args.project
    config_path = project_root / "config" / "project.yaml"
    if not config_path.is_file():
        raise SystemExit(f"No project.yaml under {project_root} -- run the wizard or get_genomes.py first.")

    context = build_context(config_path)
    integration_tsv = context.output_root / "integration" / "integrated_genome_data.tsv"
    rows = load_integrated_rows(integration_tsv)
    if not rows:
        raise SystemExit(
            f"No real integration output at {integration_tsv} yet -- run the Integration phase first "
            "(needs earlier phases' real output to join)."
        )
    print(f"Loaded {len(rows)} real genome(s) from {integration_tsv}")

    labels = load_labels(args.labels)
    print(f"Loaded {len(labels)} real label(s) from {args.labels}")

    feature_matrix = build_feature_matrix(rows)
    result = train_and_evaluate(feature_matrix, labels, model_type=args.model)

    print(f"Model: {result.model_type}  |  CV: {result.cv_strategy}  |  n={len(result.genome_ids)}")
    print(f"Balanced accuracy (cross-validated): {result.balanced_accuracy:.3f}")
    print("Top features:", ", ".join(name for name, _ in result.feature_importances[:5]))

    # slugify_project_name is a plain, project-agnostic slugifier despite
    # its name (modules.core.cli) -- reused here for the target name too.
    output_dir = context.output_root / "ml_prediction" / slugify_project_name(args.target)
    write_predictions(result, output_dir / "predictions.tsv")
    write_feature_importances(result, output_dir / "feature_importances.tsv")
    write_summary(result, output_dir / "summary.txt", target=args.target)
    print(f"Written to {output_dir}/")


if __name__ == "__main__":
    main()
