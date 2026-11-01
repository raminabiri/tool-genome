"""Per-position amino-acid log-probabilities from an ESM-2 protein language
model -- run inside the ESM conda env (torch + fair-esm), not the main venv.

    python esm_score.py <in.json> <out.json> [model_name]

in.json:  {"gene": "MKV...", ...}   (reference/wild-type proteins)
out.json: {"gene": {"alphabet": "ACDEFGHIKLMNPQRSTVWY",
                    "logp": [[20 floats], ...]}}   one row per residue

"Wild-type marginal" scoring (Meier et al. 2021): one forward pass on the
wild-type sequence; a substitution's score is logp[pos][mut] - logp[pos][wt].
Model weights download to ~/.cache/torch on first use.
"""

import json
import sys

import esm
import torch

AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"


def main() -> None:
    source, target = sys.argv[1], sys.argv[2]
    model_name = sys.argv[3] if len(sys.argv) > 3 else "esm2_t33_650M_UR50D"
    model, alphabet = getattr(esm.pretrained, model_name)()
    model.eval()
    converter = alphabet.get_batch_converter()
    columns = [alphabet.get_idx(a) for a in AMINO_ACIDS]
    out = {}
    with open(source, encoding="utf-8") as handle:
        proteins = json.load(handle)
    for gene, sequence in proteins.items():
        _, _, tokens = converter([(gene, sequence)])
        with torch.no_grad():
            logits = model(tokens)["logits"][0, 1:len(sequence) + 1]  # drop BOS/EOS
        logp = torch.log_softmax(logits[:, columns], dim=-1)
        out[gene] = {"alphabet": AMINO_ACIDS, "logp": logp.tolist()}
    with open(target, "w", encoding="utf-8") as handle:
        json.dump(out, handle)


if __name__ == "__main__":
    main()
