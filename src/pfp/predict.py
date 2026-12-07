"""End-to-end predictor: FASTA -> one model per ontology -> CSV.

Usage (from any directory):
    python src/pfp/predict.py --fasta data/processed/splits/test.fasta \
                              --out output/predictions_test.csv

Output: one row per protein-GO-term pair, `ProteinID,GOterm,Score`.
Each protein gets three score vectors (BP, MF, CC) whose lengths equal the
corresponding vocabulary sizes (terms with >= --min-annotations training proteins).
"""
import argparse
from pathlib import Path

import torch

import config
from data import batches, encode, read_fasta
from models import build_model
from vocab import load_vocabularies


def build_models(vocabularies, model_name=config.MODEL):
    """One model per ontology, with as many outputs as vocabulary terms."""
    models = {name: build_model(model_name, n_terms=len(terms))
              for name, terms in vocabularies.items()}
    for model in models.values():
        model.eval()
    return models


@torch.no_grad()
def predict(proteins, models, batch_size=config.BATCH_SIZE, max_len=config.MAX_LEN):
    """Yield (protein IDs, {ontology: scores (B, P)}) for each batch."""
    for batch in batches(proteins, batch_size):
        ids = [protein_id for protein_id, _ in batch]
        x, mask = encode([sequence for _, sequence in batch], max_len)   # (B, N, D), (B, D)
        yield ids, {name: model(x, mask) for name, model in models.items()}


def write_predictions(path, predictions, vocabularies):
    """Write `ProteinID,GOterm,Score` rows; returns the number of rows."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = 0
    with path.open("w", newline="\n") as f:
        f.write("ProteinID,GOterm,Score\n")
        for ids, scores in predictions:
            for name, terms in vocabularies.items():
                values = scores[name].tolist()
                f.write("".join(f"{protein_id},{term},{score:.4f}\n"
                                for protein_id, row in zip(ids, values)
                                for term, score in zip(terms, row)))
                rows += len(ids) * len(terms)
    return rows


def run(fasta, out, min_annotations=config.MIN_ANNOTATIONS, model=config.MODEL,
        batch_size=config.BATCH_SIZE, max_len=config.MAX_LEN, seed=config.SEED):
    """Full pipeline; returns a small summary dictionary."""
    torch.manual_seed(seed)                       # same random scores every run
    vocabularies = load_vocabularies(min_annotations)
    models = build_models(vocabularies, model)
    proteins = read_fasta(fasta)
    rows = write_predictions(out, predict(proteins, models, batch_size, max_len), vocabularies)
    return {"proteins": len(proteins), "rows": rows,
            "vocabulary_sizes": {name: len(terms) for name, terms in vocabularies.items()}}


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description="Predict GO-term scores for proteins in a FASTA file.")
    parser.add_argument("--fasta", required=True, help="input multi-protein FASTA")
    parser.add_argument("--out", required=True, help="output CSV (ProteinID,GOterm,Score)")
    parser.add_argument("--min-annotations", type=int, default=config.MIN_ANNOTATIONS,
                        help="M: keep GO terms annotated to >= M training proteins (default %(default)s)")
    parser.add_argument("--model", default=config.MODEL, help="model name from models.MODELS")
    parser.add_argument("--batch-size", type=int, default=config.BATCH_SIZE)
    parser.add_argument("--max-len", type=int, default=config.MAX_LEN,
                        help="D: maximum sequence length (default %(default)s)")
    parser.add_argument("--seed", type=int, default=config.SEED)
    return parser.parse_args(argv)


if __name__ == "__main__":
    args = parse_args()
    summary = run(args.fasta, args.out, args.min_annotations, args.model,
                  args.batch_size, args.max_len, args.seed)
    print("Proteins:", summary["proteins"])
    print("GO terms per ontology:", summary["vocabulary_sizes"])
    print(f"Saved {summary['rows']:,} predictions to {args.out}")
