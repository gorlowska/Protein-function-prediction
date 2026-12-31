"""Reference predictions for checking the evaluation itself.

- naive:  every protein gets the same score for a GO term, equal to the fraction
          of training proteins (annotated in that ontology) that carry the term.
          The standard "Naive" baseline of CAFA: a real, non-random predictor.
- oracle: the true labels of a split with score 1. Not a method: a sanity check,
          it must reach F-max = 1 and S-min = 0.

Both write the Meeting 3 CSV format `ProteinID,GOterm,Score`.

Usage:
    python src/pfp/baselines.py naive  --fasta data/processed/splits/test.fasta --out output/naive_test.csv
    python src/pfp/baselines.py oracle --split test --out output/oracle_test.csv
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

import config
from data import batches, read_fasta
from predict import write_predictions
from vocab import load_vocabularies


def naive_scores(vocabularies, vocabulary_path=config.VOCABULARY_PATH, labels_path=config.LABELS_PATH):
    """{ontology: score vector aligned with the vocabulary}: term frequency in training."""
    counts = pd.read_csv(vocabulary_path, sep="\t").set_index("go_id").n_train_proteins
    labels = pd.read_csv(labels_path, sep="\t", usecols=["protein_id", "aspect", "split"])
    train = labels[labels.split == "train"]
    scores = {}
    for name, terms in vocabularies.items():
        n_annotated = train.protein_id[train.aspect == config.ONTOLOGIES[name]].nunique()
        scores[name] = counts.loc[terms].to_numpy(dtype=float) / n_annotated
    return scores


def write_naive(fasta, out, min_annotations=config.MIN_ANNOTATIONS, batch_size=config.BATCH_SIZE):
    """Naive predictions for every protein of a FASTA file; returns the number of rows."""
    vocabularies = load_vocabularies(min_annotations)
    scores = naive_scores(vocabularies)
    proteins = read_fasta(fasta)

    def predictions():
        for batch in batches(proteins, batch_size):
            yield ([p for p, _ in batch],
                   {name: np.tile(vector, (len(batch), 1)) for name, vector in scores.items()})

    return write_predictions(out, predictions(), vocabularies)


def write_oracle(out, split=config.EVAL_SPLIT, labels_path=config.LABELS_PATH):
    """True (propagated) labels of `split` with score 1; returns the number of rows."""
    labels = pd.read_csv(labels_path, sep="\t", usecols=["protein_id", "go_id", "split"])
    labels = labels[labels.split == split]
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"ProteinID": labels.protein_id, "GOterm": labels.go_id, "Score": 1.0}).to_csv(
        out, index=False, float_format="%.4f", lineterminator="\n")
    return len(labels)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="kind", required=True)
    naive = sub.add_parser("naive", help="term-frequency baseline")
    naive.add_argument("--fasta", required=True)
    naive.add_argument("--out", required=True)
    naive.add_argument("--min-annotations", type=int, default=config.MIN_ANNOTATIONS)
    oracle = sub.add_parser("oracle", help="true labels with score 1 (sanity check)")
    oracle.add_argument("--split", default=config.EVAL_SPLIT)
    oracle.add_argument("--out", required=True)
    args = parser.parse_args()
    if args.kind == "naive":
        rows = write_naive(args.fasta, args.out, args.min_annotations)
    else:
        rows = write_oracle(args.out, args.split)
    print(f"Saved {rows:,} {args.kind} predictions to {args.out}")
