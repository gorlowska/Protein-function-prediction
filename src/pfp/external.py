"""Convert outputs of external GO predictors to the Meeting 3 CSV format.

Every method ends as one file `ProteinID,GOterm,Score`, so evaluate.py treats
external tools exactly like our own predictions.

- eggNOG-mapper: `<prefix>.emapper.annotations` (TSV, '#' comment lines, GO terms
  comma-separated in the `GOs` column, '-' if none). Threshold-free: score 1.
- DeepFRI:       `<prefix>_{MF,BP,CC}_pred_scores.json`. The CSV that DeepFRI also
  writes keeps only scores >= 0.1; the JSON holds the full score matrix (`Y_hat`).
- DeepGO-SE:     `<input>_preds_{mf,bp,cc}.tsv.gz` (protein, GO term, score; no header).

Usage:
    python src/pfp/external.py eggnog   --in test.emapper.annotations      --out output/eggnog_test.csv
    python src/pfp/external.py deepfri  --in deepfri_out/test               --out output/deepfri_test.csv
    python src/pfp/external.py deepgose --in deepgose_out/test              --out output/deepgose_test.csv
"""
import argparse
import csv
import gzip
import json
from pathlib import Path

HEADER = ["ProteinID", "GOterm", "Score"]


def _write(out, rows):
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    n = 0
    with out.open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(HEADER)
        for protein, term, score in rows:
            writer.writerow([protein, term, f"{score:.4f}"])
            n += 1
    return n


def eggnog_rows(annotations):
    """Yield (protein, GO term, 1.0) from an eggNOG-mapper .emapper.annotations file."""
    columns = None
    with open(annotations) as f:
        for line in f:
            if line.startswith("##") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                columns = [c.lstrip("#") for c in fields]
                continue
            if columns is None:
                raise ValueError(f"{annotations}: no '#query' header line")
            record = dict(zip(columns, fields))
            protein = record.get("query") or record.get("query_name")
            for term in record.get("GOs", "-").split(","):
                if term.startswith("GO:"):
                    yield protein, term, 1.0


def deepfri_rows(prefix, ontologies=("MF", "BP", "CC"), min_score=0.0):
    """Yield (protein, GO term, score) from DeepFRI `<prefix>_<ONT>_pred_scores.json` files."""
    for ontology in ontologies:
        path = Path(f"{prefix}_{ontology}_pred_scores.json")
        data = json.loads(path.read_text())
        terms = data["goterms"]
        for protein, scores in zip(data["pdb_chains"], data["Y_hat"]):
            for term, score in zip(terms, scores):
                if score >= min_score:
                    yield protein, term, float(score)


def deepgose_rows(prefix, ontologies=("mf", "bp", "cc")):
    """Yield (protein, GO term, score) from DeepGO-SE `<prefix>_preds_<ont>.tsv.gz` files."""
    for ontology in ontologies:
        with gzip.open(f"{prefix}_preds_{ontology}.tsv.gz", "rt") as f:
            for line in f:
                protein, term, score = line.split()[:3]
                yield protein, term, float(score)


CONVERTERS = {
    "eggnog": lambda path, args: eggnog_rows(path),
    "deepfri": lambda path, args: deepfri_rows(path, min_score=args.min_score),
    "deepgose": lambda path, args: deepgose_rows(path),
}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("method", choices=sorted(CONVERTERS))
    parser.add_argument("--in", dest="source", required=True,
                        help="eggnog: .emapper.annotations file; deepfri / deepgose: output prefix")
    parser.add_argument("--out", required=True, help="output CSV (ProteinID,GOterm,Score)")
    parser.add_argument("--min-score", type=float, default=0.0,
                        help="deepfri: drop scores below this value to keep the file small")
    args = parser.parse_args()
    rows = _write(args.out, CONVERTERS[args.method](args.source, args))
    print(f"Saved {rows:,} {args.method} predictions to {args.out}")
