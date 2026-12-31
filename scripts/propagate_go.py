"""Krok 5: pobranie go-basic.obo, propagacja etykiet i przebudowa słowników.

Użycie (z katalogu projektu):
    python scripts/propagate_go.py [--min-train-proteins 1]
"""
from pathlib import Path
import argparse
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src.go_propagation import (download_obo, propagate_labels, verify_propagation,  # noqa: E402
                                refresh_manifest, read_tsv, write_tsv)

ASPECT_FILES = {'BP': 'P', 'MF': 'F', 'CC': 'C'}


def write_aspect_vocabularies(root):
    """data/vocab/vocab_{BP,MF,CC}.tsv z propagowanego słownika train (kolejność wg go_id)."""
    vocab = read_tsv(root / 'data/processed/train_label_vocabulary_propagated.tsv')
    sizes = {}
    for name, letter in ASPECT_FILES.items():
        terms = [r for r in vocab if r['aspect'] == letter]
        # Format jednokolumnowy jak dotąd (czyta go src/pfp/predict.py i notebook meeting 3).
        write_tsv(root / f'data/vocab/vocab_{name}.tsv', ['go_id'], [(r['go_id'],) for r in terms])
        sizes[name] = len(terms)
    return sizes


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--min-train-proteins', type=int, default=1,
                        help='minimalna liczba białek train z terminem, by wszedł do słownika')
    args = parser.parse_args()
    download_obo(ROOT)
    summary = propagate_labels(ROOT, min_train_proteins=args.min_train_proteins)
    check = verify_propagation(ROOT)
    sizes = write_aspect_vocabularies(ROOT)
    refresh_manifest(ROOT)
    print(json.dumps({'summary': summary, 'verification': check, 'vocab_files': sizes}, indent=2))


if __name__ == '__main__':
    main()
