"""Rebuild per-ontology vocabularies from GO-propagated training labels.

Run from the project root after scripts/propagate_go.py (which also calls this logic):
    python src/pfp/vocab.py
"""
import pandas as pd

# Vocabulary built on train only, after propagation up is_a/part_of (roots removed).
vocab = pd.read_csv("data/processed/train_label_vocabulary_propagated.tsv", sep="\t")

ontologies = {"BP": "P", "MF": "F", "CC": "C"}

for name, letter in ontologies.items():
    terms = vocab.loc[vocab["aspect"] == letter, "go_id"]
    terms.to_csv(f"data/vocab/vocab_{name}.tsv", index=False, lineterminator="\n")
    print(name, len(terms))
