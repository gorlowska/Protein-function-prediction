"""Training / evaluation targets from the propagated GO labels.

Policy (Meeting 3): GO terms with fewer than M training annotations are
discarded for TRAINING and EVALUATION (model selection) only. The TEST set
keeps all of its reference labels, so the final assessment also counts the
rare and unseen terms the model cannot predict.
"""
import numpy as np
import pandas as pd

from config import LABELS_PATH, ONTOLOGIES, SPLITS_DIR

FILTERED_SPLITS = ("train", "eval")


def load_labels(split, path=LABELS_PATH):
    """All propagated (protein_id, go_id, aspect) rows of one split, unfiltered."""
    labels = pd.read_csv(path, sep="\t", usecols=["protein_id", "go_id", "aspect", "split"])
    return labels[labels.split == split].drop(columns="split").reset_index(drop=True)


def split_protein_ids(split, splits_dir=SPLITS_DIR):
    """Protein IDs of a split, in the order of its TSV / FASTA files."""
    return pd.read_csv(splits_dir / f"{split}.tsv", sep="\t", usecols=["protein_id"]).protein_id.tolist()


def target_matrix(protein_ids, labels, vocabulary):
    """Multi-hot matrix (len(protein_ids), len(vocabulary)), float32.

    Labels outside `vocabulary` (rare terms, or terms unseen in training) are
    dropped; this is where the M-filter takes effect.
    """
    rows = {p: i for i, p in enumerate(protein_ids)}
    cols = {g: j for j, g in enumerate(vocabulary)}
    pairs = labels[labels.protein_id.isin(rows) & labels.go_id.isin(cols)]
    targets = np.zeros((len(protein_ids), len(vocabulary)), dtype=np.float32)
    targets[pairs.protein_id.map(rows).to_numpy(), pairs.go_id.map(cols).to_numpy()] = 1
    return targets


def load_targets(split, vocabularies, ontologies=ONTOLOGIES):
    """Protein IDs and {ontology: multi-hot targets} for the train or eval split.

    `vocabularies` should come from vocab.load_vocabularies(min_annotations=M).
    Proteins left without any label in an ontology keep an all-zero row; drop
    them in the training loop if the loss requires it.
    """
    if split not in FILTERED_SPLITS:
        raise ValueError(f"Filtered targets are only for {FILTERED_SPLITS}; "
                         "evaluate the test split on its full labels from load_labels('test').")
    ids = split_protein_ids(split)
    labels = load_labels(split)
    targets = {name: target_matrix(ids, labels[labels.aspect == letter], vocabularies[name])
               for name, letter in ontologies.items()}
    return ids, targets


# Quick test when this file is run directly
if __name__ == "__main__":
    from vocab import load_vocabularies
    vocabularies = load_vocabularies()
    for split in FILTERED_SPLITS:
        ids, targets = load_targets(split, vocabularies)
        for name, y in targets.items():
            print(f"{split} {name}: {y.shape}, proteins with >= 1 label: {int((y.sum(1) > 0).sum())}")
    print("test labels (unfiltered):", len(load_labels("test")))
