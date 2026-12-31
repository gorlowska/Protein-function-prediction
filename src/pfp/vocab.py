"""GO-term vocabularies per ontology, built from training proteins only.

The source is the propagated training vocabulary (is_a/part_of, roots removed),
which stores for every term the number of training proteins annotated with it
(`n_train_proteins`). Terms with fewer than `min_annotations` proteins are
discarded: the model would have too few examples to learn them.

Run directly to (re)write data/vocab/vocab_{BP,MF,CC}.tsv:
    python src/pfp/vocab.py                       # all training terms
    python src/pfp/vocab.py --min-annotations 50  # only terms with >= 50 proteins
"""
import argparse

import pandas as pd

from config import MIN_ANNOTATIONS, ONTOLOGIES, ROOT, VOCABULARY_PATH


def load_vocabularies(min_annotations=MIN_ANNOTATIONS, path=VOCABULARY_PATH,
                      ontologies=ONTOLOGIES):
    """Return {ontology: [GO IDs]} with terms annotated to >= min_annotations
    training proteins, in GO-ID order (this order defines the output columns)."""
    table = pd.read_csv(path, sep="\t")
    table = table[table.n_train_proteins >= min_annotations].sort_values("go_id")
    return {name: table.loc[table.aspect == letter, "go_id"].tolist()
            for name, letter in ontologies.items()}


def save_vocabularies(vocabularies, directory=ROOT / "data/vocab"):
    """Write one single-column file `vocab_<ontology>.tsv` per ontology."""
    directory.mkdir(parents=True, exist_ok=True)
    for name, terms in vocabularies.items():
        pd.DataFrame({"go_id": terms}).to_csv(directory / f"vocab_{name}.tsv",
                                              index=False, lineterminator="\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--min-annotations", type=int, default=1,
                        help="keep terms annotated to at least this many training proteins")
    args = parser.parse_args()
    vocabularies = load_vocabularies(args.min_annotations)
    save_vocabularies(vocabularies)
    for name, terms in vocabularies.items():
        print(name, len(terms))
