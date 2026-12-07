"""Tests of the Meeting 4 evaluation (src/pfp/evaluate.py, baselines.py). Run: pytest tests"""
import math
from pathlib import Path
import sys

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src/pfp"))

import config  # noqa: E402
from baselines import naive_scores, write_naive, write_oracle  # noqa: E402
from evaluate import (Go, ROOTS, convert_predictions, evaluate, information_accretion,  # noqa: E402
                      parse_predictions, write_ground_truth)
from vocab import load_vocabularies  # noqa: E402


@pytest.fixture(scope="module")
def go():
    return Go(config.OBO_GZ_PATH)


@pytest.fixture(scope="module")
def ia(go):
    return information_accretion(go)


def test_information_accretion(ia):
    assert all(value >= 0 for value in ia.values())
    assert all(ia[root] == 0 for root in ROOTS)
    assert sum(value > 0 for value in ia.values()) > 1000


def test_information_accretion_formula(go, ia):
    labels = pd.read_csv(config.LABELS_PATH, sep="\t")
    proteins = labels.groupby("go_id").protein_id.agg(set)
    # A term whose only parent is a root: P(t | root) = n(t) / n(annotated in the aspect).
    term = next(t for t in proteins.index if go.parents[t] and go.parents[t] <= ROOTS.keys())
    n_aspect = labels.protein_id[labels.aspect == go.aspect[term]].nunique()
    assert ia[term] == pytest.approx(-math.log2(len(proteins[term]) / n_aspect))


def test_ground_truth_is_unfiltered(tmp_path):
    labels = pd.read_csv(config.LABELS_PATH, sep="\t")
    direct = labels[(labels.split == "test") & (labels.direct == 1)]
    for ontology, letter in config.ONTOLOGIES.items():
        path = tmp_path / f"gt_{ontology}.tsv"
        n = write_ground_truth(path, "test", ontology)
        written = pd.read_csv(path, sep="\t", header=None, names=["protein_id", "go_id"])
        assert len(written) == (direct.aspect == letter).sum()
        assert n == written.protein_id.nunique()


def test_convert_predictions(tmp_path):
    csv = tmp_path / "p.csv"
    csv.write_text("ProteinID,GOterm,Score\nP1,GO:0005575,0.5000\n")
    tsv = convert_predictions(csv, tmp_path / "p.tsv")
    assert tsv.read_text() == "P1\tGO:0005575\t0.5000\n"
    csv.write_text("protein,term,score\n")
    with pytest.raises(ValueError):
        convert_predictions(csv, tmp_path / "bad.tsv")


def test_parse_predictions():
    assert parse_predictions(["a=x.csv", "b=y.csv"]) == {"a": "x.csv", "b": "y.csv"}


def test_naive_scores_are_frequencies():
    scores = naive_scores(load_vocabularies(50))
    for name, vector in scores.items():
        assert len(vector) == len(load_vocabularies(50)[name])
        assert ((vector > 0) & (vector <= 1)).all()


def test_oracle_is_perfect_and_naive_beats_random(tmp_path):
    """End-to-end CAFA-evaluator run on the MF test set."""
    fasta = config.SPLITS_DIR / "test.fasta"
    write_oracle(tmp_path / "oracle.csv", "test")
    write_naive(fasta, tmp_path / "naive.csv")
    summary = evaluate({"oracle": tmp_path / "oracle.csv", "naive": tmp_path / "naive.csv"},
                       ontologies=("MF",), work_dir=tmp_path / "work", report_dir=tmp_path / "report")
    oracle = summary.set_index("method").loc["oracle"]
    assert oracle.Fmax == pytest.approx(1) and oracle.Smin == pytest.approx(0)
    naive = summary.set_index("method").loc["naive"]
    assert 0 < naive.Fmax < 1 and naive.Smin > 0
    for name in ("summary.tsv", "metrics_per_threshold.tsv", "pr_curves.png", "MF/evaluation_all.tsv"):
        assert (tmp_path / "report" / name).exists()
