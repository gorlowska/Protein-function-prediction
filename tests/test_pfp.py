"""Tests of the Meeting 3 pipeline (src/pfp). Run from the project root: pytest tests"""
from pathlib import Path
import sys

import pandas as pd
import pytest
import torch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src/pfp"))

from data import N, PAD_INDEX, X_INDEX, encode, read_fasta  # noqa: E402
from labels import load_labels, load_targets, target_matrix  # noqa: E402
from models import build_model  # noqa: E402
from predict import run  # noqa: E402
from vocab import load_vocabularies  # noqa: E402
import config  # noqa: E402


def test_encode_shapes_padding_truncation_and_unknown():
    x, mask = encode(["ACDXU", "M" * 2000], max_len=1024)
    assert x.shape == (2, N, 1024) and mask.shape == (2, 1024)
    assert torch.all(x.sum(dim=1) == 1)                       # one token per position
    assert mask.sum(dim=1).tolist() == [5, 1024]              # padded / truncated
    assert x[0, X_INDEX, 3] == 1 and x[0, X_INDEX, 4] == 1    # X and U -> X
    assert torch.all(x[0, PAD_INDEX, 5:] == 1)                # padding after the sequence
    assert torch.equal(mask, x[:, PAD_INDEX, :] == 0)


def test_vocabulary_min_annotations():
    table = pd.read_csv(config.VOCABULARY_PATH, sep="\t")
    for m in (1, 50):
        vocabularies = load_vocabularies(min_annotations=m)
        assert sum(map(len, vocabularies.values())) == (table.n_train_proteins >= m).sum()
        kept = table.set_index("go_id").n_train_proteins
        assert all(kept[t] >= m for terms in vocabularies.values() for t in terms)
    sizes = {k: len(v) for k, v in load_vocabularies(50).items()}
    assert sizes == {"BP": 438, "MF": 95, "CC": 137}          # reports/propagation_summary.json


def test_test_split_is_never_filtered():
    with pytest.raises(ValueError):
        load_targets("test", load_vocabularies())
    assert len(load_labels("test")) == 26264                  # all propagated test pairs


def test_targets_keep_only_vocabulary_terms():
    labels = pd.DataFrame({"protein_id": ["a", "a", "b"], "go_id": ["GO:1", "GO:9", "GO:2"]})
    y = target_matrix(["a", "b", "c"], labels, ["GO:1", "GO:2"])
    assert y.tolist() == [[1, 0], [0, 1], [0, 0]]


def test_train_targets_shapes():
    vocabularies = load_vocabularies()
    ids, targets = load_targets("train", vocabularies)
    assert len(ids) == 5005
    for name, y in targets.items():
        assert y.shape == (5005, len(vocabularies[name]))


def test_model_interface():
    model = build_model("dummy", n_terms=7)
    scores = model(torch.zeros(4, N, 16), torch.ones(4, 16, dtype=torch.bool))
    assert scores.shape == (4, 7) and scores.min() >= 0 and scores.max() <= 1
    with pytest.raises(ValueError):
        build_model("no-such-model", n_terms=7)


def test_end_to_end_csv(tmp_path):
    fasta = tmp_path / "in.fasta"
    fasta.write_text(">P1\nMKV\n>P2\n" + "A" * 1500 + "\n>P3\nMXBZ\n")
    out = tmp_path / "out" / "pred.csv"
    summary = run(fasta, out, min_annotations=50, batch_size=2)
    predictions = pd.read_csv(out)
    per_protein = sum(summary["vocabulary_sizes"].values())
    assert list(predictions.columns) == ["ProteinID", "GOterm", "Score"]
    assert len(predictions) == summary["rows"] == 3 * per_protein
    assert predictions.groupby("ProteinID").size().eq(per_protein).all()
    assert predictions.Score.between(0, 1).all()
    assert [p for p, _ in read_fasta(fasta)] == ["P1", "P2", "P3"]
