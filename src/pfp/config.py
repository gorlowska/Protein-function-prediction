"""Shared settings for the prediction pipeline.

Every value here is a default: functions take it as a parameter and
predict.py exposes it on the command line, so nothing is fixed in code.
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]          # project root

# Ontology name -> GO aspect letter used in the label files.
ONTOLOGIES = {"BP": "P", "MF": "F", "CC": "C"}

# Data produced in Meeting 2 (+ GO propagation).
VOCABULARY_PATH = ROOT / "data/processed/train_label_vocabulary_propagated.tsv"
LABELS_PATH = ROOT / "data/processed/labels_propagated.tsv"
SPLITS_DIR = ROOT / "data/processed/splits"

# GO terms annotated to fewer than M training proteins are discarded for
# training and evaluation (the test set is never filtered).
MIN_ANNOTATIONS = 50

MAX_LEN = 1024        # D: longer sequences are truncated, shorter ones padded
BATCH_SIZE = 32       # B
MODEL = "dummy"       # key in models.MODELS
SEED = 42

# Evaluation (Meeting 4, CAFA-evaluator).
OBO_GZ_PATH = ROOT / "data/raw/ontology/go-basic.obo.gz"   # same GO release as the labels
EVAL_WORK_DIR = ROOT / "output/evaluation"     # regenerated inputs: OBO, ground truth, IA, TSV predictions
EVAL_REPORT_DIR = ROOT / "reports/meeting_04"  # saved results: metrics, PR curves
EVAL_SPLIT = "test"
TH_STEP = 0.01        # score threshold step for the precision-recall curves
# Splits whose annotations define the information accretion (IA) weights used by
# weighted F-max and S-min. IA describes the annotation database, not a model.
IA_SPLITS = ("train", "eval", "test")
