# Protein Function Prediction - Team 2

Meeting 2: prepare a reproducible protein-sequence / Gene Ontology dataset for
*Candida albicans*, *Candida parapsilosis*, and *Saccharomyces cerevisiae*.
No predictive model has been trained yet.

## Start here

The main report is **`notebooks/meeting_02_data_preparation.ipynb`**, written in English with
saved outputs, explanations, code, diagrams, and seven figures. Open it in Jupyter,
VS Code, or GitHub to read the existing results; no dataset execution is needed.

The repository also contains the raw download snapshot and prepared dataset,
so teammates do not need to retrieve changing database releases themselves.

### Dashboard: browse data, predictions and evaluation

An interactive app (Streamlit) in the browser, at http://127.0.0.1:8501. It needs only
Python 3.10+ (no WSL, no PyTorch) and reads the files already in the repository.

- **Windows:** double-click `run_app.bat`
- **Linux / macOS:** `bash run_app.sh`

The first start installs the app's packages into `.venv-app` (1-2 minutes); later starts
are immediate, and the browser opens by itself. Stop it by closing the window (Windows)
or with Ctrl+C. Pages: **Data** (filters, split, labels, the M threshold, protein
explorer), **Predictions** (one method and protein at a chosen threshold τ, compared with
the true labels), **Evaluation** (F-max, S-min, precision-recall and F1-τ curves; the
*Run evaluation* button re-runs CAFA-evaluator), **Training** (learning curves, once our
own model is trained). After `git pull`, reload the page to see new results.

### Quick start: view outputs and use the prepared data

Use Ubuntu / WSL2. Python **3.14.4** is the environment tested for this snapshot.
You need Python venv support. Full pipeline execution also requires `/usr/bin/time`
(Ubuntu package `time`).

```bash
cd Protein-function-prediction
bash scripts/bootstrap.sh --skip-mmseqs
bash start_notebook.sh
```

Bootstrap creates `.venv`, installs the exact package versions from
`requirements-lock.txt`, registers the notebook kernel in that environment,
and verifies the dataset. Select **Python (BioInformatics)** in Jupyter.
Internet access is required to install packages.

### Run the complete preparation pipeline

```bash
bash scripts/bootstrap.sh
bash start_notebook.sh
```

Then run all notebook cells from top to bottom. Full clustering requires Linux
x86_64 with SSE4.1. Setup downloads the original MMseqs2 build and checks its
recorded archive hash and version. If the upstream `latest` archive changes,
setup stops and asks for the recorded archive instead of silently changing tools.

The notebook verifies and reuses the included raw snapshot. Because MMseqs2 run
records include local paths, moving the project can cause clustering/search to
run again. The 128-restart split is recomputed; allow several minutes for Run All.
Do not run multiple preparation notebooks against the same files concurrently.

### Verify the snapshot or execute the integration check

```bash
python3 scripts/verify_dataset.py
# After full bootstrap, using the isolated environment:
.venv/bin/python scripts/check_notebook.py
```

The first command uses only the Python standard library and checks hashes,
split/group integrity, full FASTA sequences, labels, and saved notebook outputs.
The second executes the entire notebook and checks that the dataset remains
identical to the committed snapshot; it updates saved outputs and run reports.

## What is included?

| Path | Purpose |
|---|---|
| `notebooks/meeting_02_data_preparation.ipynb` | Canonical English meeting report (Meeting 2) |
| `notebooks/meeting_03_end_to_end_skeleton.ipynb` | End-to-end prediction skeleton (Meeting 3) |
| `src/data_loading.py` | Download, cache, and load GAF / UniProt records |
| `src/meeting2_preparation.py` | Evidence filtering, FASTA, grouping, splitting, validation |
| `scripts/` | Environment/tool setup and verification |
| `data/raw/` | Original GAF, reviewed TSV, GO evidence JSONL, and metadata |
| `data/processed/` | Frozen master tables, FASTA, labels, vocabulary, and splits |
| `data/interim/` | Small clustering/search results needed for the homology audit |
| `reports/` | Statistics, figures, provenance, and integrity results |
| `docs/source_manifest.json` | Original source versions, URLs, and checksums |
| `requirements.txt` | Direct dependencies with version ranges |
| `requirements-lock.txt` | Exact Python package versions from the tested environment |

`.venv`, external MMseqs2 binaries, large regenerated evidence audits, temporary
databases, and logs are deliberately ignored. Raw and prepared snapshot files
are tracked so the whole team has the same benchmark after cloning.

## Dataset snapshot

| Organism | Reviewed | Retained | Train | Validation | Test |
|---|---:|---:|---:|---:|---:|
| C. albicans | 1466 | 704 | 564 | 70 | 70 |
| C. parapsilosis | 23 | 9 | 7 | 1 | 1 |
| S. cerevisiae | 7919 | 5543 | 4434 | 554 | 555 |
| Total | 9408 | 6256 | 5005 | 625 | 626 |

There are 39,211 protein-GO pairs, 5,265 distinct direct GO terms, and 5,481 final
similarity groups. `eval` means validation. Dataset fingerprints are recorded
in `reports/dataset_manifest.json`. Cluster rows are sorted by protein ID for
deterministic exports; this normalization does not change any membership or
split assignment (see `reports/snapshot_normalization.json`).

Final labels must exist in UniProt and have allowed evidence in UniProt or a
matching GAF; exact GAF NOT conflicts are excluded. Sequence similarity grouping
uses MMseqs2 identity 0.5, coverage 0.8, cov-mode 0, plus duplicate and search-hit
merging. Whole groups stay in one split. Search is heuristic, not an exhaustive
proof of the absence of all similar cross-split pairs.

Limitations: strong species imbalance, only 9 retained C. parapsilosis proteins,
and GO terms in validation/test absent from training. Missing annotation is not
proof of absence of function. The final evaluation policy belongs to a later
project stage.

## GO hierarchy propagation

`labels.tsv` keeps the direct, evidence-filtered annotations. Annotation
consistency is imposed in `data/processed/labels_propagated.tsv`: every protein
is also annotated with all ancestors of its terms via `is_a` and `part_of`
(`regulates` is not propagated), so e.g. every "protein binding" protein is also
a "binding" protein. The three aspect roots (MF/BP/CC) are dropped as
uninformative. Splits are unchanged, because propagation is per protein.

```bash
python scripts/propagate_go.py            # download OBO, propagate, rebuild data/vocab
python scripts/propagate_go.py --min-train-proteins 10   # optional frequency cut-off
```

- Ontology: `go-basic.obo` with `data-version: releases/2026-07-26`, the same GO
  version the GAF files were built on (from the GO archive release 2026-08-05),
  stored in `data/raw/ontology/` with its metadata.
- Obsolete or secondary IDs in UniProt labels are remapped with `replaced_by` /
  `alt_id`; obsolete terms without a replacement are dropped (87 of 39,211 pairs, no
  protein loses all labels). See `reports/go_term_remapping.tsv`.
- 39,211 direct pairs become 271,644 propagated pairs (6.3 to 43.4 labels per protein).
  The train vocabulary (`train_label_vocabulary_propagated.tsv`, with
  `n_train_proteins` per term) has 7,265 terms: BP 4159, MF 2150, CC 956.
  Vocabulary sizes for other cut-offs are in `reports/propagation_summary.json`.
- `scripts/verify_dataset.py` checks that the propagated file is exactly the
  upward closure of `labels.tsv` and that every label's parents are present.

## Team workflow

Use this snapshot for the first models. Do not silently replace its raw files or
split assignments when adding organisms or new database releases. Create a new
dataset version and recheck similarity leakage. Keep predicted scores separate
from reference annotations.

The supplied repository LICENSE is retained. Public source data and third-party
tools retain their upstream provenance; see `docs/DATA_SOURCES.md`.

## Meeting 3: end-to-end skeleton

A working pipeline, not a meaningful model:
FASTA -> one-hot encoding + mask -> one dummy PyTorch model per ontology -> CSV.

```bash
python src/pfp/predict.py --fasta data/processed/splits/test.fasta --out output/predictions_test.csv
# options: --min-annotations M (default 50), --model dummy, --batch-size 32, --max-len 1024, --seed 42
pytest tests        # unit + end-to-end checks
```

GO terms annotated to fewer than M training proteins (M = 50 by default) are discarded
for training and evaluation: with M = 50 the vocabularies are BP 438, MF 95, CC 137
(M = 1 keeps all 4159 / 2150 / 956 training terms). Test labels are never filtered;
`labels.load_targets()` refuses the test split, use `labels.load_labels("test")`.

| File | Role |
|---|---|
| `src/pfp/config.py` | Defaults: data paths, M, D, batch size, model name, seed |
| `src/pfp/vocab.py` | `load_vocabularies(M)`: training GO terms with >= M proteins, per ontology; run directly to write `data/vocab/` |
| `src/pfp/labels.py` | Multi-hot train/eval targets restricted to the vocabulary; unfiltered test labels |
| `src/pfp/data.py` | Reads FASTA with `skbio.io.read()`, encodes `(B, 22, D)` + mask `(B, D)` (or token indices) |
| `src/pfp/models.py` | `DummyGOModel`: `forward(x, mask)` returns random scores `(B, P)`; `MODELS` registry / `build_model()` |
| `src/pfp/predict.py` | `run()` / CLI: FASTA -> models -> `ProteinID,GOterm,Score` |

To plug in a real model, add an `nn.Module` with the same `forward(x, mask) -> (B, P)`
interface to `models.MODELS` and select it with `--model`.

## Meeting 4: evaluation with CAFA-evaluator

[CAFA-evaluator](https://github.com/BioComputingUP/CAFA-evaluator) (`pip install cafaeval`)
computes precision-recall curves, F-max and S-min. Evaluation runs on the test split,
separately for BP, MF and CC.

```bash
python src/pfp/predict.py   --fasta data/processed/splits/test.fasta --out output/predictions_test.csv
python src/pfp/baselines.py naive  --fasta data/processed/splits/test.fasta --out output/naive_test.csv
python src/pfp/baselines.py oracle --split test --out output/oracle_test.csv
python src/pfp/evaluate.py --pred dummy=output/predictions_test.csv \
                           --pred naive=output/naive_test.csv --pred oracle=output/oracle_test.csv
```

Inputs, regenerated in `output/evaluation/`:
- **Ontology:** `go-basic.obo`, the same GO release as the labels (`data/raw/ontology/`).
- **Ground truth:** direct test annotations from Meeting 2 (ID-normalised), **not** filtered by M;
  cafaeval propagates them up `is_a` / `part_of`. Roots are excluded (`-no_orphans`).
- **Predictions:** Meeting 3 CSV files converted to cafaeval's TSV format.
- **Information accretion** `IA(t) = -log2 P(t | parents of t)`, estimated from the propagated
  annotations of all proteins (`config.IA_SPLITS`); it weights S-min and weighted F-max.

Results in `reports/meeting_04/`: `summary.tsv` (F-max, weighted F-max, S-min and their
thresholds per method and ontology), `metrics_per_threshold.tsv`, `pr_curves.png`, and
cafaeval's own tables per ontology (`BP/`, `MF/`, `CC/evaluation_*.tsv`).

Reference predictions check the evaluation itself (`src/pfp/baselines.py`):
`naive` scores each term by its frequency in training (the CAFA Naive baseline), and
`oracle` returns the true labels (must give F-max = 1, S-min = 0).

| Method | BP F-max | MF F-max | CC F-max | BP S-min | MF S-min | CC S-min |
|---|---|---|---|---|---|---|
| dummy (random) | 0.208 | 0.153 | 0.433 | 30.54 | 12.80 | 13.00 |
| naive | 0.312 | 0.240 | 0.625 | 23.34 | 11.57 | 10.84 |
| oracle | 1.000 | 1.000 | 1.000 | 0.00 | 0.00 | 0.00 |
