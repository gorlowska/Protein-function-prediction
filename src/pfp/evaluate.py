"""Evaluation with CAFA-evaluator (cafaeval): precision-recall curves, F-max, S-min.

Inputs prepared here (in config.EVAL_WORK_DIR, regenerated on every run):
  - go-basic.obo         the GO release used for the labels (decompressed)
  - ground_truth_<ONT>   test proteins and their direct GO terms (NOT filtered by M);
                         cafaeval propagates them up is_a / part_of itself
  - IA.tsv               information accretion of every GO term, for weighted metrics
  - predictions/<name>.tsv   the Meeting 3 CSV files converted to cafaeval's format

The evaluation runs separately for BP, MF and CC. Results go to
config.EVAL_REPORT_DIR: cafaeval's own tables per ontology, a summary table and
precision-recall plots.

Usage (from any directory):
    python src/pfp/evaluate.py --pred dummy=output/predictions_test.csv \
                               --pred naive=output/naive_test.csv
"""
import argparse
from collections import defaultdict
import gzip
import logging
import math
from pathlib import Path
import shutil
import sys

import matplotlib
import pandas as pd

import config

sys.path.insert(0, str(config.ROOT))
from src.go_propagation import Go, ROOTS  # noqa: E402  (GO graph used for the labels)

NAMESPACES = {"BP": "biological_process", "MF": "molecular_function", "CC": "cellular_component"}


# ---------------------------------------------------------------- inputs

def prepare_obo(work_dir=config.EVAL_WORK_DIR, obo_gz=config.OBO_GZ_PATH):
    """Decompress go-basic.obo (cafaeval reads plain text); reuse it if present."""
    path = Path(work_dir) / "go-basic.obo"
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        with gzip.open(obo_gz, "rb") as src, path.open("wb") as dst:
            shutil.copyfileobj(src, dst)
    return path


def write_ground_truth(path, split=config.EVAL_SPLIT, ontology=None, labels_path=config.LABELS_PATH):
    """Direct (evidence-filtered, ID-normalised) annotations of `split`: `protein<TAB>GO term`.

    No M-filter: rare terms and terms unseen in training stay in the benchmark.
    Returns the number of proteins written.
    """
    labels = pd.read_csv(labels_path, sep="\t")
    labels = labels[(labels.split == split) & (labels.direct == 1)]
    if ontology is not None:
        labels = labels[labels.aspect == config.ONTOLOGIES[ontology]]
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    labels[["protein_id", "go_id"]].to_csv(path, sep="\t", header=False, index=False, lineterminator="\n")
    return labels.protein_id.nunique()


def information_accretion(go, splits=config.IA_SPLITS, labels_path=config.LABELS_PATH):
    """IA(t) = -log2 P(t | all parents of t), estimated from propagated annotations.

    P is the fraction of proteins annotated with every parent of t that are also
    annotated with t. Roots and terms without annotations get IA = 0 (cafaeval
    then leaves them out of the weighted metrics).
    """
    labels = pd.read_csv(labels_path, sep="\t", usecols=["protein_id", "go_id", "aspect", "split"])
    labels = labels[labels.split.isin(splits)]
    proteins = defaultdict(set)
    for protein_id, term in zip(labels.protein_id, labels.go_id):
        proteins[term].add(protein_id)
    for root, aspect in ROOTS.items():            # roots were removed from the label files
        proteins[root] = set(labels.protein_id[labels.aspect == aspect])

    ia = {}
    for term in go.aspect:
        if term in go.obsolete:
            continue
        annotated, parents = proteins.get(term), go.parents.get(term, set())
        if not annotated or not parents:
            ia[term] = 0.0
            continue
        with_parents = set.intersection(*(proteins.get(p, set()) for p in parents))
        assert annotated <= with_parents, f"labels of {term} are not propagated"
        ia[term] = -math.log2(len(annotated) / len(with_parents)) + 0.0   # + 0.0 turns -0.0 into 0.0
    return ia


def write_information_accretion(path, ia):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="\n") as f:
        f.writelines(f"{term}\t{value:.6f}\n" for term, value in sorted(ia.items()))
    return path


def convert_predictions(csv_path, tsv_path):
    """Meeting 3 CSV (`ProteinID,GOterm,Score` with header) -> cafaeval TSV (no header)."""
    tsv_path = Path(tsv_path)
    tsv_path.parent.mkdir(parents=True, exist_ok=True)
    with open(csv_path) as src, tsv_path.open("w", newline="\n") as dst:
        header = src.readline().strip()
        if header != "ProteinID,GOterm,Score":
            raise ValueError(f"{csv_path}: unexpected header {header!r}")
        for line in src:
            dst.write(line.replace(",", "\t"))
    return tsv_path


# ---------------------------------------------------------------- evaluation

def run_cafaeval(obo, pred_dir, gt_file, ia_file, out_dir, th_step=config.TH_STEP, threads=4):
    """One cafaeval run; writes its tables to out_dir and returns all metrics per threshold.

    -no_orphans: roots are excluded (every annotated protein has them), as in our labels.
    """
    from cafaeval.evaluation import cafa_eval, write_results
    df, dfs_best = cafa_eval(str(obo), str(pred_dir), str(gt_file), ia=str(ia_file), no_orphans=True,
                             norm="cafa", prop="max", th_step=th_step, n_cpu=threads)
    if df is None:
        raise RuntimeError(f"No prediction overlapped the ground truth {gt_file}")
    write_results(df, dfs_best, out_dir=str(out_dir), th_step=th_step)
    return df.reset_index()


def summarize(metrics):
    """Per method and ontology: F-max, weighted F-max and S-min with their thresholds.

    F-max = max over tau of the harmonic mean of precision and recall.
    S-min = min over tau of sqrt(RU^2 + MI^2), with remaining uncertainty and
    misinformation weighted by information accretion (CAFA definition: column s_w).
    """
    rows = []
    for (method, ontology), group in metrics.groupby(["method", "ontology"], sort=False):
        f, fw, s = group.loc[group.f.idxmax()], group.loc[group.f_w.idxmax()], group.loc[group.s_w.idxmin()]
        rows.append({"method": method, "ontology": ontology,
                     "Fmax": f.f, "Fmax_tau": f.tau, "precision": f.pr, "recall": f.rc, "coverage": f["cov"],
                     "weighted_Fmax": fw.f_w, "weighted_Fmax_tau": fw.tau,
                     "Smin": s.s_w, "Smin_tau": s.tau})
    return pd.DataFrame(rows)


def plot_pr_curves(metrics, summary, path):
    """Precision-recall curves per ontology (one line per method), F-max marked."""
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ontologies = list(dict.fromkeys(metrics.ontology))
    fig, axes = plt.subplots(1, len(ontologies), figsize=(4.5 * len(ontologies), 4.2), squeeze=False)
    for ax, ontology in zip(axes[0], ontologies):
        for method, group in metrics[metrics.ontology == ontology].groupby("method", sort=False):
            best = summary[(summary.method == method) & (summary.ontology == ontology)].iloc[0]
            line, = ax.plot(group.rc, group.pr, label=f"{method} (Fmax {best.Fmax:.3f})")
            ax.scatter([best.recall], [best.precision], color=line.get_color(), zorder=3)
        ax.set(title=ontology, xlabel="Recall", ylabel="Precision", xlim=(0, 1), ylim=(0, 1.02))
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8, loc="upper right")
    fig.suptitle("Precision-recall curves (dots: F-max)")
    fig.tight_layout()
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_f1_threshold(metrics, summary, path):
    """F1 as a function of the score threshold tau per ontology, F-max marked.

    Threshold-free methods (all scores 1, e.g. eggNOG-mapper) give a flat line.
    """
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ontologies = list(dict.fromkeys(metrics.ontology))
    fig, axes = plt.subplots(1, len(ontologies), figsize=(4.5 * len(ontologies), 4.2), squeeze=False)
    for ax, ontology in zip(axes[0], ontologies):
        for method, group in metrics[metrics.ontology == ontology].groupby("method", sort=False):
            best = summary[(summary.method == method) & (summary.ontology == ontology)].iloc[0]
            line, = ax.plot(group.tau, group.f, label=f"{method} (Fmax {best.Fmax:.3f})")
            ax.scatter([best.Fmax_tau], [best.Fmax], color=line.get_color(), zorder=3)
        ax.set(title=ontology, xlabel="Score threshold τ", ylabel="F1", xlim=(0, 1), ylim=(0, 1.02))
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8, loc="upper right")
    fig.suptitle("F1 vs. score threshold (dots: F-max)")
    fig.tight_layout()
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def evaluate(predictions, split=config.EVAL_SPLIT, ontologies=tuple(config.ONTOLOGIES),
             work_dir=config.EVAL_WORK_DIR, report_dir=config.EVAL_REPORT_DIR,
             th_step=config.TH_STEP, ia_splits=config.IA_SPLITS, threads=4):
    """Evaluate prediction CSVs {method name: path} on `split`, separately per ontology.

    Returns the summary table; all files are written to report_dir.
    """
    work_dir, report_dir = Path(work_dir), Path(report_dir)
    obo = prepare_obo(work_dir)
    ia_file = write_information_accretion(work_dir / "IA.tsv", information_accretion(Go(config.OBO_GZ_PATH), ia_splits))

    pred_dir = work_dir / "predictions"
    shutil.rmtree(pred_dir, ignore_errors=True)
    for name, csv_path in predictions.items():
        convert_predictions(csv_path, pred_dir / f"{name}.tsv")

    tables = []
    for ontology in ontologies:
        gt_file = work_dir / f"ground_truth_{ontology}.tsv"
        n_proteins = write_ground_truth(gt_file, split, ontology)
        logging.info("%s: %d %s proteins in the ground truth", ontology, n_proteins, split)
        metrics = run_cafaeval(obo, pred_dir, gt_file, ia_file, report_dir / ontology, th_step, threads)
        metrics = metrics[metrics.ns == NAMESPACES[ontology]].copy()
        metrics.insert(0, "ontology", ontology)
        metrics.insert(0, "method", metrics.pop("filename").str.removesuffix(".tsv"))
        tables.append(metrics)

    metrics = pd.concat(tables, ignore_index=True)
    summary = summarize(metrics)
    report_dir.mkdir(parents=True, exist_ok=True)
    metrics.to_csv(report_dir / "metrics_per_threshold.tsv", sep="\t", index=False, float_format="%.4f")
    summary.to_csv(report_dir / "summary.tsv", sep="\t", index=False, float_format="%.4f")
    plot_pr_curves(metrics, summary, report_dir / "pr_curves.png")
    plot_f1_threshold(metrics, summary, report_dir / "f1_threshold.png")
    return summary


def parse_predictions(values):
    """['name=path', ...] -> {name: path}."""
    predictions = {}
    for value in values:
        name, sep, path = value.partition("=")
        if not sep or not name or not path:
            raise argparse.ArgumentTypeError(f"--pred expects name=path, got {value!r}")
        predictions[name] = path
    return predictions


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Evaluate GO predictions with CAFA-evaluator.")
    parser.add_argument("--pred", action="append", required=True, metavar="NAME=CSV",
                        help="prediction CSV from predict.py / baselines.py; repeat for several methods")
    parser.add_argument("--split", default=config.EVAL_SPLIT, help="ground-truth split (default %(default)s)")
    parser.add_argument("--out", default=str(config.EVAL_REPORT_DIR), help="report directory")
    parser.add_argument("--th-step", type=float, default=config.TH_STEP)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    logging.basicConfig(level=logging.WARNING, format="%(levelname)s %(message)s")
    result = evaluate(parse_predictions(args.pred), split=args.split, report_dir=args.out,
                      th_step=args.th_step, threads=args.threads)
    pd.set_option("display.width", 160)
    print(result.round(3).to_string(index=False))
    print(f"\nSaved to {args.out}: summary.tsv, metrics_per_threshold.tsv, pr_curves.png, "
          "f1_threshold.png, <ONT>/evaluation_*.tsv")
