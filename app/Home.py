"""Protein function prediction: project dashboard.

    .venv/bin/python -m streamlit run app/Home.py
"""
import streamlit as st

import common as c

st.set_page_config(page_title="Protein function prediction", layout="wide")
st.title("Protein function prediction")
st.caption("GO-term prediction for yeast proteins (Candida albicans, C. parapsilosis, "
           "S. cerevisiae): data, predictors, CAFA evaluation. Every page reads the files "
           "the pipeline writes; re-run a step and reload to see new results.")

proteins = c.proteins()
kept = proteins[proteins.split.isin(c.SPLITS)]
vocab = c.vocabulary()
files = c.method_files()
reports = c.report_dirs()

cols = st.columns(4)
c.tile(cols[0], "Proteins in the dataset", f"{len(kept):,}",
       help=f"Out of {len(proteins):,} reviewed proteins; the rest failed the evidence filters.")
c.tile(cols[1], "Train / eval / test", " / ".join(f"{(kept.split == s).sum():,}" for s in c.SPLITS))
c.tile(cols[2], f"GO terms with ≥ {c.config.MIN_ANNOTATIONS} training proteins",
       f"{(vocab.n_train_proteins >= c.config.MIN_ANNOTATIONS).sum():,}",
       help="The output vocabulary of our predictors (the M threshold).")
c.tile(cols[3], "Prediction files", f"{len(files)}")

st.subheader("Where the project stands")


def step(done, title, detail):
    icon = "✅" if done else "⏳"
    st.markdown(f"{icon} **{title}**: {detail}")


step((c.PROCESSED / "master_split.tsv").exists(), "Meeting 2, data",
     "reviewed proteins, evidence-filtered and propagated GO labels, homology-aware "
     "train / eval / test split. See **Data**.")
step("dummy" in files, "Meeting 3, end-to-end skeleton",
     "FASTA → one model per ontology → `ProteinID,GOterm,Score` CSV (random scores for now).")
step(any(p.name == "meeting_04" for p in reports), "Meeting 4, evaluation",
     "CAFA-evaluator per ontology: precision-recall curves, F-max, S-min. See **Evaluation**.")
baselines = ["naive", "eggnog", "deepfri", "deepgose"]
present = [c.method_label(k) for k in baselines if k in files]
missing = [c.method_label(k) for k in baselines if k not in files]
step(not missing, "Meeting 5, baselines",
     f"ready: {', '.join(present) or 'none'}" + (f"; still running: {', '.join(missing)}" if missing else ""))
trained = any(c.TRAINING_DIR.glob("*/history.csv")) if c.TRAINING_DIR.exists() else False
step(trained, "Next, our own model", "training curves will appear under **Training**.")

if reports:
    summary, _ = c.evaluation(str(reports[0]))
    summary = summary[~summary.method.isin(c.REFERENCE_METHODS)]
    st.subheader(f"Best F-max so far ({reports[0].name})")
    cols = st.columns(len(c.ONTOLOGIES))
    for col, ontology in zip(cols, c.ONTOLOGIES):
        rows = summary[summary.ontology == ontology]
        if rows.empty:
            continue
        best = rows.loc[rows.Fmax.idxmax()]
        col.metric(c.ONTOLOGY_NAMES[ontology], f"{best.Fmax:.3f}", help=f"τ = {best.Fmax_tau:.2f}")
        col.caption(c.method_label(best.method))
