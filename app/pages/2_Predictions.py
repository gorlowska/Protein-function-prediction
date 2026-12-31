"""Prediction files: per-method overview and per-protein predictions against the true labels."""
import plotly.express as px
import streamlit as st

import common as c

st.set_page_config(page_title="Predictions · Protein function prediction", layout="wide")
st.title("Predictions")
st.caption("Every method writes one CSV `ProteinID,GOterm,Score` for the test proteins. "
           "Pick a method and a protein to compare its predictions with the true (propagated) labels.")

files = c.method_files()
if not files:
    st.warning("No prediction files in output/ yet.")
    st.stop()

f1, f2, f3 = st.columns([2, 1, 2])
method = f1.selectbox("Method", list(files), format_func=c.method_label)
ontology = f2.segmented_control("Ontology", c.ONTOLOGIES, default="BP") or "BP"

def fmax_tau(method, ontology):
    """The method's F-max threshold in the newest report that evaluated it (None if never evaluated)."""
    for report in c.report_dirs():
        summary, _ = c.evaluation(str(report))
        row = summary[(summary.method == method) & (summary.ontology == ontology)]
        if not row.empty:
            return float(row.Fmax_tau.iloc[0]), report.name
    return None, None


best_tau, best_report = fmax_tau(method, ontology)
# The key changes with method and ontology, so the slider restarts at that method's own F-max threshold.
tau = f3.slider("Score threshold τ", 0.0, 1.0, best_tau if best_tau is not None else 0.5, 0.01,
                key=f"tau_{method}_{ontology}",
                help="A term counts as predicted when its score ≥ τ. Every method has its own score scale, "
                     "so the slider starts at the method's F-max threshold (its best τ in the evaluation). "
                     "eggNOG-mapper gives every term score 1.")
if best_tau is not None:
    f3.caption(f"Starts at the F-max threshold τ = {best_tau:.2f} ({best_report}).")

pred = c.predictions(str(files[method]))
pred = pred[pred.ontology == ontology]
labels = c.labels()
truth = labels[(labels.split == "test") & (labels.ontology == ontology)]
test_ids = c.proteins().query("split == 'test'").protein_id

# ---------------------------------------------------------------- overview
cols = st.columns(4)
covered = pred.ProteinID.nunique()
c.tile(cols[0], "Proteins with a prediction", f"{covered:,} / {len(test_ids):,}")
c.tile(cols[1], "Distinct terms scored", f"{pred.GOterm.nunique():,}")
above = pred[pred.Score >= tau]
c.tile(cols[2], f"Terms per protein at τ = {tau:.2f}",
       f"{above.groupby('ProteinID').size().reindex(test_ids, fill_value=0).mean():.1f}",
       help="Mean over all test proteins (0 for proteins without predictions).")
c.tile(cols[3], f"True terms per protein ({ontology})", f"{truth.groupby('protein_id').size().mean():.1f}")

st.subheader(f"Score distribution: {c.method_label(method)}, {ontology}")
fig = px.histogram(pred, x="Score", nbins=50, color_discrete_sequence=[c.method_color(method)])
fig.update_traces(hovertemplate="score %{x}: %{y:,} predictions<extra></extra>",
                  marker_line=dict(width=1, color=c.INK[c.mode()]["surface"]))
fig.add_vline(x=tau, line=dict(width=1, dash="dot", color=c.INK[c.mode()]["secondary"]),
              annotation_text=f"τ = {tau:.2f}")
fig.update_layout(xaxis_title="Score", yaxis_title="Predictions (log)", yaxis_type="log")
c.show(c.style(fig, height=300, legend=False), pred.Score.describe().reset_index())

# ---------------------------------------------------------------- one protein
st.subheader("One protein")
proteins = c.proteins().set_index("protein_id")
protein_id = st.selectbox("Test protein (type to search)", sorted(test_ids),
                          format_func=lambda p: f"{p} · {proteins.species[p]}")
terms_info = c.go_terms()
# Terms CAFA-evaluator ignores: obsolete ones (old model vocabularies) and the three roots (-no_orphans).
ROOTS = {"GO:0008150", "GO:0003674", "GO:0005575"}
ignored = set(terms_info.index[terms_info.obsolete]) | ROOTS
mine = pred[pred.ProteinID == protein_id]
true_terms = set(truth.go_id[truth.protein_id == protein_id])
predicted = set(mine.GOterm[mine.Score >= tau]) - ignored
# UniProt annotations of this protein with any evidence (also those our evidence filter dropped), propagated.
uniprot_raw = proteins.go_ids_uniprot.get(protein_id)
uniprot_terms = c.ancestors([t.strip() for t in uniprot_raw.split(";")] if isinstance(uniprot_raw, str) else [],
                            c.go_parents())
tp, fp, fn = len(predicted & true_terms), len(predicted - true_terms), len(true_terms - predicted)
precision = tp / (tp + fp) if tp + fp else float("nan")
recall = tp / (tp + fn) if tp + fn else float("nan")
f1 = 2 * precision * recall / (precision + recall) if precision + recall else 0.0

cols = st.columns(5)
c.tile(cols[0], "True terms", f"{len(true_terms)}")
c.tile(cols[1], "Predicted at τ", f"{len(predicted)}")
c.tile(cols[2], "Correct (TP)", f"{tp}")
c.tile(cols[3], "Precision / recall", f"{precision:.2f} / {recall:.2f}" if true_terms and predicted else "–")
c.tile(cols[4], "F1", f"{f1:.2f}" if true_terms and predicted else "–",
       help="Per protein, before CAFA averaging; the Evaluation page has the official metrics.")
st.caption("Propagated labels: a term counts as true when the protein or any more specific term is annotated.")

names = terms_info.name
table = (mine.assign(predicted=mine.Score >= tau, true=mine.GOterm.isin(true_terms))
         .sort_values("Score", ascending=False))
missed = sorted(true_terms - set(mine.GOterm))
show_all = st.toggle("Show predictions below τ too", value=False)
if not show_all:
    table = table[table.predicted]


def outcome(row):
    if row.GOterm in ignored:
        return "➖ ignored (obsolete or root)"
    if row.predicted:
        if row.true:
            return "✅ TP"
        return "❌ FP, but in UniProt" if row.GOterm in uniprot_terms else "❌ FP"
    return "⚠️ FN" if row.true else "· TN"


table = table.assign(name=table.GOterm.map(names), outcome=table.apply(outcome, axis=1))
present = list(dict.fromkeys(sorted(table.outcome)))
shown = st.multiselect("Show outcomes", present, default=present,
                       help="The table is sorted by score; filter here to find the correct predictions (TP) quickly.")
table = table[table.outcome.isin(shown)]
st.dataframe(table[["GOterm", "name", "Score", "outcome"]], hide_index=True, width="stretch",
             column_config={"Score": st.column_config.ProgressColumn("Score", min_value=0.0, max_value=1.0,
                                                                     format="%.3f")})
with st.expander("How to read the outcome column"):
    st.markdown(
        "- **TP / FP / FN / TN** compare with our ground truth: UniProt annotations with experimental or "
        "curated evidence only, propagated to all parent terms.\n"
        "- **FP, but in UniProt**: UniProt does annotate the protein with this term (or a more specific one), "
        "but with evidence our Meeting 2 filter excluded (e.g. electronic). The prediction is probably right; "
        "the evaluation still counts it as a false positive (incomplete ground truth).\n"
        "- **ignored**: obsolete GO terms (older model vocabularies, e.g. DeepFRI) and the three ontology "
        "roots; CAFA-evaluator leaves them out, so they are excluded from the counts above too.")
if missed:
    with st.expander(f"{len(missed)} true terms the method never scored"):
        st.dataframe({"GOterm": missed, "name": [names.get(t, "") for t in missed]}, hide_index=True,
                     width="stretch")
