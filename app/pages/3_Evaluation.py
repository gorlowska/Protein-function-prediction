"""CAFA-evaluator results: F-max, S-min, precision-recall and F1-threshold curves; run new evaluations."""
import subprocess
import sys

import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots
import streamlit as st

import common as c

st.set_page_config(page_title="Evaluation · Protein function prediction", layout="wide")
st.title("Evaluation")
st.caption("CAFA-evaluator on the test split, separately per ontology. Ground truth: direct "
           "annotations, propagated by the evaluator; weighted metrics use information accretion.")

# ---------------------------------------------------------------- run an evaluation
files = c.method_files()
with st.expander("Run a new evaluation", expanded=not c.report_dirs()):
    chosen = st.multiselect("Methods", list(files), default=list(files), format_func=c.method_label)
    name = st.text_input("Report name (folder in reports/)", "meeting_05")
    if st.button("Run evaluation", type="primary", disabled=not chosen):
        cmd = [sys.executable, str(c.ROOT / "src/pfp/evaluate.py"), "--out", str(c.REPORTS / name)]
        for key in chosen:
            cmd += ["--pred", f"{key}={files[key]}"]
        with st.status(f"CAFA-evaluator on {len(chosen)} methods…", expanded=True) as status:
            log = st.empty()
            lines = []
            proc = subprocess.Popen(cmd, cwd=c.ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            for line in proc.stdout:
                lines.append(line.rstrip())
                log.code("\n".join(lines[-25:]), language=None)
            if proc.wait() == 0:
                status.update(label=f"Saved to reports/{name}", state="complete")
                c.evaluation.clear()
            else:
                status.update(label="Evaluation failed (see the log)", state="error")

reports = c.report_dirs()
if not reports:
    st.info("No evaluation report yet: run one above.")
    st.stop()

# ---------------------------------------------------------------- filters (one row)
f1, f2, f3, f4 = st.columns([1.2, 2.5, 1.5, 1.2])
report = f1.selectbox("Report", reports, format_func=lambda p: p.name)
summary, metrics = c.evaluation(str(report))
available = list(dict.fromkeys(summary.method))
methods = f2.multiselect("Methods", available, format_func=c.method_label,
                         default=[m for m in available if m not in c.REFERENCE_METHODS])
ontologies = f3.multiselect("Ontologies", c.ONTOLOGIES, default=c.ONTOLOGIES)
weighted = f4.toggle("IA-weighted", value=False,
                     help="Precision and recall weighted by information accretion: specific terms count more.")
if not methods or not ontologies:
    st.info("Pick at least one method and one ontology.")
    st.stop()
pr, rc, f = ("pr_w", "rc_w", "f_w") if weighted else ("pr", "rc", "f")
metrics = metrics[metrics.method.isin(methods) & metrics.ontology.isin(ontologies)]
summary = summary[summary.method.isin(methods) & summary.ontology.isin(ontologies)]
ink = c.INK[c.mode()]


def line_style(method):
    dash = "dash" if method in c.REFERENCE_METHODS else "solid"
    return dict(width=2, color=c.method_color(method), dash=dash)


def best_rows():
    """Per method and ontology: the threshold with the highest F (current weighting)."""
    idx = metrics.groupby(["method", "ontology"], sort=False)[f].idxmax()
    return metrics.loc[idx]


best = best_rows()

# ---------------------------------------------------------------- summary
st.subheader("F-max and S-min")
table = summary.assign(method=summary.method.map(c.method_label))
st.dataframe(table, hide_index=True, width="stretch",
             column_config={col: st.column_config.NumberColumn(format="%.3f")
                            for col in table.select_dtypes("number").columns})
left, right = st.columns(2)
for column, value, title, better in [(left, f, "F-max" + (" (weighted)" if weighted else ""), "higher is better"),
                                     (right, "s_w", "S-min", "lower is better")]:
    fig = go.Figure()
    rows = best if value == f else metrics.loc[metrics.groupby(["method", "ontology"], sort=False).s_w.idxmin()]
    for method in methods:
        r = rows[rows.method == method].set_index("ontology").reindex(ontologies)
        fig.add_bar(x=ontologies, y=r[value], name=c.method_label(method),
                    marker=dict(color=c.method_color(method), line=dict(width=2, color=ink["surface"])),
                    customdata=r.tau, hovertemplate=f"{c.method_label(method)}<br>%{{x}}: %{{y:.3f}} "
                                                    "at τ = %{customdata:.2f}<extra></extra>")
    fig.update_layout(barmode="group", yaxis_title=f"{title} ({better})", xaxis_title=None)
    with column:
        c.show(c.style(fig, height=340, title=title), key=f"bars_{value}")


# ---------------------------------------------------------------- curves
def curves(x, y, xtitle, ytitle, title, mark_x, mark_y, key, xrange=(0, 1)):
    fig = make_subplots(rows=1, cols=len(ontologies), subplot_titles=[c.ONTOLOGY_NAMES[o] for o in ontologies],
                        shared_yaxes=True, horizontal_spacing=0.04)
    for col, ontology in enumerate(ontologies, start=1):
        for method in methods:
            g = metrics[(metrics.method == method) & (metrics.ontology == ontology)].sort_values("tau")
            if g.empty:
                continue
            label = c.method_label(method)
            single = g[[x, y]].round(4).drop_duplicates().shape[0] <= 2   # threshold-free method: one point
            fig.add_scatter(x=g[x], y=g[y], name=label, legendgroup=method, showlegend=col == 1,
                            mode="lines+markers" if single else "lines", line=line_style(method),
                            marker=dict(size=8), customdata=g[["tau", f]],
                            hovertemplate=f"{label}<br>τ = %{{customdata[0]:.2f}}<br>{xtitle} %{{x:.3f}}"
                                          f"<br>{ytitle} %{{y:.3f}}<br>F %{{customdata[1]:.3f}}<extra></extra>",
                            row=1, col=col)
            b = best[(best.method == method) & (best.ontology == ontology)]
            fig.add_scatter(x=b[mark_x], y=b[mark_y], legendgroup=method, showlegend=False, mode="markers",
                            marker=dict(size=10, color=c.method_color(method), line=dict(width=2, color=ink["surface"])),
                            hovertemplate=f"{label}: F-max %{{customdata:.3f}}<extra></extra>",
                            customdata=b[f], row=1, col=col)
        fig.update_xaxes(title_text=xtitle, range=xrange, row=1, col=col)
    fig.update_yaxes(title_text=ytitle, range=(0, 1.02), row=1, col=1)
    fig.update_annotations(font=dict(size=13, color=ink["secondary"]))
    columns = list(dict.fromkeys(["method", "ontology", "tau", x, y, f]))   # x / y may be tau or f
    c.show(c.style(fig, height=400, title=title), key=key,
           table=metrics[columns].rename(columns={x: xtitle, y: ytitle}))


st.subheader("Precision-recall curves")
st.caption("Each point is one score threshold τ; large dots mark F-max. eggNOG-mapper is threshold-free "
           "(every score is 1), so it is a single point.")
curves(rc, pr, "Recall", "Precision", None, rc, pr, "pr")

st.subheader("F1 vs. score threshold")
curves("tau", f, "Threshold τ", "F1", None, "tau", f, "f1")

with st.expander("Coverage vs. threshold"):
    st.caption("Share of test proteins with at least one prediction at τ (precision is averaged over these only).")
    curves("tau", "cov_w" if weighted else "cov", "Threshold τ", "Coverage", None, "tau",
           "cov_w" if weighted else "cov", "cov")
