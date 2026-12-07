"""Training runs of our own models: learning curves read from reports/training/<run>/history.csv."""
import plotly.graph_objects as go
import pandas as pd
import streamlit as st

import common as c

st.set_page_config(page_title="Training · Protein function prediction", layout="wide")
st.title("Training")

runs = sorted(c.TRAINING_DIR.glob("*/history.csv")) if c.TRAINING_DIR.exists() else []
if not runs:
    st.info("No trained model yet: the current predictor (Meeting 3) gives random scores. "
            "When training is added, each run should write `reports/training/<run>/history.csv` "
            "with one row per epoch: `epoch`, `train_loss`, `val_loss` and any validation metric "
            "(e.g. `val_fmax_BP`). The runs then appear here automatically.")
    st.stop()

names = [p.parent.name for p in runs]
chosen = st.multiselect("Runs", names, default=names[-1:])
history = {n: pd.read_csv(c.TRAINING_DIR / n / "history.csv") for n in chosen}
if not history:
    st.stop()
colors = c.slot_colors(names)          # colour follows the run, not its position in the selection
columns = sorted({col for h in history.values() for col in h.columns if col != "epoch"})
loss_columns = [col for col in columns if "loss" in col]
metric_columns = [col for col in columns if col not in loss_columns]

for title, cols in [("Loss", loss_columns), ("Validation metrics", metric_columns)]:
    if not cols:
        continue
    st.subheader(title)
    metric = st.selectbox(f"{title} column", cols, key=title)
    fig = go.Figure()
    for name, h in history.items():
        if metric in h:
            fig.add_scatter(x=h.epoch, y=h[metric], name=name, mode="lines",
                            line=dict(width=2, color=colors[name]),
                            hovertemplate=f"{name}<br>epoch %{{x}}: %{{y:.4f}}<extra></extra>")
    fig.update_layout(xaxis_title="Epoch", yaxis_title=metric)
    c.show(c.style(fig, legend=len(history) > 1),
           pd.concat([h.assign(run=n) for n, h in history.items()]))
