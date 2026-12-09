"""Meeting 2 dataset: filtering, split, sequences, labels, vocabulary threshold, protein explorer."""
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st

import common as c

st.set_page_config(page_title="Data · Protein function prediction", layout="wide")
st.title("Data")

proteins = c.proteins()
labels = c.labels()
all_species = sorted(proteins.species.unique())
species_color = c.slot_colors(all_species)
split_color = c.slot_colors(c.SPLITS)
ontology_color = c.slot_colors(c.ONTOLOGIES)

# ---------------------------------------------------------------- filters (one row)
f1, f2 = st.columns(2)
species = f1.multiselect("Species", all_species, default=all_species)
splits = f2.multiselect("Split", c.SPLITS, default=c.SPLITS)
selected = proteins[proteins.species.isin(species) & proteins.split.isin(splits)]
selected_labels = labels[labels.protein_id.isin(selected.protein_id)]

cols = st.columns(4)
c.tile(cols[0], "Proteins", f"{len(selected):,}")
c.tile(cols[1], "Similarity groups", f"{selected.cluster_id.nunique():,}",
       help="Homology clusters; a whole group always lands in one split.")
c.tile(cols[2], "Distinct GO terms (propagated)", f"{selected_labels.go_id.nunique():,}")
c.tile(cols[3], "Median length", f"{selected.length.median():.0f} aa" if len(selected) else "–")

# ---------------------------------------------------------------- filtering
st.subheader("From reviewed proteins to the dataset")
st.caption("A reviewed protein is kept only if it has at least one UniProt GO annotation with "
           "allowed positive evidence (experimental or curated). Excluded proteins enter no split.")
funnel = proteins.assign(kept=proteins.split.isin(c.SPLITS)).groupby("species").kept.agg(["sum", "count"])
funnel = funnel.rename(columns={"sum": "kept", "count": "reviewed"}).reset_index()
funnel["excluded"] = funnel.reviewed - funnel.kept
fig = go.Figure()
for status, color in [("kept", c.SERIES[c.mode()][0]), ("excluded", c.INK[c.mode()]["axis"])]:
    fig.add_bar(y=funnel.species, x=funnel[status], name=status, orientation="h", marker_color=color,
                marker_line=dict(width=2, color=c.INK[c.mode()]["surface"]),
                hovertemplate="%{y}<br>" + status + ": %{x:,}<extra></extra>")
fig.update_layout(barmode="stack", xaxis_title="Reviewed proteins", yaxis_title=None)
c.show(c.style(fig, height=230), funnel)
reasons = proteins[proteins.split == "excluded"].exclusion_reason.fillna("unknown").value_counts()
if len(reasons):
    with st.expander("Why proteins were excluded"):
        st.dataframe(reasons.rename_axis("reason").reset_index(name="proteins"), hide_index=True)

# ---------------------------------------------------------------- split
left, right = st.columns(2)
with left:
    st.subheader("Split by species")
    counts = selected.groupby(["split", "species"]).size().reset_index(name="proteins")
    fig = px.bar(counts, x="split", y="proteins", color="species", color_discrete_map=species_color,
                 category_orders={"split": c.SPLITS, "species": all_species})
    fig.update_traces(marker_line=dict(width=2, color=c.INK[c.mode()]["surface"]),
                      hovertemplate="%{x}<br>%{fullData.name}: %{y:,}<extra></extra>")
    fig.update_layout(xaxis_title=None, yaxis_title="Proteins")
    c.show(c.style(fig), counts)
with right:
    st.subheader("Sequence length")
    fig = go.Figure()
    for split in [s for s in c.SPLITS if s in splits]:
        lengths = selected.length[selected.split == split].sort_values()
        if lengths.empty:
            continue
        fig.add_scatter(x=lengths, y=(pd.RangeIndex(1, len(lengths) + 1) / len(lengths)), name=split,
                        mode="lines", line=dict(width=2, color=split_color[split], shape="hv"),
                        hovertemplate=f"{split}<br>%{{y:.0%}} of proteins ≤ %{{x}} aa<extra></extra>")
    fig.add_vline(x=c.config.MAX_LEN, line=dict(width=1, dash="dot", color=c.INK[c.mode()]["secondary"]),
                  annotation_text=f"D = {c.config.MAX_LEN} (truncation)", annotation_position="bottom right")
    fig.update_layout(xaxis_title="Length (aa, log scale)", yaxis_title="Share of proteins",
                      xaxis_type="log", yaxis_tickformat=".0%")
    c.show(c.style(fig), selected.groupby("split").length.describe().reset_index())

# ---------------------------------------------------------------- labels
st.subheader("GO terms per protein")
ontology = st.segmented_control("Ontology", c.ONTOLOGIES, default="BP", key="labels_ontology") or "BP"
direct_only = st.toggle("Direct annotations only (before propagation)", value=False)
subset = selected_labels[selected_labels.ontology == ontology]
if direct_only:
    subset = subset[subset.direct == 1]
per_protein = subset.groupby("protein_id").size().reindex(selected.protein_id, fill_value=0)
fig = px.histogram(per_protein, nbins=60, color_discrete_sequence=[ontology_color[ontology]])
fig.update_traces(hovertemplate="%{x} terms: %{y:,} proteins<extra></extra>",
                  marker_line=dict(width=1, color=c.INK[c.mode()]["surface"]))
fig.update_layout(xaxis_title=f"{c.ONTOLOGY_NAMES[ontology]} terms per protein", yaxis_title="Proteins")
st.caption(f"{(per_protein == 0).sum():,} of {len(per_protein):,} selected proteins have no "
           f"{ontology} annotation; median {per_protein.median():.0f} terms.")
c.show(c.style(fig, legend=False), per_protein.describe().rename("terms per protein").reset_index())

# ---------------------------------------------------------------- vocabulary threshold
st.subheader("Output vocabulary: the minimum-annotation threshold M")
st.caption("Our predictors score only GO terms annotated to at least M training proteins; rarer "
           "terms are too sparse to learn. The evaluation still uses every test annotation.")
vocab = c.vocabulary()
m = st.slider("M (minimum training proteins per term)", 1, 300, c.config.MIN_ANNOTATIONS)
cols = st.columns(len(c.ONTOLOGIES))
test_labels = labels[labels.split == "test"]
for col, ont in zip(cols, c.ONTOLOGIES):
    v = vocab[vocab.ontology == ont]
    kept_terms = set(v.go_id[v.n_train_proteins >= m])
    t = test_labels[test_labels.ontology == ont]
    col.metric(f"{ont} terms kept", f"{len(kept_terms):,}", help=f"of {len(v):,} seen in training")
    col.caption(f"cover {t.go_id.isin(kept_terms).mean():.0%} of the {ont} test annotations")
fig = go.Figure()
for ont in c.ONTOLOGIES:
    counts = vocab.n_train_proteins[vocab.ontology == ont].sort_values(ascending=False).reset_index(drop=True)
    fig.add_scatter(x=counts.index + 1, y=counts, name=ont, mode="lines",
                    line=dict(width=2, color=ontology_color[ont]),
                    hovertemplate=f"{ont}: term rank %{{x}} has %{{y}} training proteins<extra></extra>")
fig.add_hline(y=m, line=dict(width=1, dash="dot", color=c.INK[c.mode()]["secondary"]),
              annotation_text=f"M = {m}", annotation_position="top right")
fig.update_layout(xaxis_title="Term rank (log)", yaxis_title="Training proteins (log)",
                  xaxis_type="log", yaxis_type="log")
c.show(c.style(fig), vocab.groupby("ontology").n_train_proteins.describe().reset_index())

# ---------------------------------------------------------------- explorer
st.subheader("Protein explorer")
options = selected.sort_values("protein_id")
if options.empty:
    st.info("No protein matches the filters.")
else:
    protein_id = st.selectbox("Protein (type to search)", options.protein_id,
                              format_func=lambda p: f"{p} · {options.set_index('protein_id').species[p]}")
    p = options.set_index("protein_id").loc[protein_id]
    cols = st.columns(4)
    c.tile(cols[0], "Species", p.species)
    c.tile(cols[1], "Split", p.split)
    c.tile(cols[2], "Length", f"{p.length} aa")
    c.tile(cols[3], "Similarity group", p.cluster_id)
    st.markdown(f"[Open in UniProt](https://www.uniprot.org/uniprotkb/{protein_id}/entry)")
    with st.expander("Sequence"):
        st.code("\n".join(p.sequence[i:i + 60] for i in range(0, len(p.sequence), 60)), language=None)
    terms = labels[labels.protein_id == protein_id].join(c.go_terms()[["name"]], on="go_id")
    terms = terms.assign(annotation=terms.direct.map({1: "direct", 0: "propagated"}))
    terms = terms.sort_values(["ontology", "direct", "go_id"], ascending=[True, False, True])
    st.dataframe(terms[["ontology", "go_id", "name", "annotation"]], hide_index=True,
                 width="stretch")
