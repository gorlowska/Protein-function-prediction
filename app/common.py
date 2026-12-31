"""Shared loading, colours and chart styling for the Streamlit app.

Everything is read from files the pipeline already writes (data/processed, output,
reports), so the app never recomputes results: re-run a pipeline step and reload.
"""
from pathlib import Path
import gzip
import sys

import pandas as pd
import plotly.graph_objects as go
import streamlit as st

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src/pfp"))
import config  # noqa: E402  (pipeline defaults: paths, M, ontologies)

PROCESSED = ROOT / "data/processed"
OUTPUT = ROOT / "output"
REPORTS = ROOT / "reports"
TRAINING_DIR = REPORTS / "training"

ONTOLOGIES = list(config.ONTOLOGIES)                       # BP, MF, CC
ASPECT = config.ONTOLOGIES                                  # BP -> P ...
ONTOLOGY_OF_ASPECT = {v: k for k, v in ASPECT.items()}
ONTOLOGY_NAMES = {"BP": "Biological process", "MF": "Molecular function", "CC": "Cellular component"}
NAMESPACE_TO_ONTOLOGY = {"biological_process": "BP", "molecular_function": "MF", "cellular_component": "CC"}
SPLITS = ["train", "eval", "test"]

# Prediction files: output/<file>. Unknown output/*_test.csv files are picked up too.
METHODS = {
    "naive": ("Naive", "naive_test.csv"),
    "dummy": ("Random", "predictions_test.csv"),
    "eggnog": ("eggNOG-mapper", "eggnog_test.csv"),
    "eggnog_excl": ("eggNOG-mapper, own species excluded", "eggnog_excl_test.csv"),
    "deepfri": ("DeepFRI", "deepfri_test.csv"),
    "deepgose": ("DeepGO-SE", "deepgose_test.csv"),
    "oracle": ("Oracle (sanity check)", "oracle_test.csv"),
}
REFERENCE_METHODS = {"oracle"}     # drawn as a neutral dashed line, never a series colour

# ---------------------------------------------------------------- colours
# Validated categorical palette (fixed order; colour follows the entity, never its rank).
SERIES = {
    "light": ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"],
    "dark": ["#338ced", "#e76624", "#00a888", "#d28e05", "#e24d8b", "#0aac23", "#9887ef", "#eb6263"],
}
INK = {
    "light": {"primary": "#191919", "secondary": "#666666", "grid": "#e7e7e7", "axis": "#c2c2c2",
              "surface": "#ffffff", "reference": "#8c8c8c"},
    "dark": {"primary": "#efefef", "secondary": "#9c9c9c", "grid": "#303030", "axis": "#474747",
             "surface": "#191919", "reference": "#8c8c8c"},
}
FONT = 'system-ui, -apple-system, "Segoe UI", sans-serif'


def mode():
    """'dark' or 'light', following the viewer's Streamlit theme."""
    try:
        return "dark" if st.context.theme.type == "dark" else "light"
    except Exception:
        return "light"


def slot_colors(keys):
    """{key: colour} by position in a FIXED list of keys (pass the full list, not a filtered one)."""
    palette = SERIES[mode()]
    return {key: palette[i % len(palette)] for i, key in enumerate(keys)}


def method_keys():
    """All method keys in fixed colour order: the known ones first, then new files by name."""
    known = [k for k in METHODS if k not in REFERENCE_METHODS]
    extra = sorted(p.name[:-len("_test.csv")] for p in OUTPUT.glob("*_test.csv"))
    extra = [k for k in extra if k not in METHODS and k not in {"predictions"}]
    return known + extra


def method_color(key):
    if key in REFERENCE_METHODS:
        return INK[mode()]["reference"]
    keys = method_keys()
    return slot_colors(keys).get(key, INK[mode()]["reference"])


def method_label(key):
    return METHODS.get(key, (key, None))[0]


def method_files():
    """{key: path} of the prediction files that exist."""
    files = {k: OUTPUT / f for k, (_, f) in METHODS.items() if (OUTPUT / f).exists()}
    for key in method_keys():
        if key not in METHODS and (OUTPUT / f"{key}_test.csv").exists():
            files[key] = OUTPUT / f"{key}_test.csv"
    return files


def style(fig, height=360, title=None, legend=True):
    """Recessive axes and grid, system font, transparent surface (works in light and dark)."""
    ink = INK[mode()]
    fig.update_layout(
        template="plotly_dark" if mode() == "dark" else "plotly_white",
        paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
        font=dict(family=FONT, color=ink["primary"], size=13),
        title=dict(text=title, font=dict(size=15)) if title else None,
        height=height, margin=dict(l=8, r=8, t=56 if title else 24, b=8),
        showlegend=legend,
        legend=dict(orientation="h", yanchor="bottom", y=1.02, x=0, title=None,
                    font=dict(color=ink["secondary"])),
        hoverlabel=dict(font_family=FONT),
        barcornerradius=4, bargap=0.25, bargroupgap=0.08,
    )
    axis = dict(gridcolor=ink["grid"], linecolor=ink["axis"], zeroline=False,
                tickfont=dict(color=ink["secondary"]), title_font=dict(color=ink["secondary"]))
    fig.update_xaxes(**axis)
    fig.update_yaxes(**axis)
    return fig


def show(fig, table=None, key=None):
    """Render a figure, with its data as a table one click away (accessibility)."""
    st.plotly_chart(fig, width="stretch", theme=None, key=key)
    if table is not None:
        with st.expander("Data table"):
            st.dataframe(table, width="stretch", hide_index=True)


# ---------------------------------------------------------------- data (cached)

@st.cache_data(show_spinner="Reading proteins…")
def proteins():
    """One row per reviewed protein: species, length, labels, and for kept ones split + cluster.

    master_all_reviewed holds every reviewed protein (with the exclusion reason),
    master_split only the eligible ones with their split; excluded proteins get split 'excluded'.
    """
    df = pd.read_csv(PROCESSED / "master_all_reviewed.tsv", sep="\t",
                     usecols=["protein_id", "species", "organism", "length", "sequence", "eligible",
                              "exclusion_reason", "n_labels", "go_ids_uniprot"])
    split = pd.read_csv(PROCESSED / "master_split.tsv", sep="\t", usecols=["protein_id", "cluster_id", "split"])
    df = df.merge(split, on="protein_id", how="left")
    df["split"] = df["split"].fillna("excluded")
    return df


@st.cache_data(show_spinner="Reading GO labels…")
def labels():
    """Propagated GO labels (protein, term, aspect, split, direct) with the ontology code."""
    df = pd.read_csv(config.LABELS_PATH, sep="\t")
    df["ontology"] = df.aspect.map(ONTOLOGY_OF_ASPECT)
    return df


@st.cache_data(show_spinner="Reading the training vocabulary…")
def vocabulary():
    df = pd.read_csv(config.VOCABULARY_PATH, sep="\t")
    df["ontology"] = df.aspect.map(ONTOLOGY_OF_ASPECT)
    return df


def go_terms():
    """GO id -> name, ontology, obsolete flag (also indexed by alternative ids)."""
    return _parse_obo()[0]


def go_parents():
    """GO id -> set of parent ids over is_a and part_of (the relations used for label propagation)."""
    return _parse_obo()[1]


def ancestors(terms, parents):
    """The terms and all their ancestors."""
    seen, stack = set(), list(terms)
    while stack:
        term = stack.pop()
        if term not in seen:
            seen.add(term)
            stack.extend(parents.get(term, ()))
    return seen


@st.cache_data(show_spinner="Reading the Gene Ontology…")
def _parse_obo():
    rows, term = [], None
    with gzip.open(config.OBO_GZ_PATH, "rt", encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("["):
                if term and "id" in term:
                    rows.append(term)
                term = {"alt": [], "parents": set()} if line == "[Term]" else None
            elif term is not None and ": " in line:
                key, value = line.split(": ", 1)
                if key == "id":
                    term["id"] = value
                elif key == "name":
                    term["name"] = value
                elif key == "namespace":
                    term["ontology"] = NAMESPACE_TO_ONTOLOGY.get(value)
                elif key == "alt_id":
                    term["alt"].append(value)
                elif key == "is_obsolete":
                    term["obsolete"] = value == "true"
                elif key == "is_a":
                    term["parents"].add(value.split()[0])
                elif key == "relationship" and value.startswith("part_of "):
                    term["parents"].add(value.split()[1])
    if term and "id" in term:
        rows.append(term)
    records = []
    for t in rows:
        for go_id in [t["id"], *t["alt"]]:
            records.append((go_id, t.get("name", ""), t.get("ontology"), t.get("obsolete", False)))
    table = pd.DataFrame(records, columns=["go_id", "name", "ontology", "obsolete"]).drop_duplicates("go_id").set_index("go_id")
    parents = {t["id"]: t["parents"] for t in rows}
    for t in rows:                       # alternative ids resolve to the primary term
        for alt in t["alt"]:
            parents.setdefault(alt, {t["id"]})
    return table, parents


@st.cache_data(show_spinner="Reading predictions…")
def predictions(path):
    df = pd.read_csv(path, dtype={"ProteinID": str, "GOterm": str, "Score": float})
    terms = go_terms()
    df["ontology"] = df.GOterm.map(terms.ontology)
    return df


def report_dirs():
    """Evaluation report directories (newest meeting first) that hold a summary.tsv."""
    return sorted((p.parent for p in REPORTS.glob("*/summary.tsv")), key=lambda p: p.name, reverse=True)


@st.cache_data
def evaluation(report_dir):
    report_dir = Path(report_dir)
    return (pd.read_csv(report_dir / "summary.tsv", sep="\t"),
            pd.read_csv(report_dir / "metrics_per_threshold.tsv", sep="\t"))


def tile(column, label, value, help=None):
    column.metric(label, value, help=help)
