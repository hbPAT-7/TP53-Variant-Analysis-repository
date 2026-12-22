"""A local Streamlit explorer for the bundled results or a new pipeline run."""

import argparse
import json
from pathlib import Path

import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from scripts.statistics import counts, positions

st.set_page_config(page_title="TP53 | Variant explorer", page_icon="🧬", layout="wide")
parser = argparse.ArgumentParser(add_help=False)
parser.add_argument("--run-dir", type=Path, default=Path(__file__).resolve().parent)
ROOT = parser.parse_known_args()[0].run_dir
TEAL, BLUE, RUST = "#007970", "#356B9C", "#B64D2A"


def histogram(frame, column, color, key):
    values = counts(frame, column)
    if not len(values):
        st.info("No matching predictions. Broaden your filters to see annotated records.")
        return
    names = [s.replace("_variant", "").replace("_", " ").replace("&", " + ") for s in values.index]
    short = [v if len(v) < 40 else v[:37] + "…" for v in names]
    fig = go.Figure(
        go.Bar(
            x=values.tolist(),
            y=list(range(len(values))),
            orientation="h",
            marker_color=color,
            text=values.tolist(),
            textposition="outside",
            cliponaxis=False,
            customdata=values.index.tolist(),
            hovertemplate="%{customdata}<br>%{x:,} records<extra></extra>",
        )
    )
    fig.update_layout(
        height=max(215, 33 * len(values) + 40),
        margin=dict(t=15, b=15, r=35, l=10),
        bargap=0.34,
        xaxis=dict(visible=False, range=[0, values.max() * 1.14]),
        yaxis=dict(
            tickvals=list(range(len(short))),
            ticktext=short,
            autorange="reversed",
            automargin=True,
            showgrid=False,
            zeroline=False,
        ),
    )
    st.plotly_chart(fig, key=key, config={"displayModeBar": False})


def clear_filters():
    for key in ["kind", "interval", "class", "review", "annotated", "search", "effect"]:
        st.session_state.pop(key, None)


csv = ROOT / "data" / "processed" / "tp53_variants.csv"
if not csv.exists():
    st.error("No results here. Run python -m scripts.pipeline first.")
    st.stop()
df = pd.read_csv(csv, dtype=str, keep_default_na=False)
df["Position"] = df.Position.astype(int)
qc = json.loads((ROOT / "results/qc.json").read_text())
date = qc["source"]["downloaded"]
if date == "unknown":
    date = qc["source"]["processed"]
with st.sidebar:
    st.header("Filter records")
    st.button("Reset all filters", on_click=clear_filters)
    types = st.multiselect(
        "Variant type", sorted(df.VariantType.unique()), key="kind", placeholder="All types"
    )
    start, end = int(df.Position.min()), int(df.Position.max())
    if start != end:
        start, end = st.slider(
            "Position on chromosome 17", start, end, (start, end), key="interval"
        )
    clinical = st.multiselect(
        "ClinVar classification",
        sorted(df.ClinicalSignificance.unique()),
        placeholder="All classifications",
        key="class",
    )
    reviews = st.multiselect(
        "Review status",
        sorted(df.ReviewStatus.unique()),
        placeholder="All review levels",
        key="review",
    )
    predicted = st.checkbox("Only VEP-annotated records", key="annotated")
    terms = sorted({v for entry in df.Consequence for v in entry.split("&") if v})
    effects = st.multiselect("Predicted consequence", terms, key="effect", placeholder="Any term")
    query = st.text_input(
        "Variation ID, rsID or HGVS", key="search", placeholder="e.g. 12356"
    ).strip()
    st.caption("Filters apply to all tabs. Multiple terms match any selected consequence.")

filtered = df.loc[df.Position.between(start, end)]
for col, choices in (
    ("VariantType", types),
    ("ClinicalSignificance", clinical),
    ("ReviewStatus", reviews),
):
    if choices:
        filtered = filtered.loc[filtered[col].isin(choices)]
if predicted:
    filtered = filtered.loc[filtered.Consequence.ne("")]
if effects:
    filtered = filtered.loc[
        filtered.Consequence.map(lambda s: bool(set(s.split("&")) & set(effects)))
    ]
if query:
    match = filtered.VariationID.eq(query) | filtered.dbSNP.str.lower().eq(query.lower())
    for col in ["HGVSc", "HGVSp"]:
        match |= filtered[col].str.contains(query, regex=False, case=False)
    filtered = filtered[match]

st.caption(f"CLINVAR    /    GRCh38    /    CHROMOSOME 17     •     {date}")
st.title("TP53 variant explorer")
st.write(
    "Explore reported variants, review status and predicted effects on the MANE Select transcript."
)
if filtered.empty:
    st.warning("No records match these filters. Clear a filter or reset the selection.")
    st.stop()
columns = st.columns(4)
metrics = [
    ("Selected records", len(filtered)),
    ("Distinct positions", filtered.Position.nunique()),
    ("VEP annotations", int(filtered.Consequence.ne("").sum())),
    (
        "Conflicting classifications",
        int(filtered.ClinicalSignificance.str.contains("conflict", case=False).sum()),
    ),
]
for column, (name, value) in zip(columns, metrics, strict=True):
    column.metric(name, f"{value:,}", border=True)
variation, evidence, prediction, records = st.tabs(
    ["Genomic positions", "ClinVar evidence", "VEP consequences", "Records"]
)
with variation:
    st.subheader("Records at each position")
    st.caption(
        "Hover for counts or drag across a region to zoom. Use the position slider to filter the other tabs."
    )
    loc = positions(filtered)
    plot = go.Figure(
        go.Scatter(
            x=loc.Position,
            y=loc.Records,
            mode="markers",
            marker=dict(size=7, opacity=0.72, color=TEAL),
            hovertemplate="chr17:%{x:,}<br>%{y} records<extra></extra>",
        )
    )
    plot.update_layout(
        margin=dict(l=15, r=20, t=10, b=10),
        height=285,
        xaxis=dict(title="GRCh38 position (bp)", tickformat=",d"),
        yaxis=dict(title="Records", rangemode="tozero", dtick=1),
    )
    st.plotly_chart(plot, config={"displaylogo": False})
    st.subheader("Variant types")
    histogram(filtered, "VariantType", BLUE, "types")
with evidence:
    st.subheader("Reported germline classifications")
    histogram(filtered, "ClinicalSignificance", TEAL, "significance")
    st.subheader("Review status")
    st.caption(
        "The review process and the reported classification are distinct. Conflicting labels stay visible."
    )
    histogram(filtered, "ReviewStatus", BLUE, "reviews")
with prediction:
    st.subheader("Consequence combinations")
    st.caption(
        "Only matched predictions appear here. A plus sign joins terms on the same record. "
        "Absence of a prediction does not imply a benign allele."
    )
    histogram(filtered, "Consequence", RUST, "predictions")
    st.write("Annotation coverage")
    st.dataframe(
        counts(filtered, "AnnotationStatus").rename("Records").reset_index(), hide_index=True
    )
with records:
    st.subheader(f"{len(filtered):,} of {len(df):,} records")
    st.download_button(
        "Download selected CSV",
        filtered.to_csv(index=False).encode(),
        "tp53_selection.csv",
        "text/csv",
        type="primary",
    )
    links = filtered.copy()
    links["ClinVar"] = "https://www.ncbi.nlm.nih.gov/clinvar/variation/" + links.VariationID + "/"
    st.dataframe(
        links,
        hide_index=True,
        column_order=["ClinVar", *filtered.columns],
        column_config={"ClinVar": st.column_config.LinkColumn(display_text="Open")},
    )
with st.expander("Source and quality checks"):
    st.write(
        f"The pipeline retained {qc['retained']:,} of {qc['input_rows']:,} GRCh38 candidates. "
        "The counts below apply before interactive filtering."
    )
    st.json(
        {"Exclusions": qc["excluded"], "VEP": qc["vep"], "Source": qc["source"]}, expanded=False
    )
    st.download_button(
        "Download full analysis PDF",
        (ROOT / "report/final_report.pdf").read_bytes(),
        "final_report.pdf",
        "application/pdf",
    )
st.caption(
    "Research and education only. Record counts do not measure population frequency. "
    "Predictions cannot establish individual disease risk."
)
