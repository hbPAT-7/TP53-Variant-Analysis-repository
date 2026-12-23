"""A local Streamlit explorer for the bundled results or a new pipeline run."""

import argparse
from pathlib import Path

import plotly.graph_objects as go
import streamlit as st

from scripts.dashboard_data import read_quality, read_report, read_variants, search_records
from scripts.labels import label
from scripts.statistics import counts, positions

TITLE = "Analyzing Genetic Variations in the Human TP53 Gene Using Python"
st.set_page_config(page_title=TITLE, page_icon="🧬", layout="wide")
parser = argparse.ArgumentParser(add_help=False)
parser.add_argument("--run-dir", type=Path, default=Path(__file__).resolve().parent)
ROOT = parser.parse_known_args()[0].run_dir
TEAL, BLUE, RUST = "#007970", "#356B9C", "#B64D2A"


def histogram(frame, column, color, key):
    values = counts(frame, column)
    if not len(values):
        st.info("No matching predictions. Broaden your filters to see annotated records.")
        return
    names = [label(s) for s in values.index]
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


def show_run_details(qc):
    """The report covers the whole run, independent of the current selection."""
    if qc is None:
        return
    with st.expander("Optional technical details and full report"):
        st.write(
            f"Python kept {qc['retained']:,} of {qc['input_rows']:,} records before filtering. "
            "The source details include the Variant Effect Predictor (VEP) settings."
        )
        st.json(
            {"Exclusions": qc["excluded"], "VEP": qc["vep"], "Source": qc["source"]},
            expanded=False,
        )
        report = read_report(ROOT / "report/final_report.pdf")
        if report is None:
            st.info("The PDF is unavailable. Restore final_report.pdf from this run or rebuild it.")
        else:
            st.download_button(
                "Download the full report",
                report,
                "final_report.pdf",
                "application/pdf",
            )


def clear_filters(bounds, keep_search=False):
    # Explicit values also reset the browser widgets. Popping keys can leave stale inputs.
    for key in ("kind", "class", "review", "effect"):
        st.session_state[key] = []
    st.session_state["annotated"] = False
    if bounds[0] != bounds[1]:
        st.session_state["interval"] = bounds
    if not keep_search:
        clear_search()


def clear_search():
    st.session_state["search"] = ""


csv = ROOT / "data" / "processed" / "tp53_variants.csv"
if not csv.exists():
    st.error("No results here. Run python -m scripts.pipeline first.")
    st.stop()
try:
    df, count = read_variants(csv)
except ValueError as error:
    st.error(f"{error} Check data/processed/tp53_variants.csv or rebuild the run.")
    st.stop()
if count:
    st.warning(f"Ignored {count:,} exact duplicate {'row' if count == 1 else 'rows'} in the CSV.")
source = "ClinVar  •  Chromosome 17  •  Human reference genome version 38"
try:
    qc, date = read_quality(ROOT / "results/qc.json", len(df))
    source += f"  •  {date}"
except ValueError as error:
    qc = None
    st.warning(
        f"{error} Showing CSV results only. "
        "Use files from the same run to restore the summary and PDF."
    )
bounds = int(df.Position.min()), int(df.Position.max())
with st.sidebar:
    st.header("Filter records")
    st.button("Reset all filters", key="reset_all", on_click=clear_filters, args=(bounds,))
    types = st.multiselect(
        "Variant type",
        sorted(df.VariantType.unique()),
        format_func=lambda s: "Single nucleotide variant" if s == "SNV" else s,
        key="kind",
        placeholder="All types",
    )
    start, end = bounds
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
    terms = sorted({v for entry in df.Consequence for v in entry.split("&") if v})
    if not terms:
        # A previous version of this run may have had predictions.
        st.session_state.pop("annotated", None)
        st.session_state.pop("effect", None)
        st.caption("This run has no predictions. The other filters are still available.")
    predicted = st.checkbox("Only records with predictions", key="annotated", disabled=not terms)
    effects = st.multiselect(
        "Predicted effect",
        terms,
        format_func=lambda s: s.replace("_variant", "").replace("_", " "),
        key="effect",
        placeholder="Any term" if terms else "No predictions",
        disabled=not terms,
    )
    query = st.text_input(
        "Record, position or change",
        key="search",
        placeholder="12356, rs11540652 or chr17:7674220",
        help=(
            "Use chr17:7,674,220 for an exact starting position. A number alone is a ClinVar ID. "
            "An rs number may match several records. Text such as p.Asp49Asn searches "
            "the coding and protein descriptions."
        ),
    ).strip()
    st.caption(
        "Use chr17: followed by a position. Record numbers and rs codes match exactly. "
        "All tabs use these filters."
    )

matches = search_records(df, query)
filtered = matches.loc[matches.Position.between(start, end)]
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

st.title(TITLE)
st.write(
    "The tumor protein p53 gene (TP53) helps control when cells divide. "
    "These records show changes in its deoxyribonucleic acid (DNA) sequence. "
    "Each record describes a variant. Many people can share the same variant."
)
st.caption(source)
if filtered.empty:
    if query and matches.empty:
        st.warning("No record in this run matches your search. Check the ID or change description.")
        st.button("Clear search", key="clear_search", on_click=clear_search)
    elif query:
        st.warning(
            f"Your search found {len(matches):,} matching "
            f"{'record' if len(matches) == 1 else 'records'}, but the filters exclude all matches."
        )
        st.button(
            "Keep search and clear other filters",
            key="keep_search",
            on_click=clear_filters,
            args=(bounds, True),
        )
    else:
        st.warning("No records match this combination of filters.")
        st.button("Show all records", key="show_all", on_click=clear_filters, args=(bounds,))
    show_run_details(qc)
    st.stop()
columns = st.columns(4)
metrics = [
    ("Selected records", len(filtered)),
    ("Distinct positions", filtered.Position.nunique()),
    ("Records with predictions", int(filtered.Consequence.ne("").sum())),
    (
        "Conflicting classifications",
        int(filtered.ClinicalSignificance.str.contains("conflict", case=False).sum()),
    ),
]
for column, (name, value) in zip(columns, metrics, strict=True):
    column.metric(name, f"{value:,}", border=True)
variation, evidence, prediction, records = st.tabs(
    ["Genomic positions", "ClinVar evidence", "Predicted effects", "Records"]
)
with variation:
    st.subheader("Records at each position")
    st.caption(
        "Each dot marks a position on chromosome 17. Higher dots show where several different "
        "changes start at the same place. Use the position slider to filter all tabs."
    )
    loc = positions(filtered)
    plot = go.Figure(
        go.Scatter(
            x=loc.Position,
            y=loc.Records,
            mode="markers",
            marker=dict(size=7, opacity=0.72, color=TEAL),
            hovertemplate="Position %{x:,}<br>%{y} records<extra></extra>",
        )
    )
    plot.update_layout(
        margin=dict(l=15, r=20, t=10, b=10),
        height=285,
        xaxis=dict(title="Position on chromosome 17", tickformat=",d"),
        yaxis=dict(title="Records", rangemode="tozero", dtick=1),
    )
    if len(loc) == 1:
        plot.update_xaxes(tickmode="array", tickvals=[int(loc.Position.iloc[0])])
    st.plotly_chart(plot, config={"displaylogo": False})
    st.subheader("Variant types")
    st.caption(
        "A single nucleotide variant (SNV) replaces one DNA letter. Deletions remove letters, "
        "insertions add them and complex changes replace longer stretches. The bars compare record counts."
    )
    histogram(filtered, "VariantType", BLUE, "types")
with evidence:
    st.subheader("How labs classified the variants")
    st.caption(
        "Germline classifications describe possible links to inherited conditions. "
        "Uncertain means the evidence is inconclusive. Conflicting means submitters disagreed."
    )
    histogram(filtered, "ClinicalSignificance", TEAL, "significance")
    st.subheader("Review status")
    st.caption(
        "This graph shows who evaluated each change and whether they explained their decision. "
        "A review level cannot tell us how severe a condition is."
    )
    histogram(filtered, "ReviewStatus", BLUE, "reviews")
with prediction:
    st.subheader("What could change in the gene or protein?")
    st.caption(
        "Ensembl’s Variant Effect Predictor estimates possible effects for a subset of records. "
        "Missense means a building block of the protein may change. A plus sign joins predictions "
        "for the same record. A blank field means we have no prediction."
    )
    if terms:
        histogram(filtered, "Consequence", RUST, "predictions")
    else:
        st.info("This run has no predicted effects. The table below shows the annotation status.")
    st.write("Annotation coverage")
    st.dataframe(
        counts(filtered, "AnnotationStatus").rename("Records").reset_index(), hide_index=True
    )
with records:
    st.subheader(f"{len(filtered):,} of {len(df):,} records")
    st.caption(
        "The table uses the original data headings. The file contains only the selected rows."
    )
    with st.expander("What do the column names mean?"):
        st.write(
            "VariationID is the ClinVar identifier. The Single Nucleotide Polymorphism Database "
            "(dbSNP) assigns reference numbers beginning with rs. Several changes can share one. "
            "Assembly identifies the human reference genome, here Genome Reference Consortium Human Build 38 (GRCh38)."
        )
        st.write(
            "Transcript identifies a copy of the gene’s instructions. MANE stands for Matched Annotation "
            "from the National Center for Biotechnology Information and the European Molecular Biology Laboratory’s European Bioinformatics Institute. "
            "HGVSc and HGVSp use Human Genome Variation Society notation for coding and protein changes. "
            "Single nucleotide variants appear as SNV."
        )
    st.download_button(
        "Download selected rows as comma-separated values (CSV)",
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
show_run_details(qc)
st.caption(
    "Research and education only. Record counts do not measure population frequency. "
    "Predictions cannot establish individual disease risk."
)
