"""Static charts and a four-page report, computed from the same result table."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import MaxNLocator, StrMethodFormatter

from .labels import TITLES, grouped, label
from .report import pdf_report
from .statistics import positions

INK = "#152F42"
TEAL = "#007970"
RUST = "#B64D2A"
BLUE = "#356B9C"
GRAY = "#4A6270"
LIGHT = "#E2EBED"
FILENAMES = dict(
    zip(
        TITLES,
        [
            "variant_distribution",
            "genomic_positions",
            "clinical_significance",
            "review_status",
            "consequences",
        ],
        strict=True,
    )
)


def chart(ax, df, field, size=9):
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.tick_params(length=0, pad=6, colors=INK, labelsize=size)
    ax.set_axisbelow(True)
    if field == "Position":
        loc = positions(df)
        ax.vlines(loc.Position, 0, loc.Records, color=TEAL, lw=0.85)
        ax.scatter(loc.Position, loc.Records, color=TEAL, s=3, linewidths=0)
        ax.set_ylim(0, loc.Records.max() * 1.1)
        if len(loc) == 1:
            ax.set_xlim(loc.Position[0] - 2, loc.Position[0] + 2)
        ax.xaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
        ax.xaxis.set_major_locator(MaxNLocator(5, integer=True))
        ax.yaxis.set_major_locator(MaxNLocator(5, integer=True))
        ax.set_xlabel(
            "Position on chromosome 17 (human reference genome version 38)",
            color=GRAY,
            fontsize=size,
            labelpad=9,
        )
        ax.set_ylabel("Records", color=GRAY, fontsize=size)
        ax.grid(axis="y", color=LIGHT)
        return
    vals = grouped(df, field)
    if vals.empty:
        ax.set_axis_off()
        ax.text(0.5, 0.5, "No matching predictions in this run", ha="center", color=GRAY)
        return
    color = {"Consequence": RUST, "ReviewStatus": BLUE}.get(field, TEAL)
    y = np.arange(len(vals))
    labels = [label(x) for x in vals.index]
    labels = [x if len(x) <= 36 else x[:34] + "…" for x in labels]
    ax.barh(y, vals.values, color=color, height=0.58)
    ax.set_yticks(y, labels)
    ax.set_xticks([])
    ax.set_xlim(0, vals.max() * 1.24)
    ax.set_ylim(len(y) - 0.45, -0.55)
    for i, val in enumerate(vals):
        ax.text(
            val + vals.max() * 0.025,
            i,
            f"{val:,}",
            va="center",
            fontsize=size,
            fontweight="bold",
            color=INK,
        )


def standalone(df, field, path):
    fig = plt.figure(figsize=(9.2, 4.95))
    left = 0.105 if field == "Position" else 0.365
    ax = fig.add_axes(
        [
            left,
            0.195 if field == "Position" else 0.13,
            0.965 - left,
            0.585 if field == "Position" else 0.65,
        ]
    )
    chart(ax, df, field, 10)
    n = df.Consequence.ne("").sum() if field == "Consequence" else len(df)
    fig.text(0.055, 0.92, TITLES[field], color=INK, fontsize=18, weight="bold")
    fig.text(0.055, 0.855, f"TP53    /    {n:,} ClinVar records", color=GRAY, fontsize=11)
    note = {
        "VariantType": "Longer bars show which changes appear more often in the records. Each variant counts once.",
        "Position": "A tall line marks a position where several different changes start. The height counts records.",
        "ClinicalSignificance": "An uncertain result means that the evidence is inconclusive. Conflicting results reflect disagreement.",
        "ReviewStatus": "The bars show who reviewed the evidence and whether they reported how they reached a decision.",
        "Consequence": "Only records with predictions appear here. A single record can have several predicted effects.",
    }[field]
    fig.text(0.055, 0.032, note, color=GRAY, fontsize=9)
    fig.savefig(path, dpi=145)
    plt.close(fig)


def render(df, qc, out, reference):
    with plt.rc_context({"font.family": "DejaVu Sans", "pdf.fonttype": 42}):
        for field, stem in FILENAMES.items():
            standalone(df, field, out / "results" / "figures" / f"{stem}.png")
        pdf_report(df, qc, out / "report" / "final_report.pdf", reference)
