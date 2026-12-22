"""Static charts and a four-page report, computed from the same result table."""

import textwrap

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator, StrMethodFormatter

from .statistics import counts, positions

INK = "#152F42"
TEAL = "#007970"
RUST = "#B64D2A"
BLUE = "#356B9C"
GRAY = "#4A6270"
LIGHT = "#E2EBED"
TITLES = {
    "VariantType": "Variant types",
    "Position": "Records by genomic position",
    "ClinicalSignificance": "Reported germline classifications",
    "ReviewStatus": "ClinVar review status",
    "Consequence": "Predicted consequences on TP53",
}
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
SHORT = {
    "criteria provided, single submitter": "One submitter with criteria",
    "criteria provided, multiple submitters, no conflicts": "Multiple submitters, no conflicts",
    "criteria provided, conflicting classifications": "Conflicting, criteria provided",
    "no assertion criteria provided": "No criteria provided",
    "no classification provided": "No classification",
    "reviewed by expert panel": "Expert panel",
    "Conflicting classifications of pathogenicity": "Conflicting classifications",
    "Pathogenic/Likely pathogenic/Pathogenic, low penetrance": "Pathogenic / likely / low penetrance",
    "SNV": "Single nucleotide variant",
}


def label(value):
    value = SHORT.get(value, value)
    return value.replace("_variant", "").replace("_", " ").replace("&", " + ")


def grouped(df, field, limit=9):
    vals = counts(df, field)
    if len(vals) > limit:
        rest = vals.iloc[limit - 1 :]
        vals = vals.iloc[: limit - 1].copy()
        vals.loc[f"Other ({len(rest)} labels)"] = rest.sum()
    return vals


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
            "Chromosome 17  /  GRCh38 position (bp)", color=GRAY, fontsize=size, labelpad=9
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
    fig.text(0.055, 0.855, f"TP53    /    GRCh38    /    {n:,} records", color=GRAY, fontsize=11)
    note = (
        "Ensembl VEP   •   MANE Select   •   + joins terms on the same record"
        if field == "Consequence"
        else "NCBI ClinVar   •   Counts by Variation ID"
    )
    fig.text(0.055, 0.032, note, color=GRAY, fontsize=9)
    fig.savefig(path, dpi=145)
    plt.close(fig)


def page(section, title, number):
    fig = plt.figure(figsize=(8.5, 11))
    fig.add_artist(Rectangle((0, 0.976), 1, 0.024, transform=fig.transFigure, color=TEAL, lw=0))
    fig.text(
        0.078,
        0.928,
        "TP53      /      GRCh38      /      " + section.upper(),
        color=TEAL,
        size=9,
        weight="bold",
    )
    fig.text(0.078, 0.857, title, color=INK, size=24, weight="bold")
    line(fig, 0.074)
    fig.text(
        0.078,
        0.042,
        "Research and education only     /     No individual risk estimates",
        color=GRAY,
        size=8.5,
    )
    fig.text(0.922, 0.042, f"{number:02d}   /   04", ha="right", size=9, color=TEAL, weight="bold")
    return fig


def line(fig, y):
    fig.add_artist(
        Rectangle((0.078, y), 0.844, 0.0012, transform=fig.transFigure, linewidth=0, color=LIGHT)
    )


def body(fig, y, text, width=91):
    fig.text(
        0.078, y, textwrap.fill(text, width), va="top", fontsize=10, color=GRAY, linespacing=1.45
    )


def heading(fig, y, text):
    fig.text(0.078, y, text, color=INK, size=13, weight="bold")


def metric(fig, x, value, caption):
    fig.text(x, 0.728, f"{value:,}", color=TEAL, weight="bold", size=24)
    fig.text(x, 0.700, caption, color=GRAY, size=9.5)


def pdf_report(df, qc, path):
    src, vep = qc["source"], qc["vep"]
    date = src["downloaded"] if src["downloaded"] != "unknown" else src.get("processed", "unknown")
    n, sites = len(df), positions(df)
    types = counts(df, "VariantType")
    sig = counts(df, "ClinicalSignificance")
    rev = counts(df, "ReviewStatus")
    terms = counts(df, "Consequence")
    annotated = int(terms.sum())
    with PdfPages(
        path,
        metadata={
            "Title": "TP53 variation on GRCh38",
            "Author": "TP53 Variant Analysis",
            "CreationDate": None,
        },
    ) as report:
        fig = page("01   Overview", "Variation in the TP53 gene", 1)
        body(
            fig,
            0.823,
            f"We analyzed {src['format']} records mapped to the TP53 interval on human chromosome 17. The input date was {date}.",
        )
        metric(fig, 0.078, n, "Retained records")
        metric(fig, 0.375, len(sites), "Distinct positions")
        metric(fig, 0.675, annotated, "Records with VEP results")
        line(fig, 0.668)
        heading(fig, 0.628, "What kinds of changes appear?")
        chart(fig.add_axes([0.36, 0.446, 0.555, 0.152]), df, "VariantType")
        body(
            fig,
            0.422,
            f"The most frequent type was {label(types.index[0]).lower()} ({types.iloc[0]:,} of {n:,} records, {types.iloc[0] / n:.1%}). "
            "ClinVar submission counts cannot estimate how common an allele is in a population.",
        )
        heading(fig, 0.337, "Where do the records fall?")
        chart(fig.add_axes([0.15, 0.188, 0.755, 0.122]), df, "Position", 8)
        peak = sites.loc[sites.Records.idxmax()]
        body(
            fig,
            0.116,
            f"Position {peak.Position:,} has {peak.Records:,} records, the maximum at one coordinate. "
            "Distinct alleles can share the same VCF anchor.",
        )
        report.savefig(fig)
        plt.close(fig)

        fig = page("02   Evidence", "What ClinVar reports", 2)
        body(
            fig,
            0.818,
            "Each record contributes once per chart. Combined labels stay together. An unreported value means the source field was empty or used a missing-value marker.",
        )
        heading(fig, 0.738, "Germline classification")
        chart(fig.add_axes([0.456, 0.465, 0.47, 0.25]), df, "ClinicalSignificance", 8.5)
        conflicts = int(df.ClinicalSignificance.str.contains("conflict", case=False).sum())
        body(
            fig,
            0.445,
            f"The largest category is {label(sig.index[0]).lower()} ({sig.iloc[0]:,} records). "
            f"{conflicts:,} records have a conflicting classification. The chart groups less common labels when space is limited. The CSV retains every label.",
        )
        heading(fig, 0.356, "Review status")
        chart(fig.add_axes([0.456, 0.158, 0.47, 0.175]), df, "ReviewStatus", 8.5)
        expert = int(rev.get("reviewed by expert panel", 0))
        body(
            fig,
            0.14,
            f"Expert panels reviewed {expert:,} of {n:,} records ({expert / n:.1%}). Review status describes the submission and review process. It does not resolve conflicting assertions or prove a molecular effect.",
        )
        report.savefig(fig)
        plt.close(fig)

        fig = page("03   Annotation", "Predictions for one transcript", 3)
        release = ", ".join(map(str, vep["releases"])) or "no live query"
        body(
            fig,
            0.819,
            f"Ensembl VEP (release {release}) returned a TP53 MANE Select match for {vep['matched_alleles']:,} of "
            f"{vep['requested_alleles']:,} submitted alleles. The chart counts only matched records."
            if vep["requested_alleles"]
            else "This run used no Ensembl VEP queries. Unannotated records have no predicted consequence in the table.",
        )
        heading(fig, 0.723, "Consequence combinations")
        chart(fig.add_axes([0.465, 0.446, 0.45, 0.25]), df, "Consequence", 8.3)
        if annotated:
            top = label(terms.index[0])
            body(
                fig,
                0.418,
                f"The leading combination was {top} ({terms.iloc[0]:,}/{annotated:,}, {terms.iloc[0] / annotated:.1%}). "
                "A plus sign joins terms on the same transcript. The CSV contains the full terms, transcript accessions and available HGVS changes.",
            )
        else:
            body(fig, 0.418, "No matched predictions are available. Empty fields mean unannotated.")
        line(fig, 0.334)
        heading(fig, 0.295, "How the sample was selected")
        body(
            fig,
            0.268,
            "We ranked unique normalized alleles by the SHA-256 digest of their genomic key and took the first eligible entries. Both the reference and alternate alleles had to be 100 bases or shorter. "
            "We matched VEP results by the submitted allele and checked assembly, coordinates, alleles and gene.",
        )
        body(
            fig,
            0.163,
            "The sample can miss rare consequences. Other transcripts can produce different predictions. A predicted consequence alone cannot establish disease causation, cancer risk or the need for treatment.",
        )
        report.savefig(fig)
        plt.close(fig)

        fig = page("04   Reproducibility", "From source to analysis", 4)
        body(
            fig,
            0.817,
            f"The input contained {src['source_rows']:,} rows. We selected the exact TP53 gene symbol and GRCh38 assembly, then checked chromosome 17 and the reference sequence before analysis.",
        )
        heading(fig, 0.726, "Record accounting")
        entries = [("TP53 on GRCh38", qc["input_rows"])]
        entries += list(sorted(qc["excluded"].items()))
        entries += [("Retained", n)]
        for i, (name, value) in enumerate(entries):
            y = 0.686 - i * min(0.034, 0.18 / max(len(entries) - 1, 1))
            fig.text(0.09, y, name, fontsize=9, color=INK)
            fig.text(0.9, y, f"{value:,}", fontsize=9, weight="bold", color=TEAL, ha="right")
            line(fig, y - 0.01)
        heading(fig, 0.446, "Representation and checks")
        body(
            fig,
            0.419,
            f"We compared VCF reference bases with RefSeq NC_000017.11, trimmed redundant bases and left-aligned indels. The interval was {qc['locus'][0]:,} to {qc['locus'][1]:,} inclusive. "
            f"{qc['normalized']:,} accepted records changed representation and {qc['duplicate_allele_rows']:,} shared an allele with an earlier record.",
        )
        body(
            fig,
            0.312,
            "A single nucleotide variant (SNV) replaces one base. Insertions add bases and deletions remove bases. Other replacements are complex. Exact gene and coordinate filters exclude some structural, multigene and flanking records.",
        )
        heading(fig, 0.213, "Data sources and run history")
        for i, (name, url) in enumerate(
            [
                ("NCBI ClinVar", "https://www.ncbi.nlm.nih.gov/clinvar/docs/ftp_primer/"),
                ("RefSeq", src["reference_url"]),
                ("Ensembl VEP", "https://rest.ensembl.org/documentation/info/vep_region_post"),
                (
                    "Ensembl TP53",
                    "https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=ENSG00000141510",
                ),
            ]
        ):
            fig.text(
                0.079 + i * 0.214, 0.174, name + "  ↗", url=url, color=TEAL, size=9.5, weight="bold"
            )
        body(
            fig,
            0.15,
            f"ClinVar file timestamp (UTC)   {src.get('last_modified', 'not supplied')}. "
            "The QC file records source identifiers, checksums, software versions, missing fields and the VEP query date.",
        )
        report.savefig(fig)
        plt.close(fig)


def render(df, qc, out):
    with plt.rc_context({"font.family": "DejaVu Sans", "pdf.fonttype": 42}):
        for field, stem in FILENAMES.items():
            standalone(df, field, out / "results" / "figures" / f"{stem}.png")
        pdf_report(df, qc, out / "report" / "final_report.pdf")
