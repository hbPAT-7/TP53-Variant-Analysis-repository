"""Create the illustrated report from the same records as the interactive charts."""

from datetime import date
from pathlib import Path

import matplotlib
from matplotlib.ticker import MaxNLocator
from reportlab.lib.colors import HexColor
from reportlab.lib.utils import simpleSplit
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

from .data_loader import OFFSET
from .labels import grouped, label
from .statistics import counts, positions

TITLE = "Analyzing Genetic Variations in the Human TP53 Gene Using Python"
W, H = 612, 792
L, R = 48, 564
NAVY, TEXT, MUTED = "#142F43", "#203847", "#405E6E"
TEAL, BLUE, RUST = "#006D65", "#315F99", "#AA4526"
RULE, PALE = "#C4D4D8", "#EDF5F4"
GENE = "https://medlineplus.gov/genetics/gene/tp53/"
BASES = "https://www.genome.gov/genetics-glossary/Deoxyribonucleic-Acid-DNA"
DATA = "https://www.ncbi.nlm.nih.gov/clinvar/docs/ftp_primer/"
RECORD = "https://www.ncbi.nlm.nih.gov/clinvar/variation/"
REF = "https://www.ncbi.nlm.nih.gov/nuccore/NC_000017.11"
REVIEW = "https://www.ncbi.nlm.nih.gov/clinvar/docs/review_status/"
MEANING = "https://medlineplus.gov/genetics/understanding/mutationsanddisorders/neutralmutations/"
EFFECTS = "https://www.ensembl.org/info/genome/variation/prediction/predicted_data.html"
TOOL = "https://www.ensembl.org/info/docs/tools/vep/index.html"


class Paper:
    """Letter-size pages with top-down coordinates and embedded, portable fonts."""

    def __init__(self, path):
        fonts = Path(matplotlib.get_data_path()) / "fonts" / "ttf"
        for key, face in {
            "Body": "STIXGeneral",
            "Display": "STIXGeneralBol",
            "Sans": "DejaVuSans",
            "Bold": "DejaVuSans-Bold",
            "Mono": "DejaVuSansMono-Bold",
        }.items():
            pdfmetrics.registerFont(TTFont(key, str(fonts / f"{face}.ttf")))
        self.c = Canvas(str(path), pagesize=(W, H), invariant=True)
        self.c.setTitle(TITLE)
        self.c.setAuthor("TP53 Variant Analysis")
        self.c.setSubject("A comparison of reported DNA changes in the human TP53 gene")
        self.c.showOutline()

    def box(self, x, y, width, height, color):
        self.c.setFillColor(HexColor(color))
        self.c.rect(x, H - y - height, width, height, fill=1, stroke=0)

    def text(self, x, y, value, size=10, face="Sans", color=TEXT, align="left", max_width=None):
        width = pdfmetrics.stringWidth(value, face, size)
        if max_width and width > max_width:
            return self.text(x, y, value, size * max_width / width, face, color, align)
        left = x - width * {"left": 0, "center": 0.5, "right": 1}[align]
        self.c.setFillColor(HexColor(color))
        self.c.setFont(face, size)
        self.c.drawString(left, H - y, value)
        return left + width

    def paragraph(self, y, words, size=13.1, gap=17, x=L, width=R - L, color=TEXT):
        for line in simpleSplit(words, "Body", size, width):
            self.text(x, y, line, size, "Body", color)
            y += gap
        return y - gap

    def page(self, number, topic, title):
        key = f"page{number}"
        self.c.bookmarkPage(key)
        self.c.addOutlineEntry(topic, key)
        self.text(L, 38, "BIOLOGY    /    RESEARCH REPORT", 8.8, "Bold", TEAL)
        self.text(R, 38, f"{topic.upper()}     /     {number} OF 4", 8.8, "Bold", MUTED, "right")
        self.box(L, 50, R - L, 1.2, TEAL)
        for i, part in enumerate(title.split("\n")):
            self.text(L, 89 + 31 * i, part, 29.5, "Display", NAVY, max_width=R - L)

    def finish(self, sources):
        self.box(L, 740, R - L, 0.7, RULE)
        self.text(L, 762, "SOURCES", 8.4, "Bold", MUTED)
        x = L + 63
        for name, url in sources:
            end = self.text(x, 762, name, 9.1, "Sans", TEAL)
            self.box(x, 764.3, end - x, 0.5, TEAL)
            self.c.linkURL(url, (x, H - 767, end, H - 750), relative=0)
            x = end + 19
        self.c.showPage()

    def section(self, y, title):
        self.text(L, y, title, 16.5, "Display", NAVY)

    def figure(self, y, num, title, total):
        self.text(L, y, f"FIGURE {num}", 9.5, "Bold", TEAL)
        self.text(L + 65, y, title, 12.1, "Bold", NAVY, max_width=332)
        self.text(R, y, f"{total:,} records", 9.7, "Sans", MUTED, "right")
        self.box(L, y + 8, R - L, 0.7, RULE)

    def bars(self, y, values, step, color, split=235, pct=False):
        maximum = max(values)
        end = R - (110 if pct else 55)
        for i, (category, count) in enumerate(values.items()):
            line = y + step * i
            name = label(category)
            self.text(L, line, name, 10.3, "Sans", TEXT, max_width=split - L - 12)
            self.box(
                split,
                line - 8.25,
                (end - split) * count / maximum,
                9.5,
                "#68808E" if category.startswith("Other (") else color,
            )
            self.text(R - (58 if pct else 0), line, f"{count:,}", 10.6, "Bold", NAVY, "right")
            if pct:
                self.text(R, line, f"{count / values.sum():.1%}", 10.2, "Sans", MUTED, "right")

    def location_plot(self, sites, top, bottom):
        left, right = L + 25, R - 22
        lo, hi = int(sites.Position.min()) - 2, int(sites.Position.max()) + 2
        peak = int(sites.Records.max())

        def x(pos):
            return left + (pos - lo) / (hi - lo) * (right - left)

        scale = (bottom - top) / peak
        for v in MaxNLocator(5, integer=True).tick_values(0, peak):
            if 0 <= v <= peak and v.is_integer():
                y = bottom - scale * v
                self.box(left, y, right - left, 0.6, RULE)
                self.text(left - 8, y + 3, f"{v:.0f}", 9, "Sans", MUTED, "right")
        for pos, count in sites.itertuples(index=False, name=None):
            self.box(x(pos) - 0.35, bottom - count * scale, 0.7, scale * count, TEAL)
        if len(sites) > 1:
            pos = int(sites.loc[sites.Records.idxmax(), "Position"])
            self.box(x(pos) - 1.1, top, 2.2, bottom - top, RUST)
            self.c.setFillColor(HexColor(RUST))
            self.c.circle(x(pos), H - top, 3.2, fill=1, stroke=0)
            self.text(x(pos), top - 9, f"{pos:,}", 9.4, "Bold", RUST, "center")
        for v in MaxNLocator(5, integer=True).tick_values(lo, hi):
            if lo <= v <= hi and v.is_integer():
                self.text(x(v), bottom + 15, f"{int(v):,}", 9, "Sans", MUTED, "center")
        self.text(
            (left + right) / 2,
            bottom + 33,
            "Position on chromosome 17",
            9.7,
            "Sans",
            MUTED,
            "center",
        )

    def sequence(self, y, ref, alt, vid):
        self.box(L, y, R - L, 86, PALE)
        for idx, (caption, sequence, color) in enumerate(
            [("Reference DNA", ref, TEAL), (f"Record {vid}", alt, RUST)]
        ):
            line = y + 30 + idx * 35
            self.text(L + 14, line, caption, 11, "Bold", NAVY, max_width=149)
            for j, letter in enumerate(sequence):
                center = L + 185 + j * 36
                highlight = j == len(ref) // 2
                if highlight:
                    self.box(center - 13, line - 19, 26, 26, color)
                self.text(
                    center, line, letter, 16, "Mono", "#FFFFFF" if highlight else NAVY, "center"
                )


def overview(p, df, qc):
    p.page(1, "Background", "Analyzing Genetic Variations in the\nHuman TP53 Gene Using Python")
    p.section(157, "Why I studied this gene")
    p.paragraph(
        180,
        "Before a cell divides, it copies its deoxyribonucleic acid (DNA). If the DNA is damaged, "
        "a protein called p53 can pause cell division while the cell makes repairs. The tumor protein "
        "p53 gene (TP53) gives the cell instructions for making p53. I chose TP53 because if "
        "p53 stops working properly, damaged cells can keep dividing and form a tumor.",
    )
    p.paragraph(
        264,
        "Scientists compare DNA to a reference sequence. A difference from that sequence is a variant. "
        "I wanted to know which type of change showed up most often in TP53.",
    )
    p.section(324, "How I compared the records")
    n = len(df)
    total = qc["input_rows"]
    source = qc["source"]
    stamp = source["downloaded"]
    if stamp == "unknown":
        stamp = source.get("processed", "unknown")
    when = "" if stamp == "unknown" else f" on {date.fromisoformat(stamp).strftime('%B %d, %Y')}"
    p.paragraph(
        346,
        f"I started with {total:,} TP53 records from ClinVar, a public database where labs report variants. "
        "I used Python to compare each record with the reference DNA on chromosome 17. "
        f"I left out {total - n:,} records that failed the checks, including {qc['excluded'].get('Missing allele', 0):,} with missing DNA letters. "
        f"That left {n:,} records to group by the type of change.",
    )
    p.figure(440, 1, "Types of DNA changes", n)
    types = counts(df, "VariantType")
    p.bars(473, types, 25, TEAL, split=210, pct=True)
    p.paragraph(
        583,
        "A substitution swaps one DNA letter for another. Deletions remove letters and insertions add "
        "them. I counted replacements involving several letters as complex changes.",
    )
    first = int(types.iloc[0])
    p.box(L, 638, 3, 70, TEAL)
    p.text(
        L + 14,
        659,
        f"{first / n:.1%} of the records showed a {label(types.index[0]).lower()}.",
        15.8,
        "Display",
        TEAL,
        max_width=R - L - 14,
    )
    p.paragraph(
        681,
        "Each record describes a distinct variant. Many people can carry the same variant, so these "
        "counts cannot tell us how common it is in the population.",
        x=L + 14,
        width=R - L - 16,
    )
    p.text(
        L,
        727,
        (
            "ClinVar data processed"
            if source["downloaded"] == "unknown"
            else "ClinVar data downloaded"
        )
        + when
        + ".",
        9.2,
        "Sans",
        MUTED,
    )
    p.finish(
        [
            ("MedlinePlus Genetics on TP53", GENE),
            ("DNA and its bases", BASES),
            ("ClinVar data", DATA),
        ]
    )


def example_page(p, df, reference):
    p.page(2, "A closer look", "One position can have several variants")
    sites = positions(df)
    peak = sites.loc[sites.Records.idxmax()]
    multiple = int((sites.Records > 1).sum())
    p.paragraph(
        121,
        f"I counted {len(df):,} records at {len(sites):,} positions on chromosome 17. "
        f"At {multiple:,} of those positions, I found more than one record. "
        "The height of each line shows how many reported changes start at that spot.",
    )
    p.figure(189, 2, "Records at each position", len(df))
    p.text(L, 222, "Records", 9.5, "Bold", MUTED)
    p.location_plot(sites, 245, 364)
    p.paragraph(
        428,
        f"Position {peak.Position:,} had the highest count, with {peak.Records:,} records. "
        "If I had counted each position just once, I would have missed some of the differences "
        "between variants.",
    )
    example = df.loc[
        (df.VariationID == "12356")
        & (df.Position == 7674220)
        & (df.Reference == "C")
        & (df.Alternate == "T")
    ]
    if example.empty:
        example = df.loc[df.VariantType == "SNV"]
    sources = [("Chromosome 17 reference sequence", REF)]
    if not example.empty:
        row = example.iloc[0]
        vid, pos = row.VariationID, int(row.Position)
        offset = pos - OFFSET
        seq = reference[offset - 4 : offset + 5]
        alternate = seq[:4] + row.Alternate + seq[5:]
        p.section(490, f"ClinVar record {vid} at position {pos:,}")
        names = {"A": "adenine", "T": "thymine", "G": "guanine", "C": "cytosine"}
        p.paragraph(
            513,
            "The four letters in DNA stand for adenine (A), cytosine (C), guanine (G) and thymine (T). "
            f"At this position, the reference has {names[row.Reference]} ({row.Reference}). "
            f"Record {vid} has {names[row.Alternate]} ({row.Alternate}) instead. "
            "Only the middle letter changes, so I counted this as a single-letter substitution.",
        )
        p.sequence(566, seq, alternate, vid)
        if (vid, pos, row.Reference, row.Alternate) == ("12356", 7674220, "C", "T"):
            p.paragraph(
                680,
                "Proteins are chains of building blocks called amino acids. According to ClinVar, this "
                "one change in DNA replaces the amino acid arginine with glutamine at position 248 in p53. "
                "Here, 248 counts amino acids in the protein and 7,674,220 counts letters on the chromosome.",
            )
        else:
            p.paragraph(
                677,
                "This change is a single nucleotide variant because only one DNA letter differs. "
                "The sequence comparison shows where the change occurs. Its medical meaning requires separate evidence.",
            )
        sources.append((f"ClinVar record {vid}", RECORD + vid + "/"))
    else:
        row = df.iloc[0]
        p.section(502, f"ClinVar record {row.VariationID}")
        p.paragraph(
            529,
            f"At position {row.Position:,}, I compared a reference sequence of {len(row.Reference):,} "
            f"letters with a reported sequence of {len(row.Alternate):,} letters. "
            f"I counted this change in the {label(row.VariantType).lower()} group. "
            "The starting position is only part of the description. The letters tell us what changed.",
        )
        sources.append((f"ClinVar record {row.VariationID}", RECORD + row.VariationID + "/"))
    p.finish(sources)


def evidence_page(p, df):
    p.page(3, "Evidence", "What the labs reported")
    p.paragraph(
        119,
        "Once I knew what changed in the DNA, I looked at how labs interpreted each variant. "
        "I used their classifications for conditions that can run in families. A pathogenic variant "
        "can cause disease. A benign variant does not cause the condition being studied.",
    )
    p.figure(188, 3, "How labs classified the variants", len(df))
    sig = counts(df, "ClinicalSignificance")
    p.bars(218, grouped(df, "ClinicalSignificance"), 19.5, TEAL, split=230)
    uncertain = int(sig.get("Uncertain significance", 0))
    conflict = int(sig.get("Conflicting classifications of pathogenicity", 0))
    p.paragraph(
        405,
        f"For {uncertain:,} records ({uncertain / len(df):.1%}), labs could not tell from the evidence whether the "
        f"variant played a role in disease. In {conflict:,} records, labs reached conflicting conclusions. "
        "I kept these groups separate so I could see how often each situation came up.",
    )
    p.figure(495, 4, "How the records were reviewed", len(df))
    rev = counts(df, "ReviewStatus")
    p.bars(524, grouped(df, "ReviewStatus", 7), 19, BLUE, split=230)
    single = int(rev.get("criteria provided, single submitter", 0))
    expert = int(rev.get("reviewed by expert panel", 0))
    example = df.loc[df.VariationID == "12356"]
    note = "I checked the review process to see who had evaluated each variant and how they reached a decision."
    if (
        len(example)
        and example.iloc[0].ClinicalSignificance == "Pathogenic"
        and example.iloc[0].ReviewStatus == "reviewed by expert panel"
    ):
        note = (
            "Record 12356 from page 2 appears in the pathogenic group in Figure 3 and the expert "
            "panel group in Figure 4. One graph shows the conclusion and the other shows who reviewed it."
        )
    p.paragraph(
        665,
        f"For {single:,} records, one submitter gave the rules it used to classify the change. "
        f"Expert panels reviewed {expert:,} records. " + note,
    )
    p.finish(
        [("MedlinePlus Genetics on variant labels", MEANING), ("ClinVar review levels", REVIEW)]
    )


def predictions_page(p, df):
    p.page(4, "Discussion", "What could change in the protein?")
    terms = counts(df, "Consequence")
    n = int(terms.sum())
    if n:
        sample_note = "The other records have no prediction in this analysis."
        if (
            df.VariationID.eq("12356").any()
            and not df.loc[df.VariationID == "12356", "Consequence"].iloc[0]
        ):
            sample_note = (
                "Record 12356 was outside this sample. The protein change on page 2 came "
                "from ClinVar’s description of that record."
            )
        p.paragraph(
            121,
            f"I used Ensembl’s Variant Effect Predictor to estimate how {n:,} of the {len(df):,} variants "
            "might affect the instructions for making p53. " + sample_note,
        )
        p.figure(192, 5, "Predicted effects of TP53 variants", n)
        p.bars(226, grouped(df, "Consequence"), 23, RUST, split=216, pct=True)
        miss = df.loc[df.Consequence == "missense_variant"]
        both = int(
            df.Consequence.str.split("&")
            .map(lambda t: "missense_variant" in t and len(t) > 1)
            .sum()
        )
        p.paragraph(
            377,
            "A missense change replaces one amino acid in the protein. A synonymous change leaves "
            "the amino acid the same. A frameshift changes how a cell groups DNA letters into sets "
            "of three. An intron is a section the cell normally removes from the gene’s message. "
            "An early stop can shorten the protein.",
        )
        extra = int(
            sum(
                value
                for category, value in grouped(df, "Consequence").items()
                if "missense_variant" in category.split("&") and "&" in category
            )
        )
        placement = (
            f"I included those {both:,} in the “Other” bar to avoid counting them twice. "
            if both and not extra
            else "I counted each combination once. "
        )
        p.paragraph(
            465,
            f"I counted {len(miss):,} records with just a missense prediction. Another {both:,} had a "
            f"missense prediction and a second effect. "
            + placement
            + f"In total, {len(miss) + both:,} records had a missense prediction.",
        )
        p.section(540, "Does a change in the protein always mean disease?")
        benign = int(miss.ClinicalSignificance.eq("Benign").sum())
        pathogenic = int(miss.ClinicalSignificance.eq("Pathogenic").sum())
        uncertain = int(miss.ClinicalSignificance.eq("Uncertain significance").sum())
        p.paragraph(
            564,
            f"Of the {len(miss):,} records labeled only missense, ClinVar listed {benign:,} as benign, "
            f"{pathogenic:,} as pathogenic and {uncertain:,} as uncertain, among other classifications. "
            "A prediction can tell us what might change in a protein. It takes more evidence to tell "
            "whether that change can cause disease.",
        )
    else:
        p.paragraph(
            130,
            "This dataset has no predictions from Ensembl’s Variant Effect Predictor. "
            "I left out the graph of predicted effects. A blank prediction field gives no information about whether a variant affects the protein.",
        )
        p.section(230, "What a prediction could show")
        p.paragraph(
            256,
            "One change can replace an amino acid in a protein. Another can leave the amino acid "
            "unchanged. The letters in a record help describe the change. More evidence is needed "
            "to connect it to a health condition.",
        )
    types = counts(df, "VariantType")
    p.box(L, 632, R - L, 0.9, RULE)
    p.section(660, "Conclusion")
    lead = "Single-letter substitutions" if types.index[0] == "SNV" else label(types.index[0]) + "s"
    p.paragraph(
        683,
        f"{lead} made up {types.iloc[0] / len(df):.1%} of the records I studied. "
        "These data describe changes that labs chose to report. They cannot tell me how often "
        "the changes occur in the general population or predict one person’s cancer risk.",
    )
    p.finish(
        [
            ("Ensembl prediction tool", TOOL),
            ("Definitions of predicted effects", EFFECTS),
            ("ClinVar", DATA),
        ]
    )


def pdf_report(df, qc, path, reference):
    paper = Paper(path)
    overview(paper, df, qc)
    example_page(paper, df, reference)
    evidence_page(paper, df)
    predictions_page(paper, df)
    paper.c.save()
