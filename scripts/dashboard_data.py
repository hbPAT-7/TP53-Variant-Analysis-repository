"""Read saved TP53 results without changing the underlying run."""

import pandas as pd


REQUIRED_COLUMNS = {
    "VariationID", "Gene", "Assembly", "Chromosome", "Position",
    "Reference", "Alternate", "VariantType", "ClinicalSignificance",
    "ReviewStatus", "dbSNP", "Consequence", "HGVSc", "HGVSp", "AnnotationStatus",
}


def read_variants(path):
    """Return one row per ClinVar ID and the number of exact copies ignored."""
    try:
        frame = pd.read_csv(path, dtype=str, keep_default_na=False)
    except pd.errors.EmptyDataError:
        raise ValueError("The variants CSV is empty.") from None
    except (OSError, UnicodeError, pd.errors.ParserError):
        raise ValueError("Could not read the variants CSV. Check the file and its format.") from None

    missing = REQUIRED_COLUMNS.difference(frame.columns)
    if missing:
        raise ValueError("The variants CSV needs these columns: " + ", ".join(sorted(missing)))
    if frame.empty:
        raise ValueError("The variants CSV has column headings but no records.")
    if not frame.VariationID.str.fullmatch(r"[1-9][0-9]*").all():
        raise ValueError("Each record needs a positive numeric ClinVar ID in VariationID.")

    # All coordinates and chart captions refer to this single reference context.
    for column, expected in (("Assembly", "GRCh38"), ("Chromosome", "17"), ("Gene", "TP53")):
        wrong = frame[column].ne(expected)
        if wrong.any():
            record = frame.loc[wrong, "VariationID"].iloc[0]
            raise ValueError(
                f"ClinVar ID {record} has an unexpected {column} value. "
                f"This dashboard requires {expected} in every row of that column."
            )

    # Two genuine variants can share a position or rs ID. Only collapse identical rows.
    rows = frame.drop_duplicates()
    conflicts = rows.VariationID.duplicated(keep=False)
    if conflicts.any():
        example = rows.loc[conflicts, "VariationID"].iloc[0]
        raise ValueError(f"Conflicting rows share ClinVar ID {example}.")
    return rows, len(frame) - len(rows)
