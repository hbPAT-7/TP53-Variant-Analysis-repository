"""Keep explicit exclusion reasons and separate ClinVar and allele-level identities."""

import re
from collections import Counter

import pandas as pd

from .data_loader import REFSEQ
from .variant_classifier import classify_variant, missing, normalize

# Ensembl GRCh38 ENSG00000141510.21, inclusive genomic bounds.
LOCUS = (7_661_779, 7_687_546)
LABEL = "Unreported"


def clean(frame, reference):
    qc = dict(
        input_rows=len(frame), missing={k: int(v.map(missing).sum()) for k, v in frame.items()}
    )
    keep, rejected = [], []
    seen, normalized = set(), 0
    for r in frame.to_dict("records"):
        vid = r["VariationID"]
        pos = r["PositionVCF"]
        ref, alt = (r[f"{k}AlleleVCF"].strip().upper() for k in ("Reference", "Alternate"))
        kind = classify_variant(ref, alt)
        reason = None
        if r["Assembly"] != "GRCh38":
            reason = "Wrong assembly"
        elif r["GeneSymbol"] != "TP53" or r["Chromosome"] != "17":
            reason = "Wrong gene or chromosome"
        elif r["ChromosomeAccession"] not in ("", REFSEQ):
            reason = "Wrong chromosome accession"
        elif not vid.isdigit() or int(vid) < 1:
            reason = "Missing or invalid Variation ID"
        elif kind not in {"SNV", "Deletion", "Insertion", "Complex"}:
            reason = kind + " allele"
        elif not pos.isdigit() or int(pos) < 1:
            reason = "Invalid VCF position"
        else:
            original = (int(pos), ref, alt)
            try:
                p, ref, alt = normalize(*original, reference)
            except ValueError as err:
                reason = str(err)
            else:
                if not LOCUS[0] <= p <= LOCUS[1]:
                    reason = "Outside TP53 interval"
                elif vid in seen:
                    reason = "Duplicate Variation ID"
                else:
                    normalized += int((p, ref, alt) != original)
        if reason:
            rejected.append(
                dict(VariationID=vid, SourcePosition=pos, SourceType=r["Type"], Reason=reason)
            )
            continue
        seen.add(vid)
        rs = r["RS# (dbSNP)"].removeprefix("rs")
        significance, review = r["ClinicalSignificance"], r["ReviewStatus"]
        keep.append(
            dict(
                VariationID=vid,
                Gene="TP53",
                Assembly="GRCh38",
                Chromosome="17",
                Position=p,
                Reference=ref,
                Alternate=alt,
                VariantType=kind,
                ClinicalSignificance=LABEL if missing(significance) else significance,
                ReviewStatus=LABEL if missing(review) else review,
                dbSNP="rs" + rs if re.fullmatch("[1-9][0-9]*", rs) else "",
                AlleleKey=f"17:{p}:{ref}:{alt}",
            )
        )
    if not keep:
        raise ValueError("No usable TP53 variants after quality control")
    df = (
        pd.DataFrame(keep)
        .sort_values(["Position", "AlleleKey", "VariationID"])
        .reset_index(drop=True)
    )
    exclude = pd.DataFrame(
        rejected, columns=["VariationID", "SourcePosition", "SourceType", "Reason"]
    )
    qc.update(
        excluded=dict(Counter(exclude.Reason)),
        retained=len(df),
        normalized=normalized,
        unique_alleles=df.AlleleKey.nunique(),
        duplicate_allele_rows=int(df.AlleleKey.duplicated().sum()),
        duplicate_source_ids=int(frame.VariationID.duplicated().sum()),
    )
    return df, exclude, qc
