"""Readable display names shared by the report, figures and dashboard."""

from .statistics import counts

TITLES = {
    "VariantType": "Types of DNA changes",
    "Position": "Records at each position on chromosome 17",
    "ClinicalSignificance": "How labs classified the variants",
    "ReviewStatus": "How the records were reviewed",
    "Consequence": "Predicted effects of TP53 variants",
}
SHORT = {
    "criteria provided, single submitter": "One submitter gave criteria",
    "criteria provided, multiple submitters, no conflicts": "Several submitters agreed",
    "criteria provided, conflicting classifications": "Submitters disagreed",
    "no assertion criteria provided": "No criteria provided",
    "no classification provided": "No classification",
    "reviewed by expert panel": "Expert panel",
    "Conflicting classifications of pathogenicity": "Conflicting classifications",
    "Pathogenic/Likely pathogenic/Pathogenic, low penetrance": "Pathogenic / likely / low penetrance",
    "SNV": "Single-letter substitution",
    "Complex": "Complex replacement",
    "missense_variant": "Missense only",
    "synonymous_variant": "Synonymous only",
    "frameshift_variant": "Frameshift only",
    "intron_variant": "Intron only",
    "stop_gained": "Early stop only",
}


def label(value):
    value = SHORT.get(value, value)
    return value.replace("_variant", "").replace("_", " ").replace("&", " + ")


def grouped(df, field, limit=None):
    if limit is None:
        limit = 6 if field == "Consequence" else 9
    vals = counts(df, field)
    if len(vals) > limit:
        rest = vals.iloc[limit - 1 :]
        vals = vals.iloc[: limit - 1].copy()
        vals.loc[f"Other ({len(rest)} groups)"] = rest.sum()
    return vals
