"""Audit two pipeline runs by ClinVar Variation ID."""

import argparse
import json
from pathlib import Path

import pandas as pd

from .data_loader import write_json

FIELDS = [
    "Position",
    "Reference",
    "Alternate",
    "VariantType",
    "ClinicalSignificance",
    "ReviewStatus",
]


def load(root):
    frame = pd.read_csv(root / "data/processed/tp53_variants.csv", dtype=str, keep_default_na=False)
    source = json.loads((root / "results/qc.json").read_text())["source"]
    if not frame.Assembly.eq("GRCh38").all() or not frame.Chromosome.eq("17").all():
        raise ValueError("Both runs must be GRCh38 chromosome 17")
    return frame.set_index("VariationID", verify_integrity=True), source


def compare(first, second):
    a, src_a = load(first)
    b, src_b = load(second)
    common = a.index.intersection(b.index)
    if not len(common):
        raise ValueError("No shared Variation IDs")
    diff = a.loc[common, FIELDS] != b.loc[common, FIELDS]
    return {
        "first": {"format": src_a["format"], "sha256": src_a["source_sha256"], "retained": len(a)},
        "second": {"format": src_b["format"], "sha256": src_b["source_sha256"], "retained": len(b)},
        "shared": len(common),
        "only_first": a.index.difference(b.index).tolist(),
        "only_second": b.index.difference(a.index).tolist(),
        "mismatches": {k: int(v) for k, v in diff.sum().items()},
        "discordant_ids": common[diff.any(axis=1)].tolist(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("first", type=Path)
    parser.add_argument("second", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = compare(args.first, args.second)
    write_json(args.output, result)
    print(f"{result['shared']:,} shared IDs, {len(result['discordant_ids']):,} discordant")
