"""Allele validation, minimal representation and repeat-aware left alignment."""

import re

from .data_loader import OFFSET


def missing(value):
    return value is None or str(value).strip().lower() in {"", "-", ".", "na", "nan", "none", "-1"}


def classify_variant(ref, alt):
    if missing(ref) or missing(alt):
        return "Missing"
    ref, alt = ref.upper(), alt.upper()
    if "," in ref + alt:
        return "Multiallelic"
    if any(c in ref + alt for c in "<>[]*"):
        return "Symbolic"
    if not re.fullmatch("[ACGT]+", ref + alt):
        return "Ambiguous"
    if ref == alt:
        return "Unchanged"
    # Trim shared ends for classification, including the anchor of a VCF indel.
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while ref and alt and ref[0] == alt[0]:
        ref, alt = ref[1:], alt[1:]
    if not ref:
        return "Insertion"
    if not alt:
        return "Deletion"
    if len(ref) == len(alt) == 1:
        return "SNV"
    return "Complex"


def normalize(pos, ref, alt, sequence, offset=OFFSET):
    """Return a minimal, left-aligned VCF tuple for validated nonidentical DNA."""
    if pos < offset or sequence[pos - offset : pos - offset + len(ref)] != ref:
        raise ValueError("Reference mismatch")
    if not ref or not alt or ref == alt:
        raise ValueError("Invalid change")
    while ref[-1] == alt[-1]:
        if min(len(ref), len(alt)) == 1:
            if pos <= offset:
                raise ValueError("Reference flank exhausted")
            pos -= 1
            previous = sequence[pos - offset]
            ref, alt = previous + ref, previous + alt
        ref, alt = ref[:-1], alt[:-1]
    while min(len(ref), len(alt)) > 1 and ref[0] == alt[0]:
        pos += 1
        ref, alt = ref[1:], alt[1:]
    return pos, ref, alt
