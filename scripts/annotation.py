"""Ensembl VEP with auditable, order-independent allele joins and offline replay."""

import hashlib
import json
import time
from collections import Counter

import pandas as pd

from .data_loader import session, today, write_json

SERVER = "https://rest.ensembl.org"
ENDPOINT = SERVER + "/vep/homo_sapiens/region?mane=1;canonical=1;hgvs=1"
GENE = "ENSG00000141510"
FIELDS = (
    "gene_id",
    "gene_symbol",
    "transcript_id",
    "mane_select",
    "consequence_terms",
    "hgvsc",
    "hgvsp",
    "variant_allele",
    "impact",
)
COLUMNS = ["AlleleKey", "Consequence", "Transcript", "MANE", "HGVSc", "HGVSp", "Impact"]


def inputs(df, count):
    if count < 0:
        raise ValueError("VEP count must be nonnegative")
    # Stable pseudo-random order independent of ClinVar row order.
    eligible = df[(df.Reference.str.len() <= 100) & (df.Alternate.str.len() <= 100)]
    keys = sorted(set(eligible.AlleleKey), key=lambda s: hashlib.sha256(s.encode()).digest())
    result = {}
    for key in keys[:count]:
        chrom, pos, ref, alt = key.split(":")
        result[f"{chrom} {pos} . {ref} {alt} . . ."] = key
    return result


def compact(record):
    result = {
        k: record[k]
        for k in ("input", "assembly_name", "seq_region_name", "start", "end", "allele_string")
    }
    result["transcripts"] = [
        {k: t.get(k) for k in FIELDS}
        for t in record.get("transcript_consequences", [])
        if t.get("gene_id") == GENE and t.get("mane_select")
    ]
    return result


def fetch(df, count, path):
    selected = list(inputs(df, count))
    data = dict(endpoint=ENDPOINT, date=today(), releases=[], count=count, records=[])
    if selected:
        with session() as s:
            s.headers["Accept"] = "application/json"
            info = s.get(SERVER + "/info/data?content-type=application/json", timeout=45)
            info.raise_for_status()
            data["releases"] = info.json()["releases"]
            for i in range(0, len(selected), 25):
                batch = selected[i : i + 25]
                print(f"VEP alleles {i + 1}-{i + len(batch)} of {len(selected)}", flush=True)
                response = s.post(ENDPOINT, json={"variants": batch}, timeout=(15, 120))
                response.raise_for_status()
                data["records"].extend(compact(r) for r in response.json())
                time.sleep(0.4)
    # Validate before saving. Never convert an HTTP error into a prediction.
    annotate(df, data)
    write_json(path, data)


def annotate(df, data):
    expected = inputs(df, data["count"])
    rows, seen = [], set()
    for item in data["records"]:
        line = " ".join(item["input"].split())
        if line not in expected or line in seen:
            raise ValueError("Unknown or duplicate VEP input")
        seen.add(line)
        if item["assembly_name"] != "GRCh38" or str(item["seq_region_name"]) != "17":
            raise ValueError("VEP assembly or chromosome mismatch")
        _, p, _, ref, alt, *_ = line.split()
        pos = int(p)
        # VEP omits the shared padding base of an indel.
        if len(ref) != len(alt) and ref[0] == alt[0]:
            ref, alt, pos = ref[1:], alt[1:], pos + 1
        if (item["start"], item["end"], item["allele_string"]) != (
            pos,
            pos + len(ref) - 1,
            f"{ref or '-'}/{alt or '-'}",
        ):
            raise ValueError(f"Inconsistent VEP alleles at {line}")
        hits = item["transcripts"]
        if not hits:
            continue
        t = hits[0]
        if (
            len(hits) != 1
            or t["gene_id"] != GENE
            or t["gene_symbol"] != "TP53"
            or not t["mane_select"]
            or not t["transcript_id"]
            or not t["consequence_terms"]
            or t["variant_allele"] != (alt or "-")
        ):
            raise ValueError(f"Inconsistent MANE transcript at {line}")
        rows.append(
            [
                expected[line],
                "&".join(sorted(set(t["consequence_terms"]))),
                t["transcript_id"],
                t["mane_select"],
                t["hgvsc"],
                t["hgvsp"],
                t["impact"],
            ]
        )
    if len(seen) != len(expected):
        raise ValueError("Incomplete VEP response. Retry with the same input.")
    predictions = pd.DataFrame(rows, columns=COLUMNS)
    merged = df.merge(predictions, how="left", on="AlleleKey", validate="many_to_one").fillna("")
    merged["AnnotationStatus"] = "Not sampled"
    merged.loc[
        (merged.Reference.str.len() > 100) | (merged.Alternate.str.len() > 100), "AnnotationStatus"
    ] = "Over length limit"
    merged.loc[merged.AlleleKey.isin(expected.values()), "AnnotationStatus"] = "No MANE match"
    merged.loc[merged.Consequence.ne(""), "AnnotationStatus"] = "Annotated"
    meta = {k: v for k, v in data.items() if k != "records"}
    meta.update(
        requested_alleles=len(expected),
        matched_alleles=len(rows),
        status=dict(Counter(merged.AnnotationStatus)),
    )
    return merged.drop(columns="AlleleKey"), meta


def replay_annotations(frame, snapshot):
    return annotate(frame, json.loads((snapshot / "vep.json").read_text()))
