"""Stream public ClinVar rows and preserve a compact, replayable projection."""

import csv
import gzip
import hashlib
import json
import re
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
import requests
from Bio import SeqIO
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

SUMMARY = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz"
REFSEQ = "NC_000017.11"
OFFSET, END = 7_570_000, 7_700_000
FASTA = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore"
    f"&id={REFSEQ}&seq_start={OFFSET}&seq_stop={END}&rettype=fasta&retmode=text"
)
COLUMNS = [
    "VariationID",
    "GeneSymbol",
    "Assembly",
    "Chromosome",
    "PositionVCF",
    "ReferenceAlleleVCF",
    "AlternateAlleleVCF",
    "ClinicalSignificance",
    "ReviewStatus",
    "RS# (dbSNP)",
    "ChromosomeAccession",
    "Type",
]
REQUIRED = COLUMNS[:9]


def today():
    return datetime.now(timezone.utc).date().isoformat()


def session():
    s = requests.Session()
    s.headers["User-Agent"] = "TP53-Variant-Analysis/1.0 (public genomic research)"
    retry = Retry(
        total=3,
        backoff_factor=1,
        status_forcelist=[429, 500, 502, 503, 504],
        allowed_methods=["GET", "POST"],
        respect_retry_after_header=True,
    )
    s.mount("https://", HTTPAdapter(max_retries=retry))
    return s


def digest(path, algorithm="sha256"):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f, algorithm).hexdigest()


def write_json(path, data):
    Path(path).write_text(json.dumps(data, indent=2, sort_keys=True) + "\n", encoding="utf8")


def download(raw):
    """Check NCBI's file integrity marker before replacing an existing download."""
    raw.mkdir(parents=True, exist_ok=True)
    target = raw / "variant_summary.txt.gz"
    part = raw / "summary.part"
    with session() as s:
        check = s.get(SUMMARY + ".md5", timeout=45)
        check.raise_for_status()
        md5 = check.text.split()[0].lower()
        with s.get(SUMMARY, stream=True, timeout=(15, 180)) as response:
            response.raise_for_status()
            with part.open("wb") as out:
                for block in response.iter_content(1024 * 1024):
                    out.write(block)
            modified = response.headers.get("Last-Modified", "unknown")
        if digest(part, "md5") != md5:
            part.unlink()
            raise ValueError("NCBI checksum mismatch. Retry the download later.")
        part.replace(target)
        response = s.get(FASTA, timeout=90)
        response.raise_for_status()
        ref = raw / "chr17.fasta"
        ref.write_bytes(response.content)
        read_reference(ref)
    return (
        target,
        ref,
        dict(
            source=SUMMARY,
            downloaded=today(),
            last_modified=modified,
            ncbi_md5=md5,
            reference_url=FASTA,
        ),
    )


def read_reference(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt") as handle:
        record = SeqIO.read(handle, "fasta")
    if record.id != f"{REFSEQ}:{OFFSET}-{END}" or len(record.seq) != END - OFFSET + 1:
        raise ValueError("Wrong reference accession, interval or sequence length")
    return str(record.seq).upper()


def _summary_rows(path, qc):
    # The national table expands to several GB. Split the full row only for hits.
    with (gzip.open if path.suffix == ".gz" else open)(path, "rb") as f:
        header = f.readline().decode("utf-8-sig").rstrip("\r\n").split("\t")
        missing = set(REQUIRED) - set(header)
        if missing:
            raise ValueError(f"Missing ClinVar columns: {sorted(missing)}")
        indices = {name: header.index(name) for name in COLUMNS if name in header}
        if len(header) != len(set(header)):
            raise ValueError("Duplicate source columns")
        qc["source_columns"] = header
        for i, line in enumerate(f, 2):
            qc["source_rows"] += 1
            if b"TP53" not in line:
                continue
            row = line.decode("utf8").rstrip("\r\n").split("\t")
            if len(row) != len(header):
                raise ValueError(f"Malformed candidate on line {i}")
            if row[indices["GeneSymbol"]] == "TP53":
                yield {k: row[j] for k, j in indices.items()}


def _vcf_rows(path, qc):
    """Read a ClinVar VCF. Never infer the build from a filename."""
    from cyvcf2 import VCF

    reader = VCF(str(path))
    try:
        header = reader.raw_header
        references = re.findall(r"^##(?:reference|assembly)=(.*)$", header, re.M)
        if (
            not references
            or not all(re.search(r"\b(?:GRCh38|hg38)\b", v, re.I) for v in references)
            or re.search(r"GRCh37|hg19", header, re.I)
        ):
            raise ValueError("ClinVar VCF needs an unambiguous GRCh38 reference header")
        qc["vcf_reference"] = references
        for v in reader:
            qc["source_rows"] += 1
            if str(v.INFO.get("GENEINFO") or "").split(":")[0] != "TP53" or "|" in str(
                v.INFO.get("GENEINFO")
            ):
                continue

            def field(key, record=v):
                return str(record.INFO.get(key) or "").replace("_", " ")

            yield dict(
                zip(
                    COLUMNS,
                    [
                        v.ID or "",
                        "TP53",
                        "GRCh38",
                        v.CHROM.removeprefix("chr"),
                        str(v.POS),
                        v.REF or "",
                        ",".join(v.ALT),
                        field("CLNSIG"),
                        field("CLNREVSTAT"),
                        field("RS"),
                        "",
                        field("CLNVC"),
                    ],
                    strict=True,
                )
            )
    finally:
        reader.close()


def project(path):
    qc = {"source_rows": 0}
    vcf = path.name.lower().endswith((".vcf", ".vcf.gz", ".vcf.bgz"))
    iterator = _vcf_rows if vcf else _summary_rows
    records = list(iterator(path, qc))
    qc["tp53_by_assembly"] = dict(Counter(row["Assembly"] for row in records))
    qc["format"] = "ClinVar VCF" if vcf else "ClinVar variant summary"
    qc["source_sha256"] = digest(path)
    frame = pd.DataFrame(records, columns=COLUMNS).fillna("")
    frame = frame.loc[frame.Assembly == "GRCh38"].reset_index(drop=True)
    if frame.empty:
        raise ValueError("No exact TP53 records on GRCh38")
    return frame, qc


def save_projection(frame, snapshot, reference, meta):
    snapshot.mkdir(parents=True, exist_ok=True)
    with gzip.GzipFile(snapshot / "tp53.tsv.gz", "wb", mtime=0) as f:
        f.write(frame.to_csv(index=False, sep="\t", quoting=csv.QUOTE_NONE).encode())
    with gzip.GzipFile(snapshot / "refseq.fasta.gz", "wb", mtime=0) as f:
        f.write((f">{REFSEQ}:{OFFSET}-{END}\n" + reference + "\n").encode())
    meta["projected_rows"] = len(frame)
    meta["projection_sha256"] = digest(snapshot / "tp53.tsv.gz")
    meta["reference_sha256"] = digest(snapshot / "refseq.fasta.gz")
    write_json(snapshot / "source.json", meta)


def replay(snapshot):
    meta = json.loads((snapshot / "source.json").read_text())
    for key, name in [("projection", "tp53.tsv.gz"), ("reference", "refseq.fasta.gz")]:
        if digest(snapshot / name) != meta[key + "_sha256"]:
            raise ValueError(f"Snapshot integrity check failed for {name}")
    frame = pd.read_table(snapshot / "tp53.tsv.gz", dtype=str, keep_default_na=False)
    if len(frame) != meta["projected_rows"]:
        raise ValueError("Snapshot size differs from source manifest")
    return frame, read_reference(snapshot / "refseq.fasta.gz"), meta
