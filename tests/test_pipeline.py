import gzip
import json
import shutil
from pathlib import Path

import pandas as pd
import pytest

from scripts.annotation import annotate, inputs
from scripts.data_loader import project, replay
from scripts.pipeline import BUNDLED, ROOT, run
from scripts.preprocessing import clean
from scripts.statistics import summarize
from scripts.variant_classifier import classify_variant, normalize

VCF = Path(__file__).parent / "fixtures/clinvar.vcf"


@pytest.fixture(scope="module")
def snapshot():
    return replay(BUNDLED)


@pytest.mark.parametrize(
    "ref,alt,expected",
    [
        ("C", "a", "SNV"),
        ("AC", "AG", "SNV"),
        ("A", "AC", "Insertion"),
        ("CT", "C", "Deletion"),
        ("TG", "ACA", "Complex"),
        ("TC", "GA", "Complex"),
        ("na", "na", "Missing"),
        ("C", ".", "Missing"),
        (None, "T", "Missing"),
        ("C", "A,G", "Multiallelic"),
        ("A", "<DUP>", "Symbolic"),
        ("T", "*", "Symbolic"),
        ("A", "N", "Ambiguous"),
        ("A", "A", "Unchanged"),
        ("A", "A[17:4[", "Symbolic"),
    ],
)
def test_classification(ref, alt, expected):
    assert classify_variant(ref, alt) == expected


def test_repeat_alignment_and_minimality():
    assert normalize(4, "A", "AA", "CAAAT", 1) == (1, "C", "CA")
    assert normalize(3, "AA", "A", "CAAAT", 1) == (1, "CA", "C")
    assert normalize(1, "CAT", "CGT", "CAT", 1) == (2, "A", "G")
    with pytest.raises(ValueError, match="mismatch"):
        normalize(2, "T", "C", "GGA", 1)


def test_vcf_includes_only_exact_gene(snapshot):
    d, meta = project(VCF)
    assert len(d) == 3 and meta["source_rows"] == 4
    good, bad, qc = clean(d, snapshot[1])
    assert good.VariationID.tolist() == ["12356"]
    assert good.dbSNP.tolist() == ["rs11540652"]
    assert good.ReviewStatus.tolist() == ["reviewed by expert panel"]
    assert set(bad.Reason) == {"Multiallelic allele", "Symbolic allele"}
    assert qc["missing"]["ClinicalSignificance"] == 2


@pytest.mark.parametrize(
    "header", ["##reference=GRCh37", "", "##reference=GRCh38\n##assembly=GRCh37"]
)
def test_vcf_build_required(header, tmp_path):
    f = tmp_path / "wrong.vcf"
    f.write_text(VCF.read_text().replace("##reference=GRCh38", header))
    with pytest.raises(ValueError, match="GRCh38"):
        project(f)


def test_gzip_summary_header_and_assembly(tmp_path, snapshot):
    f = tmp_path / "summary.txt.gz"
    first = snapshot[0].iloc[:1]
    pd.concat([first, first.assign(Assembly="GRCh37"), first.assign(GeneSymbol="TP53-AS1")]).to_csv(
        f, sep="\t", index=False
    )
    d, meta = project(f)
    assert len(d) == 1
    assert meta["tp53_by_assembly"] == {"GRCh37": 1, "GRCh38": 1}
    with gzip.open(f, "wt") as handle:
        handle.write("GeneSymbol\tStart\nTP53\t1\n")
    with pytest.raises(ValueError, match="Missing ClinVar columns"):
        project(f)


def test_reference_accession_duplicates_and_missing(snapshot):
    d = project(VCF)[0].iloc[:1]
    mixed = pd.concat(
        [
            d,
            d,
            d.assign(ReferenceAlleleVCF="A"),
            d.assign(Assembly="GRCh37"),
            d.assign(ChromosomeAccession="NC_000017.10"),
        ]
    )
    rows, bad, qc = clean(mixed, snapshot[1])
    assert len(rows) == 1 and qc["duplicate_source_ids"] == 4
    assert set(bad.Reason) == {
        "Duplicate Variation ID",
        "Reference mismatch",
        "Wrong assembly",
        "Wrong chromosome accession",
    }


def test_vep_uses_echoed_allele_and_checks_response(snapshot):
    frame = clean(*snapshot[:2])[0]
    cache = json.loads((BUNDLED / "vep.json").read_text())
    assert inputs(frame, 250) == inputs(frame.iloc[::-1], 250)
    first, meta = annotate(frame, cache)
    cache["records"].reverse()
    pd.testing.assert_frame_equal(first, annotate(frame, cache)[0])
    assert meta["matched_alleles"] == 250
    for field, value in (
        ("input", "bad"),
        ("assembly_name", "GRCh37"),
        ("allele_string", "N/N"),
        ("start", 1),
    ):
        record = cache["records"][0]
        old, record[field] = record[field], value
        with pytest.raises(ValueError):
            annotate(frame, cache)
        record[field] = old
    cache["records"].pop()
    with pytest.raises(ValueError, match="Incomplete"):
        annotate(frame, cache)


def test_empty_annotation_is_explicit(snapshot):
    frame = clean(*snapshot[:2])[0].head(1)
    data, stats = annotate(frame, {"count": 0, "records": []})
    assert data.Consequence.tolist() == [""]
    assert stats["matched_alleles"] == 0
    assert "Consequence" not in summarize(data).Dimension.tolist()


def test_replay_detects_corrupted_snapshot(tmp_path):
    cache = tmp_path / "cache"
    shutil.copytree(BUNDLED, cache)
    (cache / "vep.json").write_text("{}")
    with pytest.raises(ValueError, match="integrity"):
        run(tmp_path, snapshot=cache)


def test_offline_end_to_end(tmp_path, monkeypatch):
    def reject(*args, **kwargs):
        raise AssertionError("Unexpected network access")

    monkeypatch.setattr("requests.sessions.Session.request", reject)
    data, qc = run(tmp_path)
    assert len(data) == 3942 and data.VariationID.is_unique
    assert set(data.Assembly) == {"GRCh38"}
    assert qc["input_rows"] == len(data) + sum(qc["excluded"].values())
    assert len(list((tmp_path / "results/figures").glob("*.png"))) == 5
    assert (tmp_path / "report/final_report.pdf").read_bytes().startswith(b"%PDF")
    for file in (
        "results/summary.csv",
        "data/processed/tp53_variants.csv",
        "results/positions.csv",
        "data/processed/excluded.csv",
    ):
        assert (tmp_path / file).read_bytes() == (ROOT / file).read_bytes()
    totals = summarize(data).groupby("Dimension").Records.sum()
    assert totals["VariantType"] == 3942 and totals["Consequence"] == 250


def test_local_input_and_replay(tmp_path):
    data, qc = run(tmp_path, source=VCF)
    assert len(data) == 1 and not qc["vep"]["requested_alleles"]
    actual, _ = run(tmp_path / "second", snapshot=tmp_path / "data/snapshot")
    pd.testing.assert_frame_equal(data, actual)


def test_report_categories_and_example(snapshot):
    from scripts.data_loader import OFFSET
    from scripts.labels import grouped

    df = pd.read_csv(ROOT / "data/processed/tp53_variants.csv", dtype=str, keep_default_na=False)
    for field in ("VariantType", "ClinicalSignificance", "ReviewStatus", "Consequence"):
        assert grouped(df, field).sum() == (250 if field == "Consequence" else len(df))
    assert grouped(df, "Consequence").tolist() == [87, 38, 31, 27, 9, 58]
    example = df.loc[df.VariationID == "12356"].iloc[0]
    assert (example.Position, example.Reference, example.Alternate) == ("7674220", "C", "T")
    assert example.AnnotationStatus == "Not sampled"
    k = int(example.Position) - OFFSET
    assert snapshot[1][k - 4 : k + 5] == "CCTCCGGTT"
