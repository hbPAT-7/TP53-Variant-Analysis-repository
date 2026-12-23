import json
import shutil
import sys
from pathlib import Path

import pandas as pd
import pytest
from streamlit.testing.v1 import AppTest

from scripts.dashboard_data import read_variants, search_records
from scripts.preprocessing import LOCUS

ROOT = Path(__file__).parents[1]
VARIANTS = Path("data/processed/tp53_variants.csv")


def open_run(tmp_path, monkeypatch, rows, *, artifacts=None):
    for name in ("results/qc.json", "report/final_report.pdf"):
        destination = tmp_path / name
        destination.parent.mkdir(parents=True, exist_ok=True)
        if artifacts is not None and name in artifacts:
            if artifacts[name] is not None:
                destination.write_bytes(artifacts[name])
        else:
            shutil.copyfile(ROOT / name, destination)
    (tmp_path / VARIANTS).parent.mkdir(parents=True)
    if isinstance(rows, str):
        (tmp_path / VARIANTS).write_text(rows, encoding="utf-8")
    else:
        rows.to_csv(tmp_path / VARIANTS, index=False)
    monkeypatch.setattr(sys, "argv", ["dashboard.py", "--run-dir", str(tmp_path)])
    return AppTest.from_file(str(ROOT / "dashboard.py"), default_timeout=20).run()


@pytest.mark.parametrize(
    "contents, message",
    [
        ("", "empty"),
        ((ROOT / VARIANTS).read_text().splitlines()[0], "no records"),
        ('VariationID,Position\n1,"unfinished', "Could not read"),
        ("VariationID,Position\n1,7674220", "VariantType"),
    ],
)
def test_unusable_csv_explains_problem_before_filters(tmp_path, monkeypatch, contents, message):
    app = open_run(tmp_path, monkeypatch, contents)
    assert not app.exception and message in app.error[0].value
    assert not app.metric and not app.multiselect and not app.get("download_button")


def test_missing_identifier_never_becomes_a_clinvar_link(tmp_path, monkeypatch):
    rows = pd.read_csv(ROOT / VARIANTS, dtype=str, keep_default_na=False, nrows=1)
    app = open_run(tmp_path, monkeypatch, rows.assign(VariationID=""))
    assert not app.exception and "VariationID" in app.error[0].value
    assert not app.dataframe


@pytest.mark.parametrize(
    "field, wrong, expected",
    [("Assembly", "GRCh37", "GRCh38"), ("Chromosome", "18", "17"), ("Gene", "TP53-AS1", "TP53")],
)
def test_mixed_reference_data_never_reaches_charts(tmp_path, monkeypatch, field, wrong, expected):
    rows = pd.read_csv(ROOT / VARIANTS, dtype=str, keep_default_na=False, nrows=2)
    rows.loc[1, field] = wrong
    app = open_run(tmp_path, monkeypatch, rows)
    assert not app.exception
    assert all(part in app.error[0].value for part in (field, expected, rows.VariationID.iloc[1]))
    assert not app.metric and not app.dataframe and not app.get("download_button")


@pytest.mark.parametrize("value", ["", "?", "7674220.5", "0", str(LOCUS[0] - 1), str(LOCUS[1] + 1)])
def test_invalid_position_identifies_the_record(tmp_path, monkeypatch, value):
    rows = pd.read_csv(ROOT / VARIANTS, dtype=str, keep_default_na=False, nrows=2)
    rows.loc[1, "Position"] = value
    app = open_run(tmp_path, monkeypatch, rows)
    assert not app.exception
    assert "Position" in app.error[0].value and rows.VariationID.iloc[1] in app.error[0].value
    assert not app.slider and not app.metric


def test_dashboard_accepts_both_ends_of_the_pipeline_interval(tmp_path):
    rows = pd.read_csv(ROOT / VARIANTS, dtype=str, keep_default_na=False, nrows=2)
    path = tmp_path / "edges.csv"
    rows.assign(Position=LOCUS).to_csv(path, index=False)
    frame, ignored = read_variants(path)
    assert frame.Position.tolist() == list(LOCUS)
    assert ignored == 0


@pytest.mark.parametrize("content", [None, b"{", b"[]", b'{"retained": 2}', b"\xff"])
def test_unavailable_quality_summary_keeps_csv_usable(tmp_path, monkeypatch, content):
    rows = pd.read_csv(ROOT / VARIANTS, dtype=str, keep_default_na=False, nrows=2)
    app = open_run(tmp_path, monkeypatch, rows, artifacts={"results/qc.json": content})
    assert not app.exception and "qc.json" in app.warning[0].value
    assert app.metric[0].value == "2"
    assert not app.json and len(app.get("download_button")) == 1
    app.checkbox(key="annotated").check().run()
    assert app.metric[0].value == "1"


def test_local_runs_use_processing_date(tmp_path, monkeypatch):
    rows = pd.read_csv(ROOT / VARIANTS, dtype=str, keep_default_na=False)
    qc = json.loads((ROOT / "results/qc.json").read_text())
    qc["source"] = {"downloaded": "unknown", "processed": "2026-12-20"}
    app = open_run(tmp_path, monkeypatch, rows, artifacts={"results/qc.json": json.dumps(qc).encode()})
    assert not app.exception and not app.warning
    assert any("2026-12-20" in caption.value for caption in app.caption)


@pytest.mark.parametrize("report", [None, b"", b"%PDF-1.4\npartial"])
def test_missing_or_incomplete_pdf_keeps_quality_and_csv(tmp_path, monkeypatch, report):
    rows = pd.read_csv(ROOT / VARIANTS, dtype=str, keep_default_na=False)
    app = open_run(tmp_path, monkeypatch, rows, artifacts={"report/final_report.pdf": report})
    assert not app.exception and app.json
    assert "final_report.pdf" in app.info[0].value
    assert app.metric[0].value == "3,942"
    buttons = app.get("download_button")
    assert len(buttons) == 1 and "CSV" in buttons[0].label


def test_mismatched_summary_is_hidden_but_csv_is_usable(tmp_path, monkeypatch):
    rows = pd.read_csv(ROOT / VARIANTS, dtype=str, keep_default_na=False, nrows=2)
    app = open_run(tmp_path, monkeypatch, rows)
    assert not app.exception
    assert app.metric[0].value == "2"
    assert "2 unique records" in app.warning[0].value
    assert not app.json
    assert len(app.get("download_button")) == 1
    assert len(app.dataframe[-1].value) == 2
    app.checkbox(key="annotated").check().run()
    assert app.metric[0].value == "1"
    assert "2 unique records" in app.warning[0].value


def test_exact_duplicate_is_counted_once_before_filtering(tmp_path, monkeypatch):
    rows = pd.read_csv(ROOT / VARIANTS, dtype=str, keep_default_na=False)
    app = open_run(tmp_path, monkeypatch, pd.concat([rows, rows.iloc[[0]]]))
    assert not app.exception
    assert "duplicate" in app.warning[0].value
    assert app.metric[0].value == "3,942"
    assert app.metric[2].value == "250"
    assert app.dataframe[-1].value.VariationID.is_unique
    assert len(app.get("download_button")) == 2
    app.text_input(key="search").set_value(rows.VariationID.iloc[0]).run()
    assert app.metric[0].value == "1"


def test_conflicting_duplicate_cannot_be_silently_selected(tmp_path, monkeypatch):
    rows = pd.read_csv(ROOT / VARIANTS, dtype=str, keep_default_na=False, nrows=2)
    rows.loc[1, "VariationID"] = rows.VariationID.iloc[0]
    app = open_run(tmp_path, monkeypatch, rows)
    assert not app.exception
    assert rows.VariationID.iloc[0] in app.error[0].value
    assert not app.metric and not app.get("download_button")


def test_filters_and_reset():
    app = AppTest.from_file(
        str(Path(__file__).parents[1] / "dashboard.py"), default_timeout=20
    ).run()
    assert not app.exception
    assert app.metric[0].value == "3,942"
    app.multiselect(key="kind").select("Deletion").run()
    assert app.metric[0].value == "715"
    app.checkbox(key="annotated").check().run()
    assert app.metric[0].value == "36"
    app.text_input(key="search").set_value("12356").run()
    assert app.warning and not app.exception
    app.button(key="reset_all").click().run()
    assert app.metric[0].value == "3,942"
    assert app.multiselect(key="kind").value == []
    assert not app.checkbox(key="annotated").value
    assert app.text_input(key="search").value == ""
    app.slider(key="interval").set_range(7674220, 7674221).run()
    assert int(app.metric[1].value) <= 2
    app.text_input(key="search").set_value("rs11540652").run()
    assert app.metric[0].value == "3"
    app.text_input(key="search").set_value("12356").run()
    assert app.metric[0].value == "1"
    assert not app.exception


def test_empty_search_keeps_full_report_and_can_clear_only_the_query():
    app = AppTest.from_file(str(ROOT / "dashboard.py"), default_timeout=20).run()
    app.multiselect(key="kind").select("Deletion").run()
    app.text_input(key="search").set_value("12").run()
    assert not app.exception and "No record in this run" in app.warning[0].value
    buttons = app.get("download_button")
    assert len(buttons) == 1 and "full report" in buttons[0].label
    assert app.json and not app.dataframe
    app.button(key="clear_search").click().run()
    assert app.text_input(key="search").value == ""
    assert app.metric[0].value == "715"


def test_hidden_match_can_be_recovered_without_retyping_the_id():
    app = AppTest.from_file(str(ROOT / "dashboard.py"), default_timeout=20).run()
    app.checkbox(key="annotated").check().run()
    app.text_input(key="search").set_value("12356").run()
    assert "1 matching record" in app.warning[0].value
    app.button(key="keep_search").click().run()
    assert not app.exception and app.text_input(key="search").value == "12356"
    assert not app.checkbox(key="annotated").value
    assert app.dataframe[-1].value.VariationID.tolist() == ["12356"]


def test_reset_restores_full_interval_across_subsequent_searches():
    app = AppTest.from_file(str(ROOT / "dashboard.py"), default_timeout=20).run()
    bounds = app.slider(key="interval").value
    app.slider(key="interval").set_range(7674220, 7674221).run()
    app.button(key="reset_all").click().run()
    assert app.slider(key="interval").value == bounds
    app.text_input(key="search").set_value("p.Asp49Asn").run()
    assert not app.exception and not app.warning
    assert app.dataframe[-1].value.VariationID.tolist() == ["186363"]


def test_identifiers_do_not_match_parts_of_change_descriptions():
    app = AppTest.from_file(
        str(Path(__file__).parents[1] / "dashboard.py"), default_timeout=20
    ).run()
    for value in ("12", "248", "rs1154065", "rs", "999999999"):
        app.text_input(key="search").set_value(value).run()
        assert app.warning and not app.exception, value
    for value, expected in [
        (" 12356 ", {"12356"}),
        (" RS11540652 ", {"230253", "237954", "12356"}),
        ("c.145G>A", {"186363"}),
        ("p.asp49asn", {"186363"}),
    ]:
        app.text_input(key="search").set_value(value).run()
        assert not app.exception and not app.warning, value
        assert set(app.dataframe[-1].value["VariationID"]) == expected


def test_position_search_is_explicit_and_does_not_change_id_matching():
    frame, _ = read_variants(ROOT / VARIANTS)
    expected = {"12356", "230253", "237954", "2023589"}
    for value in ("chr17:7674220", "  CHR17: 7,674,220 ", "17:7674220"):
        assert set(search_records(frame, value).VariationID) == expected
    for value in ("chr17:76,74,220", "chr18:7674220", "chr17:767422"):
        assert search_records(frame, value).empty
    assert search_records(frame, "7674220").equals(frame[frame.VariationID == "7674220"])


def test_position_search_respects_other_filters():
    app = AppTest.from_file(str(ROOT / "dashboard.py"), default_timeout=20).run()
    app.text_input(key="search").set_value("chr17:7,674,220").run()
    assert not app.exception and app.metric[0].value == "4" and app.metric[1].value == "1"
    app.multiselect(key="kind").select("Insertion").run()
    assert app.dataframe[-1].value.VariationID.tolist() == ["2023589"]


def test_no_prediction_run_keeps_other_filters_available(tmp_path, monkeypatch):
    rows = pd.read_csv(ROOT / VARIANTS, dtype=str, keep_default_na=False, nrows=3)
    rows = rows.assign(Consequence="", AnnotationStatus="Not sampled")
    app = open_run(tmp_path, monkeypatch, rows)
    assert not app.exception and app.metric[2].value == "0"
    assert app.checkbox(key="annotated").disabled
    assert app.multiselect(key="effect").disabled
    assert any("no predicted effects" in message.value for message in app.info)
    app.text_input(key="search").set_value(rows.VariationID.iloc[1]).run()
    assert app.metric[0].value == "1"


def test_zero_predictions_in_a_selection_does_not_disable_run_filters():
    app = AppTest.from_file(str(ROOT / "dashboard.py"), default_timeout=20).run()
    app.text_input(key="search").set_value("12356").run()
    assert not app.exception and app.metric[2].value == "0"
    assert not app.checkbox(key="annotated").disabled
    assert not app.multiselect(key="effect").disabled
    assert any("Broaden your filters" in message.value for message in app.info)


def test_missense_filter_includes_records_with_two_predictions():
    app = AppTest.from_file(
        str(Path(__file__).parents[1] / "dashboard.py"), default_timeout=20
    ).run()
    app.multiselect(key="effect").select("missense_variant").run()
    assert not app.exception
    results = app.dataframe[-1].value
    assert len(results) == 94
    assert results.Consequence.eq("missense_variant").sum() == 87
    assert results.Consequence.eq("missense_variant&splice_region_variant").sum() == 7
