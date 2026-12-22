from pathlib import Path

from streamlit.testing.v1 import AppTest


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
    app.button[0].click().run()
    assert app.metric[0].value == "3,942"
    app.slider(key="interval").set_range(7674220, 7674221).run()
    assert int(app.metric[1].value) <= 2
    app.text_input(key="search").set_value("rs11540652").run()
    assert app.metric[0].value == "3"
    app.text_input(key="search").set_value("12356").run()
    assert app.metric[0].value == "1"
    assert not app.exception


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
