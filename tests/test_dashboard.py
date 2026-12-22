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
