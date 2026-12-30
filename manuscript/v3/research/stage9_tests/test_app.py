from pathlib import Path
from streamlit.testing.v1 import AppTest

def explorer_test(*args, **kwargs):
    app = AppTest.from_file(*args, **kwargs)
    app.session_state["workspace_view"] = "explorer"
    return app


ROOT=Path(__file__).resolve().parents[1]


def test_default_app_query_and_assay_network():
    app=explorer_test(str(ROOT/"app.py"),default_timeout=60).run()
    assert not app.exception
    assert len(app.tabs)==9
    assert app.selectbox(key="species").value=="Agaricus bisporus"
    app.button(key="search_molecule").click().run()
    assert not app.exception
    assert app.selectbox(key="neighbor").value
    assay=app.selectbox(key="assay").options[1]
    app.selectbox(key="assay").select(assay).run()
    assert not app.exception
    app.selectbox(key="species").select("Homo sapiens").run()
    assert not app.exception
    app.checkbox(key="only_cliffs").uncheck().run()
    assert not app.exception


def test_invalid_query_does_not_leave_stale_results():
    app=explorer_test(str(ROOT/"app.py"),default_timeout=60).run()
    app.button(key="search_molecule").click().run()
    assert "query_standardized" in app.session_state
    app.text_input(key="query_smiles").set_value("this is not smiles")
    app.button(key="search_molecule").click().run()
    assert not app.exception
    assert "query_standardized" not in app.session_state
    assert len(app.warning)==1


def test_rl10_reference_query_demonstration():
    app=explorer_test(str(ROOT/"app.py"),default_timeout=60).run()
    app.button(key="load_rl10").click().run()
    assert not app.exception
    assert "query_standardized" in app.session_state
    assert app.selectbox(key="neighbor").value


def test_source_checked_pair_shows_uncertainty_without_claiming_prediction():
    app=explorer_test(str(ROOT/"app.py"),default_timeout=60).run()
    app.selectbox(key="chosen_pair").select("ev_9c4298c22e9b4f40e690").run()
    assert not app.exception
    assert any("فاصلهٔ اطمینان نیست" in i.value for i in app.info)
    assert any("پیش‌بینی معتبر" in i.value for i in app.info)
    assert any("جدول مقالهٔ اصلی تطبیق داده شد" in c.value for c in app.caption)
