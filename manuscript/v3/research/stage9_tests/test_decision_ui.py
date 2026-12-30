from pathlib import Path
from streamlit.testing.v1 import AppTest

def explorer_test(*args, **kwargs):
    app = AppTest.from_file(*args, **kwargs)
    app.session_state["workspace_view"] = "explorer"
    return app


ROOT = Path(__file__).resolve().parents[1]


def test_design_transfer_and_exploratory_shortlist_work_end_to_end():
    app = explorer_test(str(ROOT / "app.py"), default_timeout=90).run()
    assert not app.exception
    app.button(key="generate_design").click().run()
    assert not app.exception
    assert len(app.session_state["design_result"]["result"]["suggestions"])
    app.button(key="design_to_panel").click().run()
    assert not app.exception
    app.radio(key="panel_mode").set_value("بررسی تناقض و کمبود شواهد")
    app.button(key="assess_candidate_panel").click().run()
    assert not app.exception
    result = app.session_state["panel_result"]
    assert len(result["shortlist"]) > 0
    assert len(result["shortlist"]) <= 5
    assert result["result"]["manifest"]["potency_prediction_claimed"] is False


def test_invalid_design_clears_results_and_scope_changes_hide_stale_results():
    app = explorer_test(str(ROOT / "app.py"), default_timeout=90).run()
    app.button(key="generate_design").click().run()
    assert "design_result" in app.session_state
    app.text_input(key="design_parent").set_value("bad smiles")
    app.button(key="generate_design").click().run()
    assert not app.exception
    assert "design_result" not in app.session_state
    assert len(app.error)
    app.button(key="design_rl10").click().run()
    app.button(key="generate_design").click().run()
    assert not app.exception
    assert not app.session_state["design_result"]["result"]["suggestions"].decision_eligible.any()
    app.selectbox(key="species").select("Homo sapiens").run()
    assert not app.exception
    assert any("ورودی یا فیلترها تغییر کرده‌اند" in x.value for x in app.caption)


def test_candidate_input_validation_and_selection_mode_changes_are_explicit():
    app = explorer_test(str(ROOT / "app.py"), default_timeout=90).run()
    app.text_area(key="panel_csv").set_value("wrong_column\nCO\n")
    app.button(key="assess_candidate_panel").click().run()
    assert not app.exception
    assert len(app.error)
    assert "panel_result" not in app.session_state
    app.button(key="panel_example").click().run()
    app.button(key="assess_candidate_panel").click().run()
    assert not app.exception
    assert "panel_result" in app.session_state
    app.radio(key="panel_mode").set_value("بررسی تناقض و کمبود شواهد").run()
    assert not app.exception
    assert any("هدف انتخاب یا فیلترها تغییر کرده‌اند" in x.value for x in app.caption)
