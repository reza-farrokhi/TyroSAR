from pathlib import Path
import pandas as pd
from streamlit.testing.v1 import AppTest

def explorer_test(*args, **kwargs):
    app = AppTest.from_file(*args, **kwargs)
    app.session_state["workspace_view"] = "explorer"
    return app

ROOT=Path(__file__).resolve().parents[1]


def test_explanation_filter_keeps_whole_input_counts_and_selection_unchanged():
    app=explorer_test(str(ROOT/'app.py'),default_timeout=90).run()
    app.text_input(key='panel_parent').set_value('Oc1ccccc1')
    app.text_area(key='panel_csv').set_value('candidate_id,SMILES\na,COc1ccccc1\nb,CCOc1ccccc1\noutside,CCN(CC)CC\ninvalid,not-smiles\nduplicate,c1ccc(OC)cc1\n')
    app.button(key='assess_candidate_panel').click().run()
    assert not app.exception
    stored=app.session_state['panel_result']
    before=stored['result']['panel'].copy(deep=True)
    shortlist=stored['shortlist'].candidate_id.tolist()
    summary=stored['result']['manifest']['diagnostics']
    assert summary['rows']==5 and summary['valid_unique_changed_rows']==3
    assert before.set_index('candidate_id').loc['outside','diagnosis']=='outside_scope'
    app.selectbox(key='panel_diagnosis_filter').select('outside_scope').run()
    assert not app.exception
    assert app.selectbox(key='panel_diagnostic_candidate').value=='outside'
    assert app.session_state['panel_result']['shortlist'].candidate_id.tolist()==shortlist
    pd.testing.assert_frame_equal(before,app.session_state['panel_result']['result']['panel'])
    assert any('فقط نمایش جدول' in c.value for c in app.caption)


def test_previous_explanation_filter_resets_when_a_new_panel_has_other_categories():
    app=explorer_test(str(ROOT/'app.py'),default_timeout=90).run()
    app.text_input(key='panel_parent').set_value('Oc1ccccc1')
    app.text_area(key='panel_csv').set_value('candidate_id,SMILES\noutside,CCN(CC)CC\n')
    app.button(key='assess_candidate_panel').click().run()
    app.selectbox(key='panel_diagnosis_filter').select('outside_scope').run()
    app.text_area(key='panel_csv').set_value('candidate_id,SMILES\ninvalid,not-smiles\n')
    app.button(key='assess_candidate_panel').click().run()
    assert not app.exception
    assert app.selectbox(key='panel_diagnosis_filter').value=='all'
    assert app.selectbox(key='panel_diagnostic_candidate').value=='invalid'
    summary=app.session_state['panel_result']['result']['manifest']['diagnostics']
    assert summary['valid_unique_changed_rows']==0 and summary['support_coverage_among_valid'] is None


def test_ready_example_exposes_all_three_reasons_in_the_actual_app():
    app=explorer_test(str(ROOT/'app.py'),default_timeout=90).run()
    app.button(key='panel_coverage_example').click().run()
    assert not app.exception
    assert app.selectbox(key='species').value=='Agaricus bisporus'
    assert app.selectbox(key='decision_substrate').value=='L-DOPA'
    app.button(key='assess_candidate_panel').click().run()
    assert not app.exception
    result=app.session_state['panel_result']['result']
    counts=result['manifest']['diagnostics']['category_counts']
    assert counts['outside_scope']==2 and counts['no_rule']==2 and counts['not_supported']==1
    assert counts['supported']==0 and counts['diagnostic_unavailable']==0
    assert result['manifest']['potency_prediction_claimed'] is False
