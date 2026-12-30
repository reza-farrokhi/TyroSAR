"""Meaningful distinctions and denominators, using explicitly synthetic source pairs."""
import json
import pandas as pd
import pytest
from test_decisions import designer, repeated, pair, PARENT, PRODUCT
from tyrosar.decisions import DecisionPolicy, assess_panel, choose_shortlist, decision_html, safe_csv
from tyrosar.decision_diagnostics import enrich_result, checks_frame, all_checks, DIAGNOSTIC_COLUMNS


def gates(row):
    return checks_frame(row).set_index("code")


def test_structurally_outside_and_missing_rule_are_different_even_when_legacy_status_matches():
    r = assess_panel(designer(repeated()), PARENT,
                     "candidate_id,SMILES\nmissing_rule,CCOc1ccccc1\noutside,CCN(CC)CC\n")
    p = r["panel"].set_index("candidate_id")
    assert p.status.eq("no_matching_evidence").all()
    assert p.loc["missing_rule", "diagnosis"] == "no_rule"
    assert p.loc["outside", "diagnosis"] == "outside_scope"
    assert gates(p.loc["outside"]).loc["matching_rule", "state"] == "not_assessed"
    assert gates(p.loc["missing_rule"]).loc["matching_rule", "state"] == "fail"
    assert gates(p.loc["missing_rule"]).loc["local_similarity", "state"] == "not_assessed"


def test_excluded_rows_are_visible_and_do_not_inflate_valid_input_coverage():
    r = assess_panel(designer(repeated()), PARENT,
                     "candidate_id,SMILES\nsupported,COc1ccccc1\nmissing_rule,CCOc1ccccc1\noutside,CCN(CC)CC\ninvalid,not-smiles\nduplicate,c1ccc(OC)cc1\nunchanged,Oc1ccccc1\n")
    s = r["manifest"]["diagnostics"]
    assert s["rows"] == 6 and s["valid_unique_changed_rows"] == 3
    assert s["unique_candidate_structures"] == 3
    assert s["category_counts"] == dict(outside_scope=1, no_rule=1, not_supported=0, supported=1, input_issue=3, diagnostic_unavailable=0)
    assert s["within_scope_fraction"] == pytest.approx(2/3)
    assert s["rule_coverage_within_scope"] == .5 and s["support_coverage_among_valid"] == pytest.approx(1/3)
    assert choose_shortlist(r["panel"], 10).candidate_id.tolist() == ["supported"]


def test_repeated_unfavorable_is_not_described_as_absence_of_data():
    r = assess_panel(designer(repeated(delta=-1)), PARENT, "SMILES\nCOc1ccccc1\n")
    row = r["panel"].iloc[0]
    assert row.status == "repeated_unfavorable" and row.diagnosis == "not_supported"
    assert "کمبود داده محسوب نمی‌شود" in row.diagnosis_detail_fa
    g = gates(row)
    assert g.loc["independent_publications", "state"] == "pass"
    assert g.loc["favorable_repetition", "state"] == "fail"
    assert g.loc["no_conflict", "state"] == "pass"


def test_many_pairs_from_one_paper_do_not_pass_repetition_checks():
    r = assess_panel(designer([pair(eid=str(i)) for i in range(7)]), PARENT, "SMILES\nCOc1ccccc1\n")
    row = r["panel"].iloc[0]
    assert row.n_pair_observations == 7 and row.n_publications == 1
    assert gates(row).loc["independent_publications", "state"] == "fail"
    assert gates(row).loc["local_repetition", "state"] == "fail"


def test_missing_uncertainty_is_a_warning_not_an_added_selection_gate():
    row = assess_panel(designer(repeated()), PARENT, "SMILES\nCOc1ccccc1\n")["panel"].iloc[0]
    assert row.decision_eligible and row.diagnosis == "supported"
    assert "به‌تنهایی مانع انتخاب نیست" in row.warning_fa
    assert row.blocker_codes == "" and gates(row).state.eq("pass").all()


def test_remote_source_support_reports_locality_failure_without_changing_decision():
    d = designer(repeated(), policy=DecisionPolicy(min_source_similarity=.99))
    row = assess_panel(d, "Oc1ccc(CC)cc1", "SMILES\nCOc1ccc(CC)cc1\n")["panel"].iloc[0]
    assert row.status == "repeated_favorable" and not row.decision_eligible
    assert gates(row).loc["local_similarity", "state"] == "fail"
    assert gates(row).loc["independent_publications", "state"] == "pass"


def test_unknown_substrate_and_multiple_strata_have_different_remedies():
    row = assess_panel(designer(repeated(substrate="unknown")), PARENT, "SMILES\nCOc1ccccc1\n")["panel"].iloc[0]
    assert gates(row).loc["known_substrate", "state"] == "fail"
    rows = repeated() + [pair(eid="tyr", publication="T", substrate="L-tyrosine", delta=-1)]
    mixed = assess_panel(designer(rows), PARENT, "SMILES\nCOc1ccccc1\n")["panel"].iloc[0]
    assert gates(mixed).loc["substrate_selection", "state"] == "fail"
    assert "یک سوبسترا" in mixed.next_action_fa
    explicit = assess_panel(designer(rows, substrate="L-DOPA"), PARENT, "SMILES\nCOc1ccccc1\n")["panel"].iloc[0]
    assert explicit.decision_eligible and explicit.diagnosis == "supported"


def test_conflicting_effects_are_visible_as_a_distinct_failed_check():
    row = assess_panel(designer([pair(), pair(eid="negative", publication="P2", delta=-1)]), PARENT,
                       "SMILES\nCOc1ccccc1\n")["panel"].iloc[0]
    assert row.status == "conflicting" and row.diagnosis == "not_supported"
    assert gates(row).loc["no_conflict", "state"] == "fail"
    assert "شرایط آزمایش" in row.next_action_fa


def test_empty_generated_suggestions_cannot_be_used_to_claim_zero_domain_coverage():
    r = designer(repeated()).generate("Cc1ccccc1")
    assert r["suggestions"].empty
    s = r["manifest"]["diagnostics"]
    assert s["population"] == "generated_matching_suggestions_only"
    assert s["within_scope_fraction"] is None and s["support_coverage_among_valid"] is None
    assert s["valid_unique_changed_rows"] is None


def test_all_excluded_panel_has_undefined_not_zero_percent_coverage():
    r = assess_panel(designer(repeated()), PARENT, "SMILES\ninvalid\nOc1ccccc1\n")
    s = r["manifest"]["diagnostics"]
    assert s["valid_unique_changed_rows"] == 0
    assert s["within_scope_fraction"] is s["rule_coverage_within_scope"] is s["support_coverage_among_valid"] is None


def test_annotation_is_idempotent_and_preserves_every_original_scientific_field():
    d = designer(repeated())
    r = assess_panel(d, PARENT, "SMILES\nCOc1ccccc1\nCCN\n")
    originals = {name: r[name].drop(columns=DIAGNOSTIC_COLUMNS).copy(deep=True) for name in ["panel", "suggestions"]}
    shortlist = choose_shortlist(r["panel"], 3)
    before = r["panel"].copy(deep=True)
    enrich_result(r, d.policy)
    for name in originals:
        pd.testing.assert_frame_equal(originals[name], r[name].drop(columns=DIAGNOSTIC_COLUMNS))
    pd.testing.assert_frame_equal(before, r["panel"])
    pd.testing.assert_frame_equal(shortlist, choose_shortlist(r["panel"], 3))


def test_explanations_use_the_actual_policy_not_hardcoded_thresholds():
    row = assess_panel(designer(repeated(), policy=DecisionPolicy(min_publications=3)), PARENT,
                       "SMILES\nCOc1ccccc1\n")["panel"].iloc[0]
    g = gates(row)
    assert g.loc["independent_publications", "state"] == "fail"
    assert "حداقل 3" in g.loc["independent_publications", "detail_fa"]


def test_stereo_change_outside_the_edit_is_not_treated_as_missing_training_rule():
    p = "C[C@H](O)c1ccc(O)cc1"
    c = "C[C@@H](O)c1ccc(OC)cc1"
    row = assess_panel(designer(repeated()), p, pd.DataFrame({"SMILES": [c]}))["panel"].iloc[0]
    assert row.diagnosis == "outside_scope"


def test_downloaded_report_and_check_table_explain_unsupported_and_excluded_rows_safely():
    r = assess_panel(designer(repeated()), PARENT, 'candidate_id,SMILES\n<script>alert(1)</script>,CCN(CC)CC\n=1+1,invalid\n')
    text = decision_html(r).decode()
    assert "پوشش و علت نتیجه" in text and "ارزیابی نشده" in text and "اقدام پیشنهادی" in text
    assert "<script>alert" not in text and "&lt;script&gt;" in text
    checks = all_checks(r)
    assert len(checks) == 20 and checks.candidate_id.nunique() == 2
    assert "'=1+1" in safe_csv(checks).decode("utf-8-sig")
