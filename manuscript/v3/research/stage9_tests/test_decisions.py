"""Behavioral/scientific guards for evidence-based design, using labeled synthetic data."""
from dataclasses import replace
from pathlib import Path
import json
import math

import pandas as pd
import pytest

from tyrosar.chemistry import attachment_environment, canonical, standardize, stable_id
from tyrosar.decisions import (
    DecisionPolicy, EvidenceDesigner, assess_panel, choose_shortlist, count_similarity,
    decision_html, parse_panel, prepare_decision_evidence, query_fragments, safe_csv,
)
from tyrosar.records import prepare_records

ROOT = Path(__file__).resolve().parents[1]
PARENT = "Oc1ccccc1"
PRODUCT = "COc1ccccc1"


def pair(eid="synthetic1", publication="SYNTHETIC_PAPER_1", delta=1.0, substrate="L-DOPA",
         target="SYNTHETIC_TARGET", species="SYNTHETIC_SPECIES", parent=PARENT, product=PRODUCT,
         end="[*:1]C", **extra):
    return dict(evidence_id=eid, pair_id=stable_id(canonical(parent) + canonical(product)),
                target_id=target, target_species=species, assay_context_id="SYNTHETIC_ASSAY:" + eid,
                smiles_a=canonical(parent), smiles_b=canonical(product),
                transformation="[*:1][H]>>" + end, environment_r2=attachment_environment("[*:1]Oc1ccccc1"),
                delta_pIC50=delta, IC50_nM_a=1000.0, IC50_nM_b=1000.0 / (10 ** delta),
                publication_id=publication, publication_doi="", reference_url="", publication_title="Synthetic test only",
                substrate=substrate, scaffold_pair="c1ccccc1", **extra)


def designer(rows, **kw):
    activities = pd.DataFrame(columns=["target_id", "target_species", "assay_context_id", "smiles_standardized", "substrate"])
    return EvidenceDesigner(pd.DataFrame(rows), activities, "SYNTHETIC_TARGET", "SYNTHETIC_SPECIES", **kw)


def repeated(**kw):
    return [pair(**kw), pair(eid="synthetic2", publication="SYNTHETIC_PAPER_2", **kw)]


def matching(result, smiles=PRODUCT):
    return result["suggestions"][result["suggestions"].candidate_smiles.eq(canonical(smiles))]


def test_supported_edit_requires_repeated_local_evidence_and_keeps_source_links():
    r = designer(repeated()).generate(PARENT)
    found = matching(r)
    assert len(found) == 1
    row = found.iloc[0]
    assert row.decision_eligible
    assert row.n_publications == row.n_local_favorable_publications == 2
    assert row.observed_publication_median_delta == pytest.approx(1)
    assert set(r["evidence"].evidence_id) == {"synthetic1", "synthetic2"}
    assert r["manifest"]["potency_prediction_claimed"] is False


def test_reverse_direction_reverses_observed_effect_not_the_source_measurements():
    r = designer(repeated()).generate(PRODUCT)
    row = matching(r, PARENT).iloc[0]
    assert row.status == "repeated_unfavorable"
    assert row.observed_publication_median_delta == pytest.approx(-1)
    assert not row.decision_eligible
    assert r["evidence"].orientation.eq(-1).all()


def test_pairs_and_assays_from_one_paper_do_not_inflate_publication_support():
    rows = [pair(eid="s%s" % i) for i in range(9)]
    row = matching(designer(rows).generate(PARENT)).iloc[0]
    assert row.n_pair_observations == 9
    assert row.n_publications == 1
    assert row.status == "limited"
    assert not row.decision_eligible


def test_papers_are_equally_weighted_descriptively():
    rows = [pair(eid="s%s" % i, delta=3) for i in range(10)] + [pair(eid="other", publication="SYNTHETIC_PAPER_2", delta=1)]
    row = matching(designer(rows).generate(PARENT)).iloc[0]
    assert row.observed_publication_median_delta == pytest.approx(2)


def test_opposite_source_effects_block_favorable_shortlisting():
    rows = [pair(), pair(eid="negative", publication="SYNTHETIC_PAPER_2", delta=-1)]
    d = designer(rows)
    result = assess_panel(d, PARENT, "candidate_id,SMILES\nx,COc1ccccc1\n")
    assert result["panel"].iloc[0].status == "conflicting"
    assert choose_shortlist(result["panel"], 3, "support").empty
    explored = choose_shortlist(result["panel"], 3, "explore")
    assert explored.candidate_id.tolist() == ["x"]


def test_species_target_and_assay_filters_cannot_borrow_support():
    rows = [pair(), pair(eid="other_species", publication="P2", species="OTHER_SPECIES"),
            pair(eid="other_target", publication="P3", target="OTHER_TARGET")]
    assert matching(designer(rows).generate(PARENT)).iloc[0].n_publications == 1
    rows = repeated()
    d = designer(rows, assay_context="SYNTHETIC_ASSAY:synthetic1")
    assert matching(d.generate(PARENT)).iloc[0].n_publications == 1


def test_substrate_strata_are_kept_apart_and_selection_requires_disambiguation():
    rows = repeated() + [pair(eid="tyr", publication="T", substrate="L-tyrosine", delta=-2)]
    d = designer(rows)
    found = matching(d.generate(PARENT))
    assert set(found.substrate) == {"L-DOPA", "L-tyrosine"}
    assert found[found.substrate.eq("L-DOPA")].iloc[0].observed_publication_median_delta == 1
    panel = assess_panel(d, PARENT, "SMILES\nCOc1ccccc1\n")["panel"]
    assert not panel.iloc[0].decision_eligible
    panel = assess_panel(designer(rows, substrate="L-DOPA"), PARENT, "SMILES\nCOc1ccccc1\n")["panel"]
    assert panel.iloc[0].decision_eligible


def test_unknown_substrate_and_missing_publication_never_imply_repeated_support():
    row = matching(designer(repeated(substrate="unknown")).generate(PARENT)).iloc[0]
    assert not row.decision_eligible
    row = matching(designer([pair(publication=""), pair(eid="s2", publication="")]).generate(PARENT)).iloc[0]
    assert row.n_publications == 0
    assert row.n_unresolved_publication_observations == 2
    assert not row.decision_eligible


def test_an_aromatic_environment_change_cannot_reuse_an_ether_rule():
    d = designer(repeated())
    result = d.generate("Cc1ccccc1")
    assert result["suggestions"].empty


def test_stereochemistry_outside_the_changed_group_is_preserved():
    parent = "C[C@H](O)c1ccc(O)cc1"
    product = "C[C@H](O)c1ccc(OC)cc1"
    rows = repeated(parent=parent, product=product)
    r = designer(rows).generate(parent)
    found = matching(r, product)
    assert len(found) == 1
    other = canonical("C[C@@H](O)c1ccc(OC)cc1")
    assert other not in set(r["suggestions"].candidate_smiles)


def test_invalid_parent_cannot_generate_or_leave_a_partial_result():
    with pytest.raises(ValueError):
        designer(repeated()).generate("not-a-smiles")
    with pytest.raises(ValueError):
        query_fragments("C" * 81)


def test_locality_does_not_become_confidence_from_a_remote_example():
    p = DecisionPolicy(min_source_similarity=0.99)
    r = designer(repeated(), policy=p).generate("Oc1ccc(CC)cc1")
    assert len(r["suggestions"])
    assert not r["suggestions"].decision_eligible.any()
    assert not r["manifest"]["probability_calibrated"]


def test_panel_keeps_invalid_unsupported_unchanged_and_duplicate_rows_explicit():
    text = "candidate_id,SMILES\nok,COc1ccccc1\nduplicate,c1ccc(OC)cc1\nbad,invalid\nunchanged,Oc1ccccc1\nunsupported,CCN(CC)CC\n"
    r = assess_panel(designer(repeated()), PARENT, text)
    panel = r["panel"].set_index("candidate_id")
    assert panel.loc["duplicate", "duplicate_of"] == "ok"
    assert panel.loc["bad", "status"] == "invalid_smiles"
    assert panel.loc["unchanged", "status"] == "unchanged_parent"
    assert panel.loc["unsupported", "status"] == "no_matching_evidence"
    assert choose_shortlist(r["panel"], 5, "support").candidate_id.tolist() == ["ok"]


def test_general_display_cap_cannot_hide_a_requested_panel_candidate():
    rows = repeated() + [pair(eid="ethyl1", product="CCOc1ccccc1", end="[*:1]CC"),
                        pair(eid="ethyl2", publication="SYNTHETIC_PAPER_2", product="CCOc1ccccc1", end="[*:1]CC")]
    d = designer(rows, policy=DecisionPolicy(max_candidates=1))
    r = d.generate(PARENT)
    assert len(r["suggestions"]) == 1
    assert r["manifest"]["output_truncated"]
    assessed = assess_panel(d, PARENT, "candidate_id,SMILES\nmethyl,COc1ccccc1\nethyl,CCOc1ccccc1\n")
    assert assessed["panel"].decision_eligible.all()
    assert not assessed["manifest"]["output_truncated"]


@pytest.mark.parametrize("text", ["SMILES\n", "candidate_id,SMILES\nx,CO\nx,CC\n", "wrong_column\nCO\n"])
def test_bad_panel_schema_is_rejected(text):
    with pytest.raises(ValueError):
        parse_panel(text)


def test_panel_size_limit_is_applied_before_design():
    with pytest.raises(ValueError):
        parse_panel(pd.DataFrame({"SMILES": ["CO"] * 101}))


def test_shortlist_is_deterministic_and_never_fills_budget_with_unsupported_rows():
    r = assess_panel(designer(repeated()), PARENT, "candidate_id,SMILES\nok,COc1ccccc1\nbad,CCN\n")
    a = choose_shortlist(r["panel"], 10, "support")
    b = choose_shortlist(r["panel"].iloc[::-1], 10, "support")
    assert a.candidate_id.tolist() == b.candidate_id.tolist() == ["ok"]


def test_duplicate_evidence_is_not_counted_twice_and_conflicting_ids_raise():
    a = pair()
    d = designer([a, a])
    assert len(d.evidence) == 1
    with pytest.raises(ValueError):
        designer([a, dict(a, delta_pIC50=-1)])


def test_reference_source_checks_are_derived_and_do_not_mutate_frozen_inputs():
    e = pd.read_csv(ROOT / "results/pilot_v1/pair_evidence.csv").fillna("")
    source = json.loads((ROOT / "results/stage2/source_audit/source_table_checks.json").read_text())
    before = e.copy(deep=True)
    prepared = prepare_decision_evidence(e, source)
    pd.testing.assert_frame_equal(e, before)
    assert prepared.primary_table_checked.sum() == 6
    rho = prepared[prepared.evidence_id.eq("ev_286607d2eb26d7a04331")].iloc[0]
    assert rho.substrate == "L-tyrosine"
    assert not rho.reported_SE_available
    ha = prepared[prepared.evidence_id.eq("ev_9c4298c22e9b4f40e690")].iloc[0]
    assert ha.reported_SE_available
    assert ha.SE_delta_low < ha.delta_pIC50 < ha.SE_delta_high


def test_count_diversity_distinguishes_the_known_bit_fingerprint_identity_case():
    e = pd.read_csv(ROOT / "results/pilot_v1/pair_evidence.csv").fillna("")
    row = e[e.evidence_id.eq("ev_286607d2eb26d7a04331")].iloc[0]
    assert canonical(row.smiles_a) != canonical(row.smiles_b)
    assert count_similarity(row.smiles_a, row.smiles_b) < 1


def test_html_escapes_user_labels_and_csv_prevents_formula_execution():
    result = assess_panel(designer(repeated()), PARENT, 'candidate_id,SMILES\n<img src=x onerror=alert(1)>,COc1ccccc1\n')
    report = decision_html(result).decode()
    assert "<img src=x" not in report
    assert "&lt;img" in report
    formula = safe_csv(pd.DataFrame({"candidate_id": ["=1+1"], "value": [1.0]})).decode("utf-8-sig")
    assert "'=1+1" in formula


def test_other_target_input_can_declare_a_substrate_without_claiming_source_verification():
    row = dict(SMILES=PARENT, IC50_nM=100, target_id="KINASE_DEMO", target_species="DEMO_SPECIES",
               assay_context_id="SYNTHETIC_KINASE_ASSAY", assay_format="single protein format", substrate="ATP")
    tables = prepare_records(pd.DataFrame([row]))
    assert tables["activities"].iloc[0].substrate == "ATP"
    assert tables["activities"].iloc[0].substrate_evidence == "user_declared_unverified"
    conflicting = dict(row, assay_description="Measured with L-DOPA")
    tables = prepare_records(pd.DataFrame([conflicting]))
    assert tables["activities"].empty
    assert "substrate_description_conflict" in tables["records"].iloc[0].exclusion_reason


def test_one_context_with_different_declared_substrates_is_quarantined():
    row = dict(SMILES=PARENT, IC50_nM=100, target_id="KINASE_DEMO", target_species="DEMO_SPECIES",
               assay_context_id="SYNTHETIC_KINASE_ASSAY", assay_format="single protein format", substrate="ATP")
    tables = prepare_records(pd.DataFrame([row, dict(row, SMILES=PRODUCT, substrate="ADP")]))
    assert tables["activities"].empty
    assert tables["records"].exclusion_reason.eq("assay_substrate_ambiguity").all()


def test_curated_substrate_does_not_hide_an_existing_measured_candidate():
    e = pd.read_csv(ROOT / "results/pilot_v1/pair_evidence.csv").fillna("")
    a = pd.read_csv(ROOT / "results/pilot_v1/activities.csv").fillna("")
    source = json.loads((ROOT / "results/stage2/source_audit/source_table_checks.json").read_text())
    row = e[e.evidence_id.eq("ev_286607d2eb26d7a04331")].iloc[0]
    d = EvidenceDesigner(e, a, row.target_id, row.target_species, substrate="L-tyrosine", source_audit=source)
    generated = d.generate(row.smiles_a)
    found = matching(generated, row.smiles_b)
    assert len(found)
    assert found.candidate_recorded_assays.ge(1).all()
    assert found.n_direct_pair_observations.ge(1).all()
