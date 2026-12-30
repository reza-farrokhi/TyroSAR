import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from tyrosar.prediction_benchmark import (bootstrap_publication_difference, metrics,
    pair_features, predict_delta, purge_training, reverse_features)
from tyrosar.source_audit import activity_gap_envelope, build_source_audit

ROOT=Path(__file__).resolve().parents[1]


def test_reverse_features_match_actual_reversed_pair_and_are_involution():
    evidence=pd.DataFrame([{"smiles_a":"Oc1ccccc1","smiles_b":"COc1ccccc1"}])
    x,_=pair_features(evidence)
    y,_=pair_features(evidence.rename(columns={"smiles_a":"smiles_b","smiles_b":"smiles_a"}))
    np.testing.assert_allclose(reverse_features(x),y)
    np.testing.assert_allclose(reverse_features(reverse_features(x)),x)
    assert x.shape==(1,4102)


def test_prediction_is_antisymmetric_even_for_non_antisymmetric_estimator():
    class Estimator:
        def predict(self,x):return 3+x[:,0]+x[:,2048]**2
    x=np.arange(8204,dtype=float).reshape(2,4102)/1000
    np.testing.assert_allclose(predict_delta(Estimator(),reverse_features(x)),-predict_delta(Estimator(),x))
    np.testing.assert_array_equal(predict_delta(None,x),np.zeros(2))


def test_purging_includes_molecules_from_test_publications_outside_test_pairs():
    pairs=pd.DataFrame({"structure_id_a":["a","x","q"],"structure_id_b":["b","y","r"]})
    activities=pd.DataFrame({"publication_id":["test","test","train"],"structure_id":["a","x","q"]})
    indices,blocked=purge_training(pairs,[0,1,2],["test"],activities)
    assert list(indices)==[2]
    assert blocked=={"a","x"}


def test_publication_weighted_metric_and_bootstrap_do_not_count_pairs_as_papers():
    rows=pd.DataFrame({"publication_id":["p1"]*20+["p2"],"absolute_error":[1.]*20+[0.],"zero_change_error":[0.]*20+[1.]})
    interval=bootstrap_publication_difference(rows,2000,12)
    assert interval["mean_difference"]==pytest.approx(0)
    assert interval["ci_low"]<0<interval["ci_high"]
    result=metrics(np.array([1.]*20+[0.]),np.zeros(21),rows.publication_id.to_numpy())
    assert result["publication_balanced_mae"]==pytest.approx(.5)
    assert result["micro_mae"]==pytest.approx(20/21)


def test_reported_se_sensitivity_straddles_cliff_threshold_without_ci_claim():
    result=activity_gap_envelope(.01,1.14,.0002,.48)
    assert result["fold_lower_sensitivity"]==pytest.approx(64.7058823529)
    assert result["fold_upper_sensitivity"]==pytest.approx(165.306122449)
    assert result["threshold_status"]=="threshold_sensitive"
    assert result["is_confidence_interval"] is False
    assert activity_gap_envelope(1.14,.01,.48,.0002)==result
    assert activity_gap_envelope(1,2,None,.2) is None


@pytest.mark.parametrize("values",[(0,1,.1,.1),(1,2,-.1,.1),(1,2,1,.1),(1,2,float('nan'),.1)])
def test_undefined_uncertainty_is_rejected(values):
    with pytest.raises(ValueError):activity_gap_envelope(*values)


def test_all_six_curated_source_tables_match_frozen_values(tmp_path):
    result=build_source_audit(ROOT/"results/pilot_v1/pair_evidence.csv",ROOT/"data/curation/source_table_checks_v1.json",tmp_path)
    assert (result["verified_cases"],result["pending_cases"])==(6,0)
    sensitive=[r for r in result["cases"] if r.get("threshold_status")=="threshold_sensitive"]
    assert len(sensitive)==1
    assert sensitive[0]["evidence_id"]=="ev_9c4298c22e9b4f40e690"
    khatib=next(r for r in result["cases"] if r["publication_doi"]=="10.1021/jm061361d")
    assert khatib["snapshot_substrate"]=="unknown" and khatib["verified_substrate"]=="L-tyrosine"
    rho=[r for r in result["cases"] if r["publication_doi"]=="10.1016/j.bmcl.2010.09.042"]
    assert len(rho)==2
    assert {r["compound_label_b"] for r in rho}=={"4e (n-hexyl)","4d (n-pentyl)"}
    assert all(r["verified_substrate"]=="L-tyrosine" for r in rho)
    assert all(r["verified_temperature_C"]==37 and r["reported_n_experiments"]==3 for r in rho)
    assert all(r["verified_substrate_stock_mM"]==1.5 and r.get("reported_SE_uM_a") is None for r in rho)
    assert result["frozen_model_inputs_modified"] is False


def test_frozen_final_test_recomputes_scores_and_has_no_exact_leakage():
    folder=ROOT/"results/stage2/prediction"
    assessment=json.loads((folder/"prediction_assessment.json").read_text())
    split=json.loads((folder/"frozen_split.json").read_text())
    evidence=pd.read_csv(ROOT/"results/pilot_v1/pair_evidence.csv")
    train=evidence[evidence.evidence_id.isin(split["development_evidence_ids_after_purge"])]
    test=pd.read_csv(folder/"final_test_predictions.csv")
    assert set(test.evidence_id)==set(split["test_evidence_ids"])
    assert not set(train.publication_id)&set(test.publication_id)
    assert not (set(train.structure_id_a)|set(train.structure_id_b))&(set(test.structure_id_a)|set(test.structure_id_b))
    assert set(test.substrate)=={"L-DOPA"}
    assert set(test.target_species)=={"Agaricus bisporus"}
    score=metrics(test.delta_pIC50.to_numpy(),test.predicted_delta_pIC50.to_numpy(),test.publication_id.to_numpy())
    assert score["publication_balanced_mae"]==pytest.approx(assessment["selected_metrics"]["publication_balanced_mae"])
    assert assessment["publication_bootstrap_model_minus_zero"]["ci_low"]<0<assessment["publication_bootstrap_model_minus_zero"]["ci_high"]
    assert not assessment["internal_predictive_gate_passed"]
