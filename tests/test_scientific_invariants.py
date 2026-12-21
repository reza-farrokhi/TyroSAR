from copy import deepcopy
import math
import json
from pathlib import Path

import pandas as pd
import pytest
import yaml

from tyrosar.chemistry import canonical, potency_effect, pic50_from_nm, reconstruct, standardize, fragment_matches_source
from tyrosar.records import prepare_records, species_description_conflict, substrate_from_description
from tyrosar.pairs import STRUCTURAL_COLUMNS, attach_evidence, extract_mmp
from tyrosar.analysis import run_analysis

ROOT=Path(__file__).resolve().parents[1]


def config():
    return yaml.safe_load((ROOT/"configs/pilot_v1.yaml").read_text())


def row(smiles="Oc1ccccc1",activity=1000,context="SOURCE:ASSAY1",species="Agaricus bisporus",target="TARGET1",**extra):
    return dict(SMILES=smiles,IC50_nM=activity,target_id=target,target_species=species,
                assay_context_id=context,assay_format="single protein format",Source="synthetic_test",**extra)


def structural_pair(a="Oc1ccccc1",b="COc1ccccc1"):
    a,b=standardize(a),standardize(b)
    return pd.DataFrame([dict(pair_id="p1",structure_id_a=a["structure_id"],structure_id_b=b["structure_id"],
                              smiles_a=a["smiles_standardized"],smiles_b=b["smiles_standardized"],
                              transformation="[*:1][H]>>[*:1]C",constant_smiles="[*:1]Oc1ccccc1",environment_r2="[*:1]Oc(c)c",tanimoto=.7)])


@pytest.mark.parametrize("nm,expected",[(1,9),(10,8),(1000,6),(100000,4)])
def test_pic50_molar_units(nm,expected):
    assert pic50_from_nm(nm)==pytest.approx(expected)


@pytest.mark.parametrize("nm",[0,-1,float("nan"),float("inf")])
def test_invalid_activity_is_rejected(nm):
    with pytest.raises(ValueError):pic50_from_nm(nm)


def test_pair_orientation_reverses_delta_and_fold():
    d1,f1=potency_effect(1000,10)
    d2,f2=potency_effect(10,1000)
    assert d1==pytest.approx(2)
    assert d2==pytest.approx(-2)
    assert f1*f2==pytest.approx(1)


def test_salts_are_traceable_but_mixtures_not_silently_collapsed():
    salt=standardize("[Na+].[O-]c1ccccc1")
    assert salt["structure_status"]=="ok"
    assert "removed_counterions" in salt["standardization_notes"]
    assert "[O-]" in salt["smiles_standardized"]
    assert standardize("Oc1ccccc1.CCO")["structure_status"]=="multiple_organic_components_or_inorganic"
    assert standardize("[K+].[C-]#N")["structure_status"]!="ok"


def test_stereo_and_charge_do_not_collapse():
    assert standardize("C[C@H](O)c1ccccc1")["structure_id"] != standardize("C[C@@H](O)c1ccccc1")["structure_id"]
    assert standardize("[O-]c1ccccc1")["structure_id"] != standardize("Oc1ccccc1")["structure_id"]


def test_equivalent_smiles_and_duplicate_values_are_one_observation():
    data=pd.DataFrame([row(),row("c1ccc(O)cc1"),row("COc1ccccc1",10)])
    result=prepare_records(data)
    assert len(result["activities"])==2
    assert result["activities"].n_raw_records.sum()==3
    assert len(attach_evidence(structural_pair(),result["activities"],config()))==1


def test_conflicting_values_in_same_context_are_not_averaged():
    result=prepare_records(pd.DataFrame([row(),row(activity=50),row("COc1ccccc1",10)]))
    assert len(result["activities"])==1
    assert len(result["conflicts"])==2
    assert len(attach_evidence(structural_pair(),result["activities"],config()))==0


@pytest.mark.parametrize("alteration",[
    {"target_species":"Homo sapiens"},{"target_id":"OTHER_TARGET"},
    {"assay_context_id":"SOURCE:ASSAY2"},{"assay_format":"cell-based format"},
    {"assay_context_id":"BindingDB-unresolved:123"},{"raw_relation":">"},
    {"raw_measurement_type":"Ki"}
])
def test_incompatible_measurements_cannot_form_activity_pair(alteration):
    second=row("COc1ccccc1",10)
    second.update(alteration)
    result=prepare_records(pd.DataFrame([row(),second]))
    assert attach_evidence(structural_pair(),result["activities"],config()).empty


def test_species_description_conflict_is_quarantined():
    result=prepare_records(pd.DataFrame([row(species="Homo sapiens",assay_description="Inhibition of mushroom tyrosinase")]))
    assert result["activities"].empty
    assert "species_description_conflict" in result["records"].iloc[0].exclusion_reason


def test_substrate_parser_does_not_match_tyrosinase_as_tyrosine():
    assert substrate_from_description("Inhibition of mushroom tyrosinase")=="unknown"
    assert substrate_from_description("using L-DOPA as substrate")=="L-DOPA"
    assert substrate_from_description("using L-tyrosine as substrate")=="L-tyrosine"
    assert substrate_from_description("using L-tyrosine and L-DOPA")=="ambiguous_or_multiple"


def test_hydrogen_substitution_fragment_reconstruction():
    assert reconstruct("[*:1]Oc1ccccc1","[*:1][H]")==canonical("Oc1ccccc1")
    assert reconstruct("[*:1]Oc1ccccc1","[*:1]C")==canonical("COc1ccccc1")


def test_stereo_roundtrip_regressions_do_not_relax_source_identity():
    fixtures=json.loads((ROOT/"tests/fixtures/stereo_roundtrip.json").read_text())
    assert len(fixtures)==2
    for case in fixtures:
        match,method=fragment_matches_source(case['constant'],case['variable'],case['expected_smiles'])
        assert match==case['expected_match']


def test_mmp_engine_recovers_known_simple_pairs(tmp_path):
    prepared=prepare_records(pd.DataFrame([row(),row("COc1ccccc1",100),row("Fc1ccccc1",10),row("c1ccccc1",1000)]))
    pairs=extract_mmp(prepared["compounds"],tmp_path,config())
    assert len(pairs)==6
    assert pairs.reconstruction_valid.all()
    assert pairs.pair_id.is_unique
    assert pairs.structure_id_a.ne(pairs.structure_id_b).all()
    evidence=attach_evidence(pairs,prepared["activities"],config())
    assert len(evidence)==6
    assert evidence.is_cliff.sum()==2


def test_full_offline_pipeline_on_labeled_synthetic_input(tmp_path):
    source=ROOT/"data/examples/assay_input_template.csv"
    result=run_analysis(source,None,None,ROOT/"configs/pilot_v1.yaml",tmp_path/"run")
    assert result["input_rows"]==3
    assert result["primary_species"]=="DEMO_SPECIES"
    assert result["eligible_observations"]==3
    assert result["structural_pairs"]==3
    assert (tmp_path/"run/pilot_report_fa.html").exists()
    assert (tmp_path/"run/analysis.sqlite").exists()
    evidence=pd.read_csv(tmp_path/"run/pair_evidence.csv")
    assert len(evidence)==3
    assert evidence.is_cliff.sum()==1


def test_pipeline_with_no_eligible_records_keeps_readable_schema(tmp_path):
    source=tmp_path/"unresolved.csv"
    pd.DataFrame([row(context="unknown")]).to_csv(source,index=False)
    result=run_analysis(source,None,None,ROOT/"configs/pilot_v1.yaml",tmp_path/"empty")
    assert result["eligible_observations"]==0
    assert pd.read_csv(tmp_path/"empty/activities.csv").empty
    assert (tmp_path/"empty/pilot_report_fa.html").exists()
