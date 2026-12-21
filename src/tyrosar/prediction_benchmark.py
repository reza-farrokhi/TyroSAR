"""Retrospective, publication-separated assessment of within-assay potency changes.

This module does not justify absolute IC50 prediction or prospective validity.
"""
from __future__ import annotations

from datetime import datetime, timezone
from hashlib import sha256
import importlib.metadata
import json
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import Descriptors, Lipinski, rdMolDescriptors
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupKFold, GroupShuffleSplit
import yaml

from .chemistry import fingerprint


def descriptor_vector(smiles: str) -> np.ndarray:
    mol=Chem.MolFromSmiles(smiles)
    if mol is None:raise ValueError("Invalid standardized structure")
    return np.array([Descriptors.MolWt(mol)/100,Descriptors.MolLogP(mol),rdMolDescriptors.CalcTPSA(mol)/50,
                     Lipinski.NumHDonors(mol)/2,Lipinski.NumHAcceptors(mol)/2,Lipinski.NumRotatableBonds(mol)/2],dtype=np.float32)


def pair_features(evidence: pd.DataFrame):
    smiles=sorted(set(evidence.smiles_a)|set(evidence.smiles_b))
    vectors={};bits={};descriptors={}
    for s in smiles:
        fp=fingerprint(s,2,2048,True)
        array=np.zeros(2048,dtype=np.int8);DataStructs.ConvertToNumpyArray(fp,array)
        vectors[s]=array;bits[s]=fp;descriptors[s]=descriptor_vector(s)
    rows=[]
    for r in evidence.itertuples():
        a,b=vectors[r.smiles_a],vectors[r.smiles_b]
        rows.append(np.concatenate([b-a,a*b,descriptors[r.smiles_b]-descriptors[r.smiles_a]]))
    return np.asarray(rows,dtype=np.float32),bits


def reverse_features(x: np.ndarray) -> np.ndarray:
    result=x.copy()
    result[:,:2048]*=-1
    result[:,4096:]*=-1
    return result


def publication_molecules(publications,activities):
    return set(activities[activities.publication_id.isin(publications)].structure_id)


def purge_training(evidence: pd.DataFrame, train_indices, test_publications, activities: pd.DataFrame):
    molecules=publication_molecules(test_publications,activities)
    train=evidence.loc[train_indices]
    keep=~train.structure_id_a.isin(molecules)&~train.structure_id_b.isin(molecules)
    indices=train.index[keep].to_numpy()
    return indices,molecules


def make_model(name: str,config: dict):
    if name.startswith("ridge"):
        return Ridge(**config["models"][name])
    if name=="random_forest":
        return RandomForestRegressor(**config["models"][name],random_state=config["random_seed"])
    if name=="zero_change":return None
    raise ValueError(name)


def fit_model(name,x,y,publications,config):
    model=make_model(name,config)
    if model is None:return None
    n=len(y)
    if n<20:raise ValueError("Insufficient training evidence after molecule purge")
    # Equal total weight per source publication; mirroring does not create independent evidence.
    counts=pd.Series(publications).value_counts()
    weights=np.array([1/counts[p] for p in publications],dtype=float)
    weights*=n/weights.sum()
    model.fit(np.concatenate([x,reverse_features(x)]),np.concatenate([y,-y]),
              sample_weight=np.concatenate([weights*.5,weights*.5]))
    return model


def predict_delta(model,x):
    if model is None:return np.zeros(len(x),dtype=float)
    return .5*(model.predict(x)-model.predict(reverse_features(x)))


def metrics(y,prediction,publications):
    errors=pd.DataFrame({"publication_id":publications,"absolute_error":np.abs(y-prediction)})
    return {"micro_mae":float(errors.absolute_error.mean()),
            "publication_balanced_mae":float(errors.groupby('publication_id').absolute_error.mean().mean()),
            "rmse":float(np.sqrt(np.mean((y-prediction)**2))),
            "n_pair_observations":len(y),"n_publications":errors.publication_id.nunique()}


def bootstrap_publication_difference(rows: pd.DataFrame,repeats: int,seed: int):
    per=rows.assign(difference=rows.absolute_error-rows.zero_change_error).groupby('publication_id').difference.mean()
    if len(per)<2:return {"mean_difference":float(per.mean()) if len(per) else None,"ci_low":None,"ci_high":None}
    rng=np.random.default_rng(seed)
    values=per.to_numpy()
    draws=rng.choice(values,size=(repeats,len(values)),replace=True).mean(axis=1)
    return {"mean_difference":float(values.mean()),"ci_low":float(np.quantile(draws,.025)),"ci_high":float(np.quantile(draws,.975))}


def chemical_support(test: pd.DataFrame,train: pd.DataFrame,bits: dict,threshold: float):
    train_smiles=sorted(set(train.smiles_a)|set(train.smiles_b))
    fingerprints=[bits[s] for s in train_smiles]
    cache={}
    for s in sorted(set(test.smiles_a)|set(test.smiles_b)):
        cache[s]=max(DataStructs.BulkTanimotoSimilarity(bits[s],fingerprints)) if fingerprints else 0.0
    a=test.smiles_a.map(cache).to_numpy();b=test.smiles_b.map(cache).to_numpy()
    return a,b,(a>=threshold)&(b>=threshold)


def run_benchmark(results: Path,config_path: Path,output: Path):
    output.mkdir(parents=True,exist_ok=True)
    cfg=yaml.safe_load(config_path.read_text())
    all_evidence=pd.read_csv(results/'pair_evidence.csv').fillna('')
    activities=pd.read_csv(results/'activities.csv').fillna('')
    activities=activities[activities.target_species.eq(cfg['target_species'])]
    evidence=all_evidence[all_evidence.target_species.eq(cfg['target_species']) &
                          all_evidence.substrate.eq(cfg['substrate']) & all_evidence.publication_id.ne('')].copy()
    evidence=evidence.sort_values('evidence_id').reset_index(drop=True)
    if evidence.publication_id.nunique()<10:raise ValueError("Too few source publications for this protocol")
    split=GroupShuffleSplit(n_splits=1,test_size=cfg['test_publication_fraction'],random_state=cfg['random_seed'])
    dev_index,test_index=next(split.split(evidence,groups=evidence.publication_id))
    test_publications=sorted(set(evidence.loc[test_index,'publication_id']))
    dev_index,test_molecules=purge_training(evidence,dev_index,test_publications,activities)
    dev_publications=sorted(set(evidence.loc[dev_index,'publication_id']))
    held_molecules=set(evidence.loc[test_index,'structure_id_a'])|set(evidence.loc[test_index,'structure_id_b'])
    train_molecules=set(evidence.loc[dev_index,'structure_id_a'])|set(evidence.loc[dev_index,'structure_id_b'])
    assert not held_molecules&train_molecules
    assert not set(dev_publications)&set(test_publications)
    frozen={"frozen_before_model_fitting_utc":datetime.now(timezone.utc).isoformat(),
            "protocol_sha256":sha256(config_path.read_bytes()).hexdigest(),
            "evidence_sha256":sha256((results/'pair_evidence.csv').read_bytes()).hexdigest(),
            "test_publications":test_publications,"development_publications_after_purge":dev_publications,
            "test_evidence_ids":list(evidence.loc[test_index,'evidence_id']),
            "development_evidence_ids_after_purge":list(evidence.loc[dev_index,'evidence_id']),
            "molecule_overlap":0,"publication_overlap":0,
            "eligible_evidence":len(evidence),"eligible_publications":evidence.publication_id.nunique()}
    (output/'frozen_split.json').write_text(json.dumps(frozen,indent=2))
    (output/'protocol_used.yaml').write_text(yaml.safe_dump(cfg,sort_keys=True))
    print(f"Frozen split: {len(dev_index)} development observations, {len(test_index)} test observations from {len(test_publications)} papers",flush=True)
    x,bits=pair_features(evidence)
    y=evidence.delta_pIC50.to_numpy(dtype=float)
    models=['zero_change',*cfg['models']]
    cv=GroupKFold(n_splits=cfg['development_cv_folds'])
    development=evidence.loc[dev_index]
    cv_rows=[];leakage_rows=[]
    for fold,(a,b) in enumerate(cv.split(development,groups=development.publication_id),1):
        original_train=development.index[a].to_numpy();valid_index=development.index[b].to_numpy()
        valid_pubs=sorted(set(evidence.loc[valid_index,'publication_id']))
        train_index,blocked=purge_training(evidence,original_train,valid_pubs,activities)
        left=set(evidence.loc[train_index,'structure_id_a'])|set(evidence.loc[train_index,'structure_id_b'])
        right=set(evidence.loc[valid_index,'structure_id_a'])|set(evidence.loc[valid_index,'structure_id_b'])
        assert not left&right
        leakage_rows.append({"fold":fold,"n_train_before_purge":len(original_train),"n_train_after_purge":len(train_index),
                             "n_validation":len(valid_index),"molecule_overlap":len(left&right),
                             "publication_overlap":len(set(evidence.loc[train_index,'publication_id'])&set(valid_pubs))})
        for name in models:
            model=fit_model(name,x[train_index],y[train_index],evidence.loc[train_index,'publication_id'].to_numpy(),cfg)
            prediction=predict_delta(model,x[valid_index])
            score=metrics(y[valid_index],prediction,evidence.loc[valid_index,'publication_id'].to_numpy())
            cv_rows.append({"fold":fold,"model":name,**score})
            print(f"CV fold {fold} {name}: macro MAE {score['publication_balanced_mae']:.4f}",flush=True)
    cv_table=pd.DataFrame(cv_rows)
    cv_table.to_csv(output/'development_cv_metrics.csv',index=False)
    pd.DataFrame(leakage_rows).to_csv(output/'development_split_audit.csv',index=False)
    # Fold macro scores are combined weighted by the number of validation publications.
    selected_scores=[]
    for name,g in cv_table.groupby('model',sort=True):
        score=float(np.average(g.publication_balanced_mae,weights=g.n_publications))
        selected_scores.append({"model":name,"development_macro_mae":score})
    ranking=pd.DataFrame(selected_scores).sort_values(['development_macro_mae','model'])
    ranking.to_csv(output/'development_model_ranking.csv',index=False)
    winner=ranking.iloc[0]['model']
    selection={"selected_model":winner,"selection_basis":"development publication-balanced CV MAE only",
               "selected_before_test_scoring_utc":datetime.now(timezone.utc).isoformat()}
    (output/'frozen_model_selection.json').write_text(json.dumps(selection,indent=2))
    print('Selected before final-test scoring:',winner,flush=True)
    model=fit_model(winner,x[dev_index],y[dev_index],evidence.loc[dev_index,'publication_id'].to_numpy(),cfg)
    prediction=predict_delta(model,x[test_index])
    test=evidence.loc[test_index].copy()
    test['predicted_delta_pIC50']=prediction
    test['absolute_error']=np.abs(y[test_index]-prediction)
    test['zero_change_error']=np.abs(y[test_index])
    a,b,supported=chemical_support(test,evidence.loc[dev_index],bits,cfg['chemical_support']['minimum_nn_tanimoto_for_each_partner'])
    test['nn_tanimoto_a']=a;test['nn_tanimoto_b']=b;test['similarity_support_flag']=supported
    test.to_csv(output/'final_test_predictions.csv',index=False)
    selected_metrics=metrics(y[test_index],prediction,test.publication_id.to_numpy())
    zero_metrics=metrics(y[test_index],np.zeros(len(test_index)),test.publication_id.to_numpy())
    interval=bootstrap_publication_difference(test,cfg['bootstrap']['repeats'],cfg['random_seed'])
    delta=zero_metrics['publication_balanced_mae']-selected_metrics['publication_balanced_mae']
    relative=delta/zero_metrics['publication_balanced_mae'] if zero_metrics['publication_balanced_mae'] else 0.0
    gate=cfg['internal_gate_for_limited_predictive_claim']
    passed=(winner!='zero_change' and len(test)>=gate['minimum_test_pair_observations'] and
            test.publication_id.nunique()>=gate['minimum_test_publications'] and
            relative>=gate['minimum_relative_macro_MAE_improvement'] and interval['ci_high'] is not None and interval['ci_high']<0)
    report={"protocol":cfg['protocol'],"target_species":cfg['target_species'],"substrate":cfg['substrate'],
            "endpoint":cfg['endpoint'],"claim_scope":cfg['claim_scope'],"selected_model":winner,
            "eligible_pairs":len(evidence),"eligible_publications":evidence.publication_id.nunique(),
            "development_after_purge":len(dev_index),"final_test_pairs":len(test),
            "final_test_publications":test.publication_id.nunique(),"selected_metrics":selected_metrics,
            "zero_change_metrics":zero_metrics,"publication_bootstrap_model_minus_zero":interval,
            "relative_macro_mae_improvement":relative,"similarity_support_coverage":float(supported.mean()),
            "molecule_overlap_train_test":0,"publication_overlap_train_test":0,
            "internal_predictive_gate_passed":bool(passed),
            "absolute_IC50_prediction_validated":False,"prospective_validation_performed":False,
            "original_source_table_verification_complete":False,
            "sklearn_version":importlib.metadata.version('scikit-learn'),
            "limitations":["Retrospective split on existing publications, not a prospective experiment.",
                           "Only within-assay activity changes for mushroom tyrosinase with source-described L-DOPA were assessed.",
                           "Substrate parsing and full paper-table verification are not complete for the entire modeling dataset.",
                           "Similarity support is a predefined heuristic, not a calibrated prediction confidence interval.",
                           "The internal gate is a research decision rule, not a journal acceptance standard."]}
    (output/'prediction_assessment.json').write_text(json.dumps(report,indent=2))
    if model is not None:
        joblib.dump({"model":model,"model_name":winner,"protocol":cfg,"report":report},output/'exploratory_delta_model.joblib')
    print(json.dumps(report),flush=True)
    return report
