"""Audit the fixed Article 2 research snapshot without refitting or running MD."""
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score, average_precision_score, brier_score_loss
from .qsar import classifier


def check(ok, label):
    if not ok:
        raise ValueError(label)


def verify(base):
    manifest=json.loads((base/"manifest.json").read_text())
    for name,item in manifest.items():
        path=(base/name).resolve()
        check(path.is_relative_to(base.parent.resolve()) and path.is_file()
              and hashlib.sha256(path.read_bytes()).hexdigest()==item["sha256"],name)
    return manifest


def tables(base, rescore=False):
    verify(base)
    read=lambda name: pd.read_csv(base/(name+".csv"))
    models=base.parent/"article2_models"
    cat=json.loads((models/"catalog.json").read_text())
    pred=read("heldout_predictions")
    metrics=read("heldout_metrics")
    common=set(pred.loc[pred.cohort=="fungal_max_valid","model_structure_id"])
    scores=[]
    for key in ["M01","M03"]:
        cohort=cat[key]["cohort"]
        data=read(cohort)
        dev=data[data.partition=="development"]
        test=data[data.partition=="test"].set_index("model_structure_id")
        p=pred[pred.cohort==cohort].set_index("model_structure_id")
        check(len(dev)==cat[key]["n_fit"] and len(dev)+len(test)==len(data)
              and data.model_structure_id.is_unique and not set(dev.split_group_id)&set(test.split_group_id),
              "Invalid group split")
        check(p.index.is_unique and set(p.index)==set(test.index) and common<=set(p.index),"Test IDs")
        for field in ["active","model_smiles","split_group_id","stereo_interpretation"]:
            check((test.loc[p.index,field]==p[field]).all(),field)
        if rescore:
            for row in p.itertuples():
                got=classifier(models,key,row.model_smiles,legacy_relative=row.stereo_interpretation=="legacy_relative_unresolved")
                scores.append(dict(model=key,id=row.Index,reference=row.score_native,
                                   replay=got["score_native"],cal_reference=row.score_calibrated,
                                   cal_replay=got["score_calibrated"]))
    shared=pred[pred.model_structure_id.isin(common)]
    check(shared.groupby("model_structure_id").active.nunique().max()==1,"Shared labels")
    report=[]
    for key in ["M01","M03"]:
        cohort=cat[key]["cohort"]
        for scope,frame in [("own_cohort",pred),("common_fungal",shared)]:
            p=frame[frame.cohort==cohort]
            for field in ["score_native","score_calibrated"]:
                ref=metrics[(metrics.cohort==cohort)&(metrics.scope==scope)&(metrics.score==field)].iloc[0]
                check(len(p)==ref.n and p.active.sum()==ref.positive,"Test counts")
                for name,fn in [("ROC_AUC",roc_auc_score),("Average_Precision",average_precision_score),("Brier",brier_score_loss)]:
                    value=float(fn(p.active,p[field]))
                    report.append(dict(model=key,scope=scope,n=len(p),positive=int(ref.positive),score=field,
                                       metric=name,reported=ref[name],computed=value,error=abs(value-ref[name])))
    runs=read("all_docking_runs_exploratory")
    states=read("state_summary_exploratory").set_index("state_id")
    parents=read("parents").set_index("parent_id")
    check(runs.validation_status.eq("FAILED_REDOCKING_EXPLORATORY").all()
          and not json.loads((base/"redocking_validation_vina.json").read_text())["passed"],"Redocking status")
    check(not runs.duplicated(["state_id","seed"]).any() and
          all(set(g.seed)=={18081,28081,38081} for _,g in runs.groupby("state_id")),"Seed coverage")
    check(states.index.is_unique and parents.index.is_unique and set(runs.state_id)==set(states.index)
          and (states.loc[runs.state_id,"parent_id"].values==runs.parent_id.values).all(),"State mapping")
    per_state=runs.groupby("state_id").score_kcal_mol.median()
    check(np.allclose(per_state,states.loc[per_state.index,"median_top1_score"],rtol=0,atol=1e-9),"State medians")
    medians=per_state.groupby(states.parent_id).median()
    check(set(medians.index)==set(parents.index),"Parents")
    docking=parents[["median_state_score"]].copy()
    docking["computed"]=medians
    docking["error"]=(docking.computed-docking.median_state_score).abs()
    selection=read("selection")
    candidates=[]
    for row in selection.itertuples():
        state=states.loc[row.state_id]
        parent=parents.loc[row.parent_id]
        check(state.parent_id==row.parent_id and state.state_smiles==row.state_smiles
              and row.model_smiles==parent.model_smiles,"Structure mapping "+row.parent_id)
        item=dict(parent=row.parent_id,role=row.role,state=row.state_id,charge=row.formal_charge,
                  model_smiles=row.model_smiles,state_smiles=row.state_smiles,
                  Vina_parent=medians[row.parent_id],Vina_state=per_state[row.state_id],
                  GNINA_state=row.median_CNNscore,status=row.MD_candidate_status)
        for key,prefix in [("M02","fungal"),("M04","pooled")]:
            result=classifier(models,key,row.model_smiles)
            for score in ["native","calibrated"]:
                value=result["score_"+score]
                check(abs(value-getattr(row,prefix+"_"+score))<1e-6,key+" "+row.parent_id)
                item[key+"_"+score]=value
        candidates.append(item)
    preflight=read("preflight").merge(read("aliases"),on="alias",validate="one_to_one",how="outer")
    check(len(preflight)==4 and preflight.state_id.isin(states.index).all()
          and preflight.production_MD_executed.eq(False).all(),"Expected preflight only")
    for col in ["parent_id","formal_charge","state_smiles"]:
        preflight[col]=preflight.state_id.map(states[col])
    return dict(metrics=pd.DataFrame(report),docking=docking.reset_index(),candidates=pd.DataFrame(candidates),
                preflight=preflight,scores=pd.DataFrame(scores))


def audit(base,out):
    results=tables(base,True)
    check(results["metrics"].error.max()<1e-9 and results["docking"].error.max()<1e-9,"Reproduction mismatch")
    scores=results["scores"]
    for prefix in ["","cal_"]:
        check(np.allclose(scores[prefix+"reference"],scores[prefix+"replay"],atol=1e-6,rtol=0),"Model replay")
    out.mkdir(exist_ok=True,parents=True)
    for name,frame in results.items():
        frame.to_csv(out/(name+".csv"),index=False)
    return results


if __name__=="__main__":
    audit(Path("results/article2_reference"),Path("results/reproduction/article2"))
