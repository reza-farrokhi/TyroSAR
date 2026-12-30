"""Evaluate the fixed, shared test rows after the sensitivity refits."""
from pathlib import Path
import pandas as pd
import numpy as np
from tyrosar.benchmark import inputs
from tyrosar.evaluation import validate,measure,paired,METHODS
folder=Path(__file__).resolve().parent
base=Path("results/evaluation9")
data,splits,grid=inputs(base)
flags=pd.read_csv(folder/"trace.csv")
papers={}
metrics=[]
effects=[]
models=[]
def diff(name,a,b):
    v=a-b
    assert len(v)==58 and v.notna().all()
    effects.append(dict(contrast=name,n_papers=len(v),lower_error=int((v<0).sum()),**paired(v)))
for kind,cohorts in [("unchanged",["C1","C2","C3"]),("rerun",["C1","C2","C3"]),("rerun4",["C3"])]:
    excluded=set(flags.activity_id if kind=="rerun4" else flags[flags.cohort_C1].activity_id)
    d=data[~data.index.isin(excluded)]
    s=splits[~splits.activity_id.isin(excluded)]
    for cohort in cohorts:
        if kind=="unchanged":
            f=pd.read_csv("results/qsar_v1/predictions.csv") if cohort=="C1" else pd.concat([pd.read_csv(base/f"{cohort}_{i}.csv") for i in range(5)])
            f=f[~f.activity_id.isin(excluded)]
        else:
            f=pd.concat([pd.read_csv(folder/kind/f"{cohort}_{i}.csv") for i in range(5)])
            for i in range(5):
                log=pd.read_csv(folder/kind/f"grid_{cohort}_{i}.csv")
                assert len(log)==20 and log.score.notna().all()
                group=f[f.fold==i]
                assert group.selected.nunique()==1
                models.append(dict(scenario=kind,cohort=cohort,fold=i,chosen=group.selected.iloc[0],n_test=len(group)))
        f=validate(f,d,s,cohort)
        assert len(f)==513 and f.publication_id.nunique()==58
        key=kind+"_"+cohort
        for model in METHODS:
            metrics.append(dict(scenario=key,**measure(f,model)))
        p=f[METHODS].sub(f.pIC50,axis=0).abs().groupby(f.publication_id).mean()
        papers[key]=p
        diff(key+" vs mean",p.Auto,p.Mean)
        if kind!="unchanged":
            diff(key+" vs unchanged_"+cohort,p.Auto,papers["unchanged_"+cohort].Auto)
        if cohort!="C1":
            ref="rerun_C1" if kind=="rerun4" else kind+"_C1"
            diff(key+" vs "+ref,p.Auto,papers[ref].Auto)
diff("rerun4_C3 vs rerun_C3",papers["rerun4_C3"].Auto,papers["rerun_C3"].Auto)
pd.DataFrame(metrics).to_csv(folder/"metrics.csv",index=False)
pd.DataFrame(effects).to_csv(folder/"effects.csv",index=False)
pd.DataFrame(models).to_csv(folder/"selected.csv",index=False)
pd.concat(papers,names=["scenario","publication_id"]).to_csv(folder/"papers.csv")
print(pd.DataFrame(metrics).query('model=="Auto"').round(5).to_string(index=False))
print(pd.DataFrame(effects).tail(6).round(5).to_string(index=False))
