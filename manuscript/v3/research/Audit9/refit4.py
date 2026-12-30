"""Reproduce the registered publication splits. No model selection on outer results."""
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
from rdkit import DataStructs
from threadpoolctl import threadpool_limits
from tyrosar.qsar import (BASE, chemical_keys, domain, fingerprint, fit, indices, matrix,
                   predict, sha256_file, tune)


def inputs(base):
    src=base/"protocol"
    files=pd.read_csv(src/"MANIFEST_SHA256.csv").set_index("path")
    for name in ["cohort_manifest.csv","split_membership.csv","hyperparameter_grid.json","evaluation_protocol_v1.json"]:
        if sha256_file(src/name)!=files.loc[name,"sha256"]:
            raise ValueError(name)
    data=pd.read_csv(src/"cohort_manifest.csv").set_index("activity_id",drop=False)
    data["connectivity"],data["fp_key"]=zip(*(chemical_keys(s)[:2] for s in data.smiles_standardized))
    s=pd.read_csv(src/"split_membership.csv")
    return data,s[s.design=="publication"],json.loads((src/"hyperparameter_grid.json").read_text())


def block(args):
    base,cohort,o=args
    d,s,grid=inputs(Path("results/evaluation9"))
    excluded={"doi:10.1016/j.ejmech.2018.07.007","doi:10.1016/j.bmc.2018.05.042","doi:10.1016/j.ejmech.2019.111704","doi:10.1016/j.ejmech.2017.09.059"}
    d=d[~d.publication_id.isin(excluded)].copy()
    s=s[s.activity_id.isin(d.index)].copy()
    if d.cohort_C1.sum()!=513: raise ValueError("Unexpected test population")
    x=matrix(d.smiles_standardized)
    pieces=[]
    for i in [-1,0,1,2,3]:
        group=s[(s.outer_fold==o)&(s.inner_fold==i)]
        a,b=indices(d,group[group.training_cohort==cohort])
        ref=group[(group.training_cohort=="C1")&(group.role!="train")]
        if sorted(d.index[b])!=sorted(ref.activity_id) or not d.iloc[a]["cohort_"+cohort].all():
            raise ValueError("Non-matched evaluation")
        pieces.append((a,b))
    (a,b),*inner=pieces
    if any(not set(t).issubset(a) or not set(v).issubset(a) for t,v in inner):
        raise ValueError("Outer contamination")
    log=[]
    with threadpool_limits(limits=1):
        chosen,auto=tune(d,x,inner,grid,log,o)
        test=d.iloc[b][["activity_id","publication_id","pIC50"]].copy()
        test["fold"]=o
        for name,cfg in {**chosen,"Mean":BASE}.items():
            test[name]=predict(fit(x[a],d.iloc[a],cfg),x[b])
            test[name+"_config"]=cfg["configuration_id"]
        test["Auto"]=test[auto]
        test["selected"]=auto
        fps,threshold=domain(d.iloc[a].smiles_standardized)
        test["max_similarity"]=[max(DataStructs.BulkTanimotoSimilarity(fingerprint(v),fps)) for v in d.iloc[b].smiles_standardized]
        test["threshold"]=threshold
        test["supported"]=test.max_similarity>=threshold
        test.to_csv(base/f"{cohort}_{o}.csv",index=False)
        pd.DataFrame(log).to_csv(base/f"grid_{cohort}_{o}.csv",index=False)
    print(cohort,o,auto,flush=True)


def run(base,workers=6):
    with ProcessPoolExecutor(workers) as pool:
        list(pool.map(block,[(base,c,o) for c in ["C3"] for o in range(5)]))


if __name__=="__main__":
    run(Path(__file__).resolve().parent/"rerun4")
