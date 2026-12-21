"""Internal evaluation only. Never change held-out IDs or impute missing scores."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from .benchmark import inputs
from .qsar import SEED, indices, sha256_file
from .chemistry import standardize

METHODS=["Auto","Mean","RandomForestRegressor","SVR","Ridge"]
FLAGS={"doi:10.1016/j.ejmech.2017.09.059":"unit_dispute",
       "doi:10.1016/j.bmc.2018.05.042":"review_trace_primary",
       "doi:10.1016/j.ejmech.2019.111704":"review_trace_primary"}


def validate(frame,d,s,cohort):
    ref=d[d.cohort_C1]
    if not frame.activity_id.is_unique or set(frame.activity_id)!=set(ref.index):
        raise ValueError("Incomplete or repeated predictions")
    f=frame.set_index("activity_id").loc[ref.index]
    if (not np.isfinite(f[METHODS+["pIC50","max_similarity","threshold"]]).all().all()
        or not np.allclose(f.pIC50,ref.pIC50,rtol=0,atol=1e-8)
        or not f.publication_id.equals(ref.publication_id)
        or not (f.supported==(f.max_similarity>=f.threshold)).all()):
        raise ValueError("Endpoint, source, coverage or score mismatch")
    for o in range(5):
        g=s[(s.outer_fold==o)&(s.inner_fold==-1)&(s.training_cohort==cohort)]
        _,test=indices(d,g)
        if set(f.index[f.fold==o])!=set(d.index[test]):
            raise ValueError("Wrong test fold")
    return f


def measure(f,name):
    e=f[name]-f.pIC50
    mse=(e**2).groupby(f.publication_id).mean()
    denom=((f.pIC50-f.pIC50.mean())**2).sum()
    return dict(model=name,n=len(f),papers=len(mse),macro_MAE=e.abs().groupby(f.publication_id).mean().mean(),
                macro_RMSE=np.sqrt(mse.mean()),micro_MAE=e.abs().mean(),micro_RMSE=np.sqrt((e**2).mean()),
                R2=1-(e**2).sum()/denom if denom>0 and len(f)>1 else np.nan)


def paired(values):
    boot=np.random.default_rng(SEED).choice(np.asarray(values),(10000,len(values))).mean(axis=1)
    lo,hi=np.percentile(boot,[2.5,97.5])
    return dict(delta=values.mean(),low=lo,high=hi)


def provenance(root,d,src):
    raw=root/"data/raw"
    refs=json.loads((raw/"chembl_document_refs_enriched.json").read_text())
    v=pd.read_csv(raw/"tyrosinase_raw_provenance.csv",low_memory=False).set_index("measurement_id")
    sample=pd.read_csv(src/"primary_source_review_plan.csv").publication_id
    rows=[]
    for r in d.itertuples():
        a=v.loc[r.source_measurement_ids]
        doi=str(refs.get(a.document_chembl_id,{}).get("doi") or a.source_article_doi).lower()
        rows.append(dict(activity_id=r.Index,publication_id=r.publication_id,measurement_id=a.name,
            doc=a.document_chembl_id,structure=r.smiles_standardized,nM=r.IC50_nM,
            paper_match=doi==r.publication_doi.lower(),structure_match=standardize(a.SMILES)["smiles_standardized"]==r.smiles_standardized,
            unit_match=a.raw_unit=="nM" and np.isclose(float(a.raw_value),r.IC50_nM,rtol=1e-8),
            context_match=a.assay_context_id==r.assay_context_id and a.target_species==r.target_species,
            endpoint_match=np.isclose(9-np.log10(r.IC50_nM),r.pIC50,rtol=0,atol=1e-8),
            primary=r.cohort_C1,sampled=r.cohort_C1 and r.publication_id in set(sample),
            flag=FLAGS.get(r.publication_id,""),independent_verified=False))
    return pd.DataFrame(rows)


def summarize(root):
    base=root/"results/evaluation9"
    src=base/"protocol"
    d,s,_=inputs(base)
    qc=provenance(root,d,src)
    qc.to_csv(base/"mapping.csv",index=False)
    qc[qc.sampled].to_csv(base/"review_queue.csv",index=False)
    metrics,comparisons,papers=[],[],{}
    for cohort in ["C1","C2","C3"]:
        df=(pd.read_csv(root/"results/qsar_v1/predictions.csv") if cohort=="C1" else
            pd.concat([pd.read_csv(base/f"{cohort}_{i}.csv") for i in range(5)]))
        f=validate(df,d,s,cohort)
        papers[cohort]=(f[METHODS].sub(f.pIC50,axis=0).abs().groupby(f.publication_id).mean())
        for label,sub in [("all",f),("supported",f[f.supported]),("unsupported",f[~f.supported]),
                          ("posthoc_eval_only",f[~f.publication_id.isin(FLAGS)])]:
            if sub.empty:
                continue
            for name in METHODS:
                metrics.append(dict(cohort=cohort,scope=label,**measure(sub,name)))
            diff=((sub.Auto-sub.pIC50).abs()-(sub.Mean-sub.pIC50).abs()).groupby(sub.publication_id).mean()
            comparisons.append(dict(cohort=cohort,scope=label,contrast="Auto-Mean",n=len(sub),papers=len(diff),**paired(diff)))
        if cohort!="C1":
            delta=papers[cohort].Auto-papers["C1"].Auto
            comparisons.append(dict(cohort=cohort,scope="all",contrast="Auto-AutoC1",n=len(f),papers=len(delta),**paired(delta)))
    pd.concat(papers,names=["cohort","publication_id"]).to_csv(base/"papers.csv")
    pd.DataFrame(metrics).to_csv(base/"metrics.csv",index=False)
    pd.DataFrame(comparisons).to_csv(base/"effects.csv",index=False)


if __name__=="__main__":
    summarize(Path.cwd())


def seal_report(base):
    names=["metrics","effects","papers","review_queue","sources","mapping"]
    (base/"report_hashes.json").write_text(json.dumps({n+".csv":sha256_file(base/(n+".csv")) for n in names},indent=2))
