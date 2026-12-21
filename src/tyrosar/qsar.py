"""Publication-grouped internal pIC50 regression for TyroSAR."""
import hashlib
import json
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from rdkit import DataStructs, rdBase
import sklearn
from sklearn.exceptions import ConvergenceWarning
from sklearn.feature_selection import VarianceThreshold
from sklearn.preprocessing import StandardScaler
from sklearn.dummy import DummyRegressor
from sklearn.linear_model import Ridge
from sklearn.ensemble import RandomForestRegressor
from sklearn.svm import SVR
from threadpoolctl import threadpool_limits

from .chemistry import fingerprint, standardize
from .data_bank import chemical_keys, verified
from .records import read_csv
from .project_store import sha256_file

SEED = 20261209
FAMILIES = {"Ridge": Ridge, "RandomForestRegressor": RandomForestRegressor, "SVR": SVR}
BASE = dict(family="Mean", parameters={}, configuration_id="Mean")


def matrix(smiles):
    return np.array([np.asarray(fingerprint(s), dtype=float) for s in smiles])


def weights(papers):
    return len(papers) / (papers.nunique() * papers.map(papers.value_counts()).to_numpy())


def fit(x, df, cfg):
    family = cfg["family"]
    w = weights(df.publication_id)
    mask = VarianceThreshold().fit(x).get_support()
    z = x[:, mask]
    scaler = None
    if family in ("Ridge", "SVR"):
        scaler = StandardScaler().fit(z, sample_weight=w)
        z = scaler.transform(z)
    model = FAMILIES.get(family, DummyRegressor)(**cfg["parameters"])
    with warnings.catch_warnings():
        warnings.simplefilter("error", ConvergenceWarning)
        model.fit(z, df.pIC50.astype(float), sample_weight=w)
    return mask, scaler, model


def predict(bundle, x):
    mask, scaler, model = bundle
    z = x[:, mask]
    y = model.predict(scaler.transform(z) if scaler else z)
    if not np.isfinite(y).all():
        raise ValueError("Nonfinite prediction")
    return y


def domain(smiles):
    fps = [fingerprint(s) for s in sorted(set(smiles))]
    maxima = []
    for i, fp in enumerate(fps):
        maxima.append(max(DataStructs.BulkTanimotoSimilarity(fp, fps[:i]+fps[i+1:])))
    return fps, float(np.percentile(maxima,5))


def metrics(df, name):
    e = df[name] - df.pIC50
    return dict(n=len(df), papers=df.publication_id.nunique(),
                macro_MAE=float(e.abs().groupby(df.publication_id).mean().mean()),
                MAE=float(e.abs().mean()), RMSE=float(np.sqrt((e**2).mean())))


def indices(d, split):
    a = d.index.get_indexer(split[split.role=="train"].activity_id)
    b = d.index.get_indexer(split[split.role!="train"].activity_id)
    if not len(a) or not len(b) or min(a.min(),b.min())<0:
        raise ValueError("شناسه‌های تقسیم با داده سازگار نیست.")
    for key in ["publication_id","leakage_group_id","smiles_standardized","connectivity","fp_key"]:
        if set(d.iloc[a][key]) & set(d.iloc[b][key]):
            raise ValueError("هم‌پوشانی آموزش و ارزیابی در " + key)
    if d.iloc[a].publication_id.nunique()<10 or d.iloc[a].leakage_group_id.nunique()<50:
        raise ValueError("در هر بخش آموزش حداقل ۱۰ مقاله و ۵۰ گروه شیمیایی لازم است.")
    return a,b


def choose(scores, grid):
    valid = [g for g in grid if g["configuration_id"] in scores]
    if not valid:
        raise ValueError("هیچ تنظیم معتبری برای این خانواده باقی نماند.")
    best = min(scores[g["configuration_id"]] for g in valid)
    return next(g for g in valid if scores[g["configuration_id"]] <= best+1e-10)


def tune(d, x, splits, grid, log, fold):
    scores = {}
    for cfg in grid:
        key = cfg["configuration_id"]
        try:
            pieces = []
            for a,b in splits:
                model = fit(x[a], d.iloc[a], cfg)
                pieces.append(d.iloc[b].assign(pred=predict(model,x[b])))
            scores[key] = metrics(pd.concat(pieces), "pred")["macro_MAE"]
            log.append(dict(fold=fold, config=key, score=scores[key], error=""))
        except (ValueError, RuntimeError, ArithmeticError, ConvergenceWarning) as exc:
            log.append(dict(fold=fold, config=key, error=str(exc)))
    selected = {family:choose(scores,[g for g in grid if g["family"]==family]) for family in FAMILIES}
    return selected, choose(scores, grid)["family"]


def evaluate(d, splits, grid, out, progress=None):
    out.mkdir(exist_ok=True,parents=True)
    d = d.set_index("activity_id",drop=False).copy()
    d["pIC50"] = d.pIC50.astype(float)
    if not d.index.is_unique or not np.isfinite(d.pIC50).all():
        raise ValueError("فعالیت یا شناسه نامعتبر است.")
    keys=[chemical_keys(s) for s in d.smiles_standardized]
    d["connectivity"]=[k[0] for k in keys]
    d["fp_key"]=[k[1] for k in keys]
    x = matrix(d.smiles_standardized)
    folds = []
    for o in range(5):
        subset = splits[splits.outer_fold==o]
        outer,*inner=[indices(d,subset[subset.inner_fold==j]) for j in [-1,0,1,2,3]]
        if sorted(np.concatenate([v for _,v in inner])) != sorted(outer[0]) or any(
                not set(a).issubset(outer[0]) for a,_ in inner):
            raise ValueError("تقسیم داخلی نامعتبر است.")
        folds.append((outer,inner))
    if sorted(np.concatenate([b for (_,b),_ in folds])) != list(range(len(d))):
        raise ValueError("پوشش آزمون کامل نیست.")
    splits.to_csv(out/"splits.csv",index=False)
    d.to_csv(out/"training.csv",index=False)
    log, results = [], []
    with threadpool_limits(limits=1):
        for o, ((a,b),inner) in enumerate(folds):
            if progress: progress(o)
            selected, auto = tune(d,x,inner,grid,log,o)
            test = d.iloc[b][["activity_id","publication_id","pIC50"]].copy()
            test["fold"] = o
            for name,cfg in {**selected,"Mean":BASE}.items():
                test[name] = predict(fit(x[a],d.iloc[a],cfg),x[b])
                test[name+"_config"] = cfg["configuration_id"]
            test["Auto"] = test[auto]
            test["selected"] = auto
            fps, threshold = domain(d.iloc[a].smiles_standardized)
            test["max_similarity"] = [max(DataStructs.BulkTanimotoSimilarity(fingerprint(s),fps)) for s in d.iloc[b].smiles_standardized]
            test["threshold"] = threshold
            test["supported"] = test.max_similarity >= threshold
            results.append(test)
            pd.DataFrame(log).to_csv(out/"search.csv",index=False)
        if progress: progress(5)
        selected, auto = tune(d,x,[outer for outer,_ in folds],grid,log,"development")
        pd.DataFrame(log).to_csv(out/"search.csv",index=False)
        pred = pd.concat(results)
        pred.to_csv(out/"predictions.csv",index=False)
        delta = ((pred.Auto-pred.pIC50).abs()-(pred.Mean-pred.pIC50).abs()).groupby(pred.publication_id).mean()
        boot = np.random.default_rng(SEED).choice(delta.to_numpy(),(10000,len(delta))).mean(axis=1)
        rows = []
        for label,sub in [("all",pred),("supported",pred[pred.supported])]:
            for name in [*FAMILIES,"Mean","Auto"]:
                if len(sub): rows.append(dict(scope=label,model=name,**metrics(sub,name)))
        pd.DataFrame(rows).to_csv(out/"metrics.csv",index=False)
        ref = d.smiles_standardized.iloc[0]
        cards = {}
        for name,cfg in {**selected,"Mean":BASE}.items():
            model = fit(x,d,cfg)
            cards[name] = dict(config=cfg, reference=float(predict(model,x[:1])[0]))
            save_weights(model,out,name)
        report = dict(models=cards,auto=auto,seed=SEED,threshold=domain(d.smiles_standardized)[1],
                      reference_smiles=ref,macro_difference=float(delta.mean()),ci95=np.percentile(boot,[2.5,97.5]).tolist(),
                      species="Agaricus bisporus",target="ChEMBL:CHEMBL3318",substrate="L-DOPA",
                      response="absolute pIC50", evaluation="internal nested 5x4 publication CV",
                      training_rows=len(d), sklearn=sklearn.__version__,rdkit=rdBase.rdkitVersion,
                      features="chiral Morgan R2 2048; variance>0; weighted scaling for Ridge/SVR",
                      training_hash=sha256_file(out/"training.csv"),split_hash=sha256_file(out/"splits.csv"))
        (out/"models.json").write_text(json.dumps(report,indent=2),encoding="utf-8")
        return report


def save_weights(model,out,name):
    mask,sc,m=model
    data = {"mask":mask}
    if sc:
        data.update(center=sc.mean_,scale=sc.scale_)
    if name=="Ridge":
        data.update(coef=m.coef_, intercept=m.intercept_)
    elif name=="SVR":
        data.update(support=m.support_vectors_, dual=m.dual_coef_[0],gamma=m._gamma, intercept=m.intercept_[0])
    elif name=="Mean":
        data.update(mean=m.constant_.item())
    else:
        trees=[]
        for est in m.estimators_:
            t=est.tree_
            trees.append(np.column_stack([t.children_left,t.children_right,t.feature,t.threshold,t.value[:,0,0]]))
        data.update(offsets=np.cumsum([0]+[len(t) for t in trees]),nodes=np.vstack(trees))
    np.savez_compressed(out/(name+".npz"),**data)


def reference_run(root,out):
    docs=root/"docs/workbench/protocol"
    d=pd.read_csv(docs/"cohort_manifest.csv")
    splits=pd.read_csv(docs/"split_membership.csv")
    grid=json.loads((root/"configs/hyperparameter_grid.json").read_text())
    evaluate(d,splits,grid,out,lambda i:print("block",i,flush=True))
    seal(out)
    return json.loads((out/"models.json").read_text())


def raw_score(weights_file, name, x):
    if name not in {*FAMILIES, "Mean"}:
        raise ValueError("مدل تک‌مولکولی شناخته نشد.")
    with np.load(weights_file,allow_pickle=False) as p:
        z=x[p["mask"]]
        if "scale" in p:
            z=(z-p["center"])/p["scale"]
        if name=="Ridge":
            return float(z@p["coef"]+p["intercept"])
        if name=="SVR":
            distance=((p["support"]-z)**2).sum(axis=1)
            return float(np.exp(-p["gamma"]*distance)@p["dual"]+p["intercept"])
        if name=="Mean":
            return float(p["mean"])
        nodes, offsets=p["nodes"],p["offsets"]
        values=[]
        for start,end in zip(offsets,offsets[1:]):
            tree=nodes[start:end]
            i=0
            for _ in range(len(tree)):
                left,right,j,t,v=tree[i]
                if left<0:
                    values.append(v)
                    break
                i=int(left if z[int(j)]<=t else right)
            else:
                raise ValueError("درخت نامعتبر است.")
        return float(np.mean(values))


def score(out, name, smiles):
    if name not in {*FAMILIES,"Mean"}:
        raise ValueError("فقط مدل‌های رگرسیون تک‌مولکولی قابل اجرا هستند.")
    smiles=smiles.strip()
    if not smiles or any(c.isspace() for c in smiles) or "|" in smiles:
        raise ValueError("یک SMILES منفرد با استریوشیمی مشخص وارد کنید.")
    s=standardize(smiles)
    if s["structure_status"]!="ok":
        raise ValueError(s["structure_status"])
    info=json.loads((out/"models.json").read_text())
    weights_file=out/(name+".npz")
    if sha256_file(out/"training.csv")!=info["training_hash"]:
        raise ValueError("نسخهٔ داده با مدل یکسان نیست.")
    card=info["models"][name]
    if sha256_file(weights_file)!=card["sha256"]:
        raise ValueError("فایل مدل تغییر کرده است.")
    ref=raw_score(weights_file,name,matrix([info["reference_smiles"]])[0])
    if not np.isclose(ref,card["reference"],atol=1e-6,rtol=0):
        raise ValueError("کنترل پیش‌بینی مرجع ناموفق بود.")
    canonical=s["smiles_standardized"]
    train=read_csv(out/"training.csv")
    samples=sorted(set(train.smiles_standardized))
    similarity=max(DataStructs.BulkTanimotoSimilarity(fingerprint(canonical),[fingerprint(t) for t in samples]))
    value=raw_score(weights_file,name,matrix([canonical])[0])
    if not np.isfinite(value):
        raise ValueError("خروجی عددی معتبر نیست.")
    return dict(model=name,input_smiles=smiles,standardized=canonical,pIC50=value,
                max_tanimoto=similarity,threshold=info["threshold"],supported=similarity>=info["threshold"],
                seen=canonical in samples,weight_sha256=card["sha256"],training_sha256=info["training_hash"],
                species=info["species"],substrate=info["substrate"],target=info["target"])


def seal(out):
    file=out/"models.json"
    info=json.loads(file.read_text())
    for name in info["models"]:
        info["models"][name]["sha256"]=sha256_file(out/(name+".npz"))
    file.write_text(json.dumps(info,indent=2),encoding="utf-8")
    for name in info["models"]:
        score(out,name,info["reference_smiles"])


def groups(df):
    # Connected components over standardized structure, connectivity and bit identity.
    parent={}
    def root(k):
        while parent[k]!=k:
            parent[k]=parent[parent[k]]
            k=parent[k]
        return k
    for s in sorted(set(df.smiles_standardized)):
        con,fp,_=chemical_keys(s)
        a,b="c:"+con,"f:"+fp
        parent.setdefault(a,a)
        parent.setdefault(b,b)
        parent[root(b)]=root(a)
    return [root("c:"+chemical_keys(s)[0]) for s in df.smiles_standardized]


def development_splits(d):
    def allocation(part,n,tag):
        counts=part.publication_id.value_counts()
        loads=[0]*n
        ng=[0]*n
        result={}
        for g in sorted(counts.index,key=lambda k:(-counts[k],hashlib.sha256(f"{SEED}|{tag}|{k}".encode()).hexdigest())):
            f=min(range(n),key=lambda i:(loads[i],ng[i],i))
            result[g]=f
            loads[f]+=counts[g]
            ng[f]+=1
        return part.publication_id.map(result)
    rows=[]
    def divide(pool,fold,idx,o,j):
        test=pool[fold==idx]
        train=pool[(fold!=idx)&~pool.leakage_group_id.isin(test.leakage_group_id)]
        for label,part in [("train",train),("outer_test" if j<0 else "validation",test)]:
            rows.extend((o,j,label,aid) for aid in sorted(part.activity_id))
        return train
    outer=allocation(d,5,"publication_outer")
    for o in range(5):
        train=divide(d,outer,o,o,-1)
        inner=allocation(train,4,f"publication_{o}_inner")
        for j in range(4):
            divide(train,inner,j,o,j)
    return pd.DataFrame(rows,columns=["outer_fold","inner_fold","role","activity_id"])


def training_data(out):
    import re
    d=read_csv(out/"observations.csv")
    valid=(d.target_species.eq("Agaricus bisporus") & d.target_id.eq("ChEMBL:CHEMBL3318")
           & d.substrate.eq("L-DOPA") & d.assay_format.eq("single protein format")
           & d.publication_doi.str.fullmatch(r"10\.\d{4,9}/[^\s|]+")
           & ~d.smiles_original.str.contains(r"\|",regex=True))
    data=d.loc[valid].copy().sort_values("activity_id")
    if data.publication_id.nunique()<10 or data.structure_id.nunique()<50:
        raise ValueError("دادهٔ واجد شرایط کم است. در هر بخش آموزش دست‌کم ۱۰ مقاله با DOI و ۵۰ گروه شیمیایی لازم است.")
    data["leakage_group_id"]=groups(data)
    return data


def train_project(project,root,rid,progress=None):
    out=verified(project,rid)
    d=training_data(out)
    grid_path=root/"configs/hyperparameter_grid.json"
    qc=next(r for r in project.read()["runs"] if r["run_id"]==rid)
    cfg=project.add_asset(grid_path.name,grid_path.read_bytes(),"configuration",source_label="Stage 3 frozen grid")
    params=dict(qc_run=rid,observations_sha256=sha256_file(out/"observations.csv"),seed=SEED,training_rows=len(d))
    run=project.begin_run("qsar_train",asset_ids=[a["asset_id"] for a in qc["input_assets"]]+[cfg["asset_id"]],parameters=params)
    try:
        dest=project.output_directory(run)
        splits=development_splits(d)
        evaluate(d,splits,json.loads(grid_path.read_text()),dest,progress)
        seal(dest)
        project.finish_run(run)
    except Exception as exc:
        project.finish_run(run,status="failed",error=str(exc))
        raise
    return run


def classifier(out,key,smiles,*,legacy_relative=False):
    from rdkit import Chem
    from scipy.special import expit,logit
    from .chemistry import ALLOWED_ATOMS
    import re
    meta=json.loads((out/"catalog.json").read_text())[key]
    path=out/(key+".npz")
    if sha256_file(path)!=meta["sha256"]:
        raise ValueError("فایل طبقه‌بندی تغییر کرده است.")
    s=smiles.strip()
    if not re.fullmatch(r"\S+(?:\s+\|[^|]*\|)?",s):
        raise ValueError("یک SMILES معتبر وارد کنید.")
    m=Chem.MolFromSmiles(s)
    if m is None:
        raise ValueError("ساختار نامعتبر است.")
    parts=[p for p in Chem.GetMolFrags(m,asMols=True) if any(a.GetAtomicNum()==6 for a in p.GetAtoms())]
    if len(parts)!=1 or {a.GetAtomicNum() for a in parts[0].GetAtoms()}-ALLOWED_ATOMS or s=="[C-]#N.[K+]":
        raise ValueError("ساختار خارج از دامنهٔ مدل است.")
    canonical=Chem.MolToSmiles(parts[0])
    relative=legacy_relative or bool(re.search(r"(?:\||,)r(?:[,:|])",s))
    mol=Chem.MolFromSmiles(canonical)
    if relative:
        for a in mol.GetAtoms():
            a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    fp=Chem.rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048,includeChirality=True).GetFingerprint(mol)
    native=raw_score(path,"RandomForestRegressor",np.asarray(fp,dtype=float))
    with np.load(path,allow_pickle=False) as p:
        cal=float(expit(p["coef"].item()*logit(np.clip(native,1e-6,1-1e-6))+p["bias"].item()))
        refs=[DataStructs.CreateFromBinaryText(row.tobytes()) for row in p["fps"]]
    sim=max(DataStructs.BulkTanimotoSimilarity(fp,refs))
    return dict(model=key,input_smiles=s,standardized=canonical,relative_unresolved=relative,
                score_native=native,score_calibrated=cal,max_tanimoto=sim,threshold=meta["threshold"],
                supported=sim>=meta["threshold"],weight_sha256=meta["sha256"],cohort=meta["cohort"],scope=meta["scope"])

