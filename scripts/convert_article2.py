"""One-time conversion of four audited bundles in the pinned Article 2 environment."""
from pathlib import Path
import sys,hashlib,json
import joblib,numpy as np,pandas as pd,sklearn
from rdkit import DataStructs
from tyrosar.qsar import classifier
ROOT=Path(__file__).resolve().parents[1]
src=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(src))
from score_smiles import mol_fp,score_frame
assert sklearn.__version__=="1.9.0"
out=ROOT/"results/article2_models"
out.mkdir(exist_ok=True)
catalog={}
for row in pd.read_csv(ROOT/"configs/article2_hashes.csv").itertuples():
    path=src/"models"/(row.name+".joblib")
    if hashlib.sha256(path.read_bytes()).hexdigest()!=row.sha256:
        raise ValueError("Bundle mismatch")
    b=joblib.load(path)
    pipe=b["pipeline"]
    trees=[]
    for est in pipe["classifier"].estimators_:
        t=est.tree_
        trees.append(np.column_stack([t.children_left,t.children_right,t.feature,t.threshold,t.value[:,0,1]]))
    fps=np.vstack([np.frombuffer(DataStructs.BitVectToBinaryText(mol_fp(s,status)),dtype=np.uint8)
                   for s,status in zip(b["reference_smiles"],b["reference_stereo_status"])])
    file=out/(row.model_id+".npz")
    np.savez_compressed(file,nodes=np.vstack(trees),offsets=np.cumsum([0]+[len(t) for t in trees]),
                        mask=pipe["variance"].get_support(),fps=fps,coef=b["calibrator"].coef_,bias=b["calibrator"].intercept_)
    full=row.name.endswith("_all_data")
    saved=pd.read_csv(src/"outputs"/("historical_candidate_rescoring.csv" if full else "heldout_predictions.csv"))
    saved=saved[saved["model_cohort" if full else "cohort"]==b["cohort"]]
    if not full:
        saved=saved[saved.stereo_interpretation=="supplied_graph_stereo"].rename(columns={"model_smiles":"SMILES"})
    saved=saved.dropna(subset=["score_native"]).head(10).reset_index(drop=True)
    assert len(saved)>0
    ref=score_frame(saved[["SMILES"]],b)
    meta=dict(cohort=b["cohort"],scope=b["fit_scope"],threshold=float(b["AD_threshold"]),
              sha256=hashlib.sha256(file.read_bytes()).hexdigest(),original_sha256=row.sha256,
              n_fit=len(fps),reference=saved.SMILES[0],expected=float(saved.score_calibrated[0]))
    catalog[row.model_id]=meta
    index=out/"catalog.json"
    index.write_text(json.dumps(catalog,indent=2))
    vals=pd.DataFrame([classifier(out,row.model_id,s) for s in saved.SMILES])
    for key in ["score_native","score_calibrated"]:
        np.testing.assert_allclose(vals[key],saved[key],atol=1e-6,rtol=0)
        np.testing.assert_allclose(vals[key],ref[key],atol=1e-6,rtol=0)
    np.testing.assert_allclose(vals.max_tanimoto,ref.nearest_training_Tanimoto,atol=1e-8)
    meta["checked"]=len(vals)
    index.write_text(json.dumps(catalog,indent=2))
    print(row.model_id,len(vals))

