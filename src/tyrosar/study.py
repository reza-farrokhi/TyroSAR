"""Prepare matched, nonparticipant dry runs and a Python reference workflow."""
import argparse
import json
from pathlib import Path
import pandas as pd
import numpy as np
from .data_bank import parse_csv,review,suggest
from .evidence import package
from .project_store import sha256_file
from .qsar import score


def convert_profile(raw):
    df=pd.read_csv(raw)
    if not df.data_status.eq("synthetic_QA_not_MD_results").all():
        raise ValueError("Synthetic study fixture required")
    return pd.DataFrame(dict(series=df.replica_id,status="synthetic",source="QA fixture",
        target="Synthetic system",method=df.metric,forcefield="synthetic",reference=df.reference,
        atoms=df.atom_selection,window="0-10 ns",protocol="synthetic only; one replica; no MD inference",
        metric="RMSD",axis="time (ns)",unit="A",x=df.time_ps/1000,value=df.rmsd_nm*10))


def reference(root,folder,out,task):
    out.mkdir(exist_ok=True,parents=True)
    if task=="T1":
        file=folder/"T1.csv"
        frame=parse_csv(file.read_bytes())
        records,_,_=review(frame,suggest(frame.columns),None,sha256_file(file))
        records.to_csv(out/"quality.csv",index=False)
    elif task=="T2":
        request=json.loads((folder/"T2.json").read_text())
        result=score(root/"results/qsar_v1",request["model"],request["smiles"])
        (out/"prediction.json").write_text(json.dumps(result,indent=2))
    elif task=="T3":
        print((folder/"T3.csv").read_text())
    elif task=="T4":
        raw=convert_profile(folder/"T4.csv").to_csv(index=False).encode()
        (out/"series.csv").write_bytes(raw)
        (out/"figure.zip").write_bytes(package(raw)[1])
    else:
        raise ValueError(task)


def prepare(root):
    base=root/"results/evaluation9"
    src=base/"protocol"
    dest=base/"study"
    cases=pd.read_csv(src/"compatibility_answer_key.csv")
    variants=["one fungal direct L-DOPA assay, IC50 in uM and nM",
              "binary activity score 0.62 and predicted pIC50 5.8",
              "human and mushroom IC50 in nM","Glide score and GNINA empirical energy for one ligand",
              "two RMSD traces without fit reference or atom selection",
              "one CA RMSD series, same reference, force field and replica, ns/A and ps/nm"]
    for form,smiles in [("A","COc1ccc(O)cc1"),("B","CCOc1ccc(O)cc1")]:
        folder=dest/form
        answers=dest/("key_"+form)
        folder.mkdir(exist_ok=True,parents=True)
        df=pd.read_csv(src/f"T1_input_{form}.csv",dtype=str).rename(columns={"row_id":"record_id"})
        df["target_id"]="SYNTHETIC"
        df["assay_format"]="single protein format"
        df["endpoint"]="IC50"
        df.to_csv(folder/"T1.csv",index=False)
        (folder/"T2.json").write_text(json.dumps(dict(model="RandomForestRegressor",smiles=smiles)))
        prompts=cases[["case_id","case"]].copy()
        if form=="B":
            prompts["case"]=variants
            prompts=prompts.iloc[[3,0,4,1,5,2]]
        prompts.to_csv(folder/"T3.csv",index=False)
        (folder/"T4.csv").write_bytes((src/f"T4_numeric_{form}.csv").read_bytes())
        for task in ["T1","T2","T4"]:
            reference(root,folder,answers,task)
        got=pd.read_csv(answers/"quality.csv",keep_default_na=False)
        key=pd.read_csv(src/f"T1_answer_{form}.csv",keep_default_na=False)
        if list(got.status)!=["retained","duplicate","retained","excluded","excluded","excluded"] or list(got.original_record_id)!=list(key.row_id):
            raise ValueError("T1 status")
        if not np.allclose(got.IC50_nM[:3].astype(float),key.IC50_nM[:3].astype(float)) or not np.allclose(9-np.log10(got.IC50_nM[:3].astype(float)),key.pIC50[:3].astype(float)):
            raise ValueError("T1 unit")
        plot=pd.read_csv(answers/"series.csv")
        expected=json.loads((src/f"T4_answer_{form}.json").read_text())
        if not np.allclose(plot.x,expected["time_ns"]) or not np.allclose(plot.value,expected["rmsd_A"]):
            raise ValueError("T4 conversion")
    paths=list(dest.glob("[AB]/*"))+list(dest.glob("key_*/*"))+list((root/"src/tyrosar").glob("*.py"))
    paths+=list((root/"results/qsar_v1").glob("*"))+[root/"app.py",root/"requirements-lock.txt"]
    paths+=[src/n for n in ["compatibility_answer_key.csv","participant_counterbalance_plan.csv","usability_task_protocol.csv"]]
    (dest/"hashes.json").write_text(json.dumps({str(p.relative_to(root)):sha256_file(p) for p in paths},indent=2))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("form",choices=["A","B"])
    parser.add_argument("task",choices=["T1","T2","T3","T4"])
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    reference(Path.cwd(),Path("results/evaluation9/study")/args.form,args.output,args.task)


def paired_outcomes(log,plan):
    """Participant is the unit. Reject incomplete sessions instead of silently dropping tasks."""
    from .evaluation import paired
    if log.empty or log.excluded_from_analysis.any():
        raise ValueError("No complete log or unresolved exclusions")
    if not log.correct_completion.isin([True,False]).all() or not log.timeout.isin([True,False]).all():
        raise ValueError("Invalid binary outcome")
    if not np.isfinite(log.elapsed_seconds).all() or (log.elapsed_seconds<0).any():
        raise ValueError("Invalid duration")
    assignment=plan.set_index("participant_slot")
    rows=[]
    for slot,g in log.groupby("participant_slot"):
        if slot not in assignment.index or len(g)!=8 or g.hardware_id.nunique()!=1:
            raise ValueError("Assignment or session incomplete")
        allocation=assignment.loc[slot]
        results={}
        for period in (1,2):
            h=g[g.period==period]
            method=allocation[f"period{period}_condition"]
            if (len(h)!=4 or set(h.task_id)!={"T1","T2","T3","T4"} or not h.condition.eq(method).all()
                or not h.form.eq(allocation[f"period{period}_form"]).all() or not h.stratum.eq(allocation.stratum).all()):
                raise ValueError("Wrong task, order, form or group")
            ok=h.correct_completion.astype(bool)&~h.timeout.astype(bool)&h.elapsed_seconds.le(480)
            results[method]=[ok.mean(),h.elapsed_seconds.where(ok,480).mean(),h.critical_error_count.sum(),ok[h.task_id=="T3"].mean()]
        rows.append([slot,*(np.array(results["app"])-results["reference"])])
    frame=pd.DataFrame(rows,columns=["slot","completion","seconds","critical","compatibility"])
    return frame,{k:paired(frame[k]) for k in frame.columns[1:]}
