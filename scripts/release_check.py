"""Offline application smoke test. No network calls, participant data or private paths in the report."""
from pathlib import Path
import argparse
import io
import json
import math
import os
import platform
import sys
import tempfile
import zipfile
from datetime import datetime,timezone

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
from tyrosar.project_store import ProjectStore,sha256_file
from tyrosar.data_bank import assess,parse_csv
from tyrosar.evidence import record
from tyrosar import __version__
import pandas as pd


def require(condition,name):
    if not condition:
        raise RuntimeError(name)


def example(parent):
    p=ProjectStore.create(parent,"پروژه نمونه آموزشی")
    src=ROOT/"data/examples/windows_demo.csv"
    a=p.add_asset("داده تمرینی.csv",src.read_bytes(),"dataset")
    rid=assess(p,a["asset_id"])
    chart=record(p,(ROOT/"data/examples/series/Demo RMSD.csv").read_bytes())
    p.save_details(notes="آزمون محلی با داده ساختگی",view_settings={"species":"demo"})
    return p,rid,chart


def check():
    result=dict(version=__version__,utc=datetime.now(timezone.utc).isoformat(),
        system=platform.system(),release=platform.release(),arch=platform.machine(),
        processor=platform.processor(),logical_cpu=os.cpu_count(),python=platform.python_version(),
        input_sha256=sha256_file(ROOT/"data/examples/windows_demo.csv"))
    with tempfile.TemporaryDirectory() as tmp:
        parent=Path(tmp)/"پوشه آزمایش با فاصله"
        p,rid,chart=example(parent)
        stale=p.read()["project_id"]
        with zipfile.ZipFile(io.BytesIO(p.export_zip())) as z:
            require(z.testzip() is None,"archive")
            z.extractall(parent/"باز کردن مجدد")
        q=ProjectStore(parent/"باز کردن مجدد"/p.root.name)
        require(q.read()["project_id"]==stale and q.read()["view_settings"]["species"]=="demo","restore")
        require(all(a["status"]=="verified" for a in q.verify_assets()),"assets")
        q.export_zip()
        table=pd.read_csv(q.output_directory(rid)/"row_audit.csv")
        require(table.status.tolist()==["retained","duplicate","retained","excluded","excluded"],"row QC")
        values=table.loc[table.status=="retained","pIC50_calculated"].tolist()
        require(len(values)==2 and all(abs(x-(9-math.log10(n)))<1e-8 for x,n in zip(values,[500,2500])),"units")
        with zipfile.ZipFile(q.output_directory(chart)/"plot.zip") as z:
            require(z.testzip() is None and {"data.csv","plot.py","figure.png","settings.json"}<=set(z.namelist()),"plot")
        try:
            parse_csv(b"SMILES,SMILES\nCCO,CCO")
        except ValueError:
            result["invalid_csv_rejected"]=True
        else:
            raise RuntimeError("invalid input accepted")
        result.update(statuses=table.status.tolist(),pIC50=values,archive_reopened=True,plot_export=True)
        models=ROOT/"results/qsar_v1"
        if (models/"models.json").is_file():
            from tyrosar.qsar import score
            info=json.loads((models/"models.json").read_text())
            got=score(models,"RandomForestRegressor",info["reference_smiles"])
            require(abs(got["pIC50"]-info["models"]["RandomForestRegressor"]["reference"])<=1e-6,"model prediction")
            result["model_control"]=got["pIC50"]
        else:
            result["model_control"]="research weights absent"
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    args.output.write_text('{"status":"started"}')
    report=check()
    report["status"]="passed"
    args.output.write_text(json.dumps(report,indent=2),encoding="utf-8")
    print("TyroSAR offline checks passed on",report["system"])
