import csv
import io
import subprocess
import sys
import zipfile
from pathlib import Path
import pytest
from streamlit.testing.v1 import AppTest
from tyrosar.evidence import parse, package
from tyrosar.project_store import ProjectStore

ROOT=Path(__file__).resolve().parents[1]
DEMO=ROOT/"data/examples/series"
REAL=ROOT/"results/evidence"


@pytest.mark.parametrize("column,value",[("value","NaN"),("value","-1"),("x","0"),
    ("unit","kcal/mol"),("method","different"),("reference",""),("metric","RMSF")])
def test_bad_row(column,value):
    raw=(DEMO/"Demo RMSD.csv").read_bytes()
    rows,_=parse(raw)
    rows[1][column]=value
    buf=io.StringIO()
    writer=csv.DictWriter(buf,fieldnames=rows[0].keys())
    writer.writeheader()
    writer.writerows(rows)
    with pytest.raises(ValueError):
        parse(buf.getvalue().encode())


def test_independent_replot(tmp_path):
    for p in DEMO.glob("*.csv"):
        png,z=package(p.read_bytes())
        assert png[:4]==bytes([137,80,78,71])
        with zipfile.ZipFile(io.BytesIO(z)) as archive:
            assert archive.read("data.csv")==p.read_bytes()
            archive.extractall(tmp_path)
    (tmp_path/"figure.png").unlink()
    subprocess.run([sys.executable,"plot.py"],cwd=tmp_path,check=True)
    assert (tmp_path/"figure.png").read_bytes()==png


@pytest.mark.skipif(not REAL.exists(),reason="Historical results in research package")
def test_past_results():
    assert sorted(len(parse(f.read_bytes())[0]) for f in REAL.glob("*.csv"))==[2,5,5,5,16,22]
    rows,meta=parse((REAL/"Legacy MD 1.csv").read_bytes())
    assert meta["axis"]=="system" and next(r for r in rows if r["x"]=="RL-10")["value"]=="0.183"
    for p in REAL.glob("*.csv"):
        assert package(p.read_bytes())[1]


def test_evidence_project(tmp_path):
    project=ProjectStore.create(tmp_path,"مقایسه")
    app=AppTest.from_file(str(ROOT/"app.py"),default_timeout=45)
    app.query_params["workspace"]="evidence"
    app.query_params["project"]=str(project.root)
    app.run()
    app.selectbox(key="ev_main").set_value("Demo RMSD").run()
    app.selectbox(key="ev_other").set_value("Demo RMSF").run()
    app.button(key="ev_save0").click().run()
    assert not app.exception and not app.error
    run=project.read()["runs"][-1]
    assert run["status"]=="completed"
    assert (project.output_directory(run["run_id"])/"plot.zip").exists()
