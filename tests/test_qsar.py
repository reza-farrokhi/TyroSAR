from pathlib import Path
import json
import numpy as np
import pandas as pd
import pytest
from streamlit.testing.v1 import AppTest
from tyrosar.qsar import (fit,predict,save_weights,raw_score,weights,indices,score,classifier,development_splits)
from tyrosar.project_store import ProjectStore

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/"results/qsar_v1"
full=pytest.mark.skipif(not (OUT/"models.json").exists(),reason="Research data in full package")


@pytest.mark.parametrize("kind",["Mean","Ridge","RandomForestRegressor","SVR"])
def test_serialized_prediction_matches_sklearn_on_new_inputs(kind,tmp_path):
    rng=np.random.default_rng(42)
    x=rng.integers(2,size=(60,24)).astype(float)
    x[:,1]=0
    d=pd.DataFrame({"pIC50":rng.normal(5,1,50),"publication_id":["a"]*40+["b"]*10})
    w=weights(d.publication_id)
    assert w[:40].sum()==pytest.approx(w[40:].sum())
    cfg={"family":kind,"parameters":{"n_estimators":12,"random_state":42} if kind=="RandomForestRegressor" else {}}
    bundle=fit(x[:50],d,cfg)
    save_weights(bundle,tmp_path,kind)
    y=[raw_score(tmp_path/(kind+".npz"),kind,row) for row in x[50:]]
    np.testing.assert_allclose(y,predict(bundle,x[50:]),atol=1e-6)


def test_leakage_rejected():
    d=pd.DataFrame({"publication_id":["p","q"],"leakage_group_id":["g","g"]},index=["a","b"])
    with pytest.raises(ValueError,match="leakage_group_id"):
        indices(d,pd.DataFrame({"role":["train","outer_test"],"activity_id":["a","b"]}))


@full
def test_split_reconstruction_and_coverage():
    d=pd.read_csv(OUT/"training.csv")
    rebuilt=development_splits(d)
    frozen=pd.read_csv(ROOT/"docs/workbench/protocol/split_membership.csv")
    assert set(map(tuple,rebuilt.values))==set(map(tuple,frozen[rebuilt.columns].values))
    pred=pd.read_csv(OUT/"predictions.csv")
    assert pred.activity_id.is_unique and set(pred.activity_id)==set(d.activity_id)
    assert pred.publication_id.nunique()==61 and len(pred)==527
    assert np.isfinite(pred[["Auto","Mean","Ridge","SVR","RandomForestRegressor"]]).all().all()


@full
def test_real_models_and_ui(tmp_path):
    info=json.loads((OUT/"models.json").read_text())
    for name in info["models"]:
        assert score(OUT,name,info["reference_smiles"])["seen"]
    with pytest.raises(ValueError):
        score(OUT,"M01","CCO")
    other=ROOT/"results/article2_models"
    for key,meta in json.loads((other/"catalog.json").read_text()).items():
        result=classifier(other,key,meta["reference"])
        assert "pIC50" not in result
        assert result["score_calibrated"]==pytest.approx(meta["expected"],abs=1e-6)
    p=ProjectStore.create(tmp_path,"مدل")
    app=AppTest.from_file(str(ROOT/"app.py"),default_timeout=45)
    app.query_params["workspace"]="models"
    app.query_params["project"]=str(p.root)
    app.run()
    for name in ["SVR","M02"]:
        app.selectbox(key="qsar_choice").set_value(name).run()
        app.button(key="score_qsar").click().run()
        assert not app.exception and not app.error
    assert [r["status"] for r in p.read()["runs"]]==["completed","completed"]

