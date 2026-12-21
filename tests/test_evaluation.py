from pathlib import Path
import numpy as np
import pandas as pd
import pytest
from streamlit.testing.v1 import AppTest
from tyrosar.evaluation import measure,paired,validate
from tyrosar.study import paired_outcomes
from tyrosar.data_bank import review,suggest

ROOT=Path(__file__).resolve().parents[1]
BASE=ROOT/"results/evaluation9"


def test_publication_weight():
    d=pd.DataFrame(dict(publication_id=["A","A","B"],pIC50=[5,5,5],x=[5,5,7]))
    r=measure(d,"x")
    assert r["macro_MAE"]==1 and r["macro_RMSE"]==pytest.approx(np.sqrt(2))
    assert np.isnan(r["R2"]) and r["micro_MAE"]==pytest.approx(2/3)
    assert paired(pd.Series([1.,1.]))["low"]==1


def test_repeated_id():
    with pytest.raises(ValueError,match="Incomplete"):
        validate(pd.DataFrame({"activity_id":["x","x"]}),pd.DataFrame({"cohort_C1":[True]},index=["x"]),None,"C1")


def test_first_duplicate_retained():
    data=pd.DataFrame(dict(SMILES=["CCO"]*2,value=["200","0.2"],unit=["nM","uM"],
        target_id=["DEMO"]*2,target_species=["Demo"]*2,assay_format=["single protein format"]*2,
        assay_context_id=["context"]*2,endpoint=["IC50"]*2))
    for label in ["first","second","third"]:
        assert list(review(data,suggest(data.columns),None,label)[0].status)==["retained","duplicate"]


def test_participant_pair():
    plan=pd.DataFrame([dict(participant_slot="X",stratum="test",period1_condition="app",period1_form="A",
                            period2_condition="reference",period2_form="B")])
    data=pd.DataFrame([dict(participant_slot="X",stratum="test",period=i,condition=c,form=f,task_id="T"+str(t),
        correct_completion=not (i==2 and t==1),timeout=False,elapsed_seconds=60,critical_error_count=0,
        hardware_id="test",excluded_from_analysis=False) for i,c,f in [(1,"app","A"),(2,"reference","B")] for t in range(1,5)])
    frame,results=paired_outcomes(data,plan)
    assert len(frame)==1 and results["seconds"]["delta"]==-105 and results["completion"]["delta"]==0.25
    with pytest.raises(ValueError):
        paired_outcomes(data.iloc[:-1],plan)


def test_eval_ui():
    app=AppTest.from_file(str(ROOT/"app.py"),default_timeout=45)
    app.query_params["workspace"]="evaluation"
    app.run()
    assert not app.exception and not app.error
    if BASE.exists():
        assert len(app.dataframe)>=4
    else:
        assert app.info


@pytest.mark.skipif(not BASE.exists(),reason="Research data omitted")
def test_real_coverage():
    m=pd.read_csv(BASE/"metrics.csv")
    f=m[(m.scope=="all")&(m.model=="Auto")]
    assert len(f)==3 and f.n.eq(527).all() and f.papers.eq(61).all()
    qc=pd.read_csv(BASE/"mapping.csv")
    assert len(qc)==982 and qc.filter(like="_match").all().all() and qc.sampled.sum()==46
    assert len(pd.read_csv(BASE/"review_queue.csv").publication_id.unique())==10
    for cohort in ["C2","C3"]:
        for i in range(5):
            grid=pd.read_csv(BASE/f"grid_{cohort}_{i}.csv")
            assert len(grid)==20 and grid.score.notna().all()
