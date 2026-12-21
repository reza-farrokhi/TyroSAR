import json
from pathlib import Path
import pytest
from streamlit.testing.v1 import AppTest
from tyrosar.reference import verify,tables

ROOT=Path(__file__).resolve().parents[1]
BASE=ROOT/"results/article2_reference"
research=pytest.mark.skipif(not BASE.exists(),reason="Research data omitted")


def test_integrity(tmp_path):
    (tmp_path/"manifest.json").write_text(json.dumps({"input.csv":{"sha256":"wrong"}}))
    (tmp_path/"input.csv").write_text("changed")
    with pytest.raises(ValueError):
        verify(tmp_path)


def test_reference_view():
    app=AppTest.from_file(str(ROOT/"app.py"),default_timeout=70)
    app.query_params["workspace"]="reference"
    app.run()
    assert not app.exception and not app.error
    if BASE.exists():
        app.button(key="article2_audit").click().run()
        assert not app.error and not app.exception and app.success
        assert app.session_state["article2_export"].startswith(b"PK")
    else:
        assert app.info


@research
def test_state_identity():
    data=tables(BASE)
    md=data["preflight"].set_index("alias")
    assert md.loc["R3A","formal_charge"]==-1
    assert md.loc["R3A","state_id"].endswith("__s02")
    assert data["candidates"].set_index("role").loc["lead2","state"].endswith("__s01")
    assert not md.production_MD_executed.any()
    assert len(data["docking"])==22 and data["docking"].error.max()<1e-9
    assert len(data["metrics"])==24 and data["metrics"].error.max()<1e-9
