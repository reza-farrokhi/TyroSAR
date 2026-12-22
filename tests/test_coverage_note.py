import json
import pytest
from tyrosar.model_ui import coverage_note

@pytest.mark.parametrize("sim,inside", [(0,False),(.499999,False),(.5,True),(.500001,True),(1,True)])
def test_domain(sim,inside):
    result=dict(max_tanimoto=sim,threshold=.5,supported=inside)
    note=json.loads(json.dumps(coverage_note(result)))
    assert note["structural_domain"]==("inside" if inside else "outside")
    assert note["similarity_margin"]==sim-.5
    assert not note["confidence_estimated"]
    assert bool(note["overlap_fa"])==(sim==1)
    if sim==1:
        assert "آزمون مستقل" in coverage_note(dict(result,seen=True))["overlap_fa"]

@pytest.mark.parametrize("sim", [float("nan"),1.1,-.01,.1])
def test_bad_domain(sim):
    with pytest.raises(ValueError):
        coverage_note(dict(max_tanimoto=sim,threshold=.5,supported=True))

