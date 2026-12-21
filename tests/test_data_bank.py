import io
import json
from pathlib import Path
import zipfile

import pandas as pd
import pytest
from streamlit.testing.v1 import AppTest
from tyrosar.data_bank import parse_csv, suggest, review, assess, compare, verified, read_csv
from tyrosar.project_store import ProjectStore, ProjectError, register_reference_inputs

ROOT = Path(__file__).resolve().parents[1]


def fixture(**updates):
    return dict(dict(SMILES="CCO", IC50="1", unit="µM", relation="=", endpoint="IC50",
                     target_id="T", species="Agaricus bisporus", assay_id="context",
                     assay_format="single protein format", substrate="L-DOPA", doi="10.0000/example"), **updates)


def check(*rows):
    df = pd.DataFrame(rows).fillna("")
    return review(df, suggest(df.columns), "", "fixture")


def test_equivalence_and_row_accounting():
    rows, obs, groups = check(fixture(), fixture(SMILES="OCC", IC50="1000", unit="nM"),
                              fixture(IC50="1e-6", unit="M"), fixture(IC50="1", unit="uM"))
    assert len(obs) == 1 and obs.iloc[0].pIC50 == pytest.approx(6)
    assert rows.original_unit.tolist() == ["µM", "nM", "M", "uM"]
    assert rows.IC50_nM.tolist() == [1000]*4
    assert len(json.loads(obs.iloc[0].source_record_ids)) == 4
    assert groups.iloc[0].duplicates == 3


@pytest.mark.parametrize("changes,reason", [
    ({"SMILES":"!bad"}, "invalid_smiles"), ({"SMILES":""}, "outside_organic_small_molecule_scope"),
    ({"IC50":"0"}, "invalid_activity"), ({"IC50":"-1"}, "invalid_activity"),
    ({"IC50":"NaN"}, "invalid_activity"), ({"IC50":">20"}, "nonexact_activity"),
    ({"relation":"<"}, "nonexact_activity"), ({"relation":""}, "missing_relation"),
    ({"unit":"mM"}, "unknown_or_missing_unit"), ({"endpoint":"Ki"}, "unsupported_endpoint"),
    ({"pIC50":"8"}, "pic50_mismatch"), ({"assay_id":""}, "unresolved_assay_context"),
    ({"assay_format":"cell-based format"}, "not_direct_single_protein_format")])
def test_bad_row_cannot_eliminate_good_row(changes, reason):
    audit, obs, _ = check(fixture(), fixture(**changes))
    assert len(obs) == 1
    assert reason in audit.iloc[1].reason


def test_conflicts_and_domain_boundaries():
    audit, obs, groups = check(fixture(), fixture(IC50="2"), fixture(species="Homo sapiens"),
                               fixture(substrate="L-tyrosine"), fixture(substrate="unknown"))
    assert set(audit.reason.iloc[:2]) == {"conflicting_activity_within_context"}
    assert len(obs) == 3 and len(groups) == 4


def test_custom_columns_semicolon_and_bom():
    raw = "\ufeffstructure;quantity;target;species;assay_id;format\nCCO;1;T;S;A;single protein format\n".encode()
    frame = parse_csv(raw,";")
    mapping = dict(suggest(frame.columns), SMILES="structure", value="quantity")
    assert review(frame,mapping,"M","fixture")[1].iloc[0].pIC50 == pytest.approx(0)
    with pytest.raises(ValueError):
        review(frame,mapping,"","fixture")


@pytest.mark.parametrize("text",["x,x\n1,2", "a,b\n1", "a,b", "a,b\n1,2,3", "a,b\n1,\"oops"])
def test_malformed_csv_is_not_silently_truncated(text):
    with pytest.raises(ValueError):
        parse_csv(text.encode())


def test_overlaps_persistence_and_corruption(tmp_path):
    p = ProjectStore.create(tmp_path, "آزمون")
    def add(rows):
        f = p.add_asset("assay.csv", pd.DataFrame(rows).to_csv(index=False).encode(), "dataset")
        return assess(p, f["asset_id"])
    a = add([fixture(), fixture(SMILES="CCN", doi="")])
    b = add([fixture(SMILES="OCC", doi="https://doi.org/10.0000/EXAMPLE"), fixture(SMILES="CCC", doi="")])
    with pytest.raises(ValueError):
        compare(p, a, a)
    c = compare(p, a, b)
    target = tmp_path / "باز کردن"
    with zipfile.ZipFile(io.BytesIO(p.export_zip())) as z:
        z.extractall(target)
    moved = ProjectStore(target/p.root.name)
    out = verified(moved,c,"dataset_overlap")
    report = json.loads((out/"overlap.json").read_text())
    assert report["counts"]["paper_keys"]["shared"] == report["counts"]["structure_id"]["shared"] == 1
    assert report["unknown_source_rows"] == [1,1]
    assert moved.verified_output() is None
    (out/"matches.csv").write_bytes(b"edited")
    with pytest.raises(ProjectError):
        verified(moved,c,"dataset_overlap")


def test_failed_intake_is_preserved(tmp_path):
    p = ProjectStore.create(tmp_path, "bad")
    f = p.add_asset("bad.csv", b"a,b\n1,2", "dataset")
    with pytest.raises(ValueError):
        assess(p,f["asset_id"])
    assert p.read()["runs"][0]["status"] == "failed"
    assert p.asset_path(f["asset_id"]).read_bytes() == b"a,b\n1,2"


@pytest.mark.skipif(not (ROOT/"data/raw/tyrosinase_assay_records.csv").exists(), reason="Requires full local reference package")
def test_reference_and_real_ui(tmp_path):
    p = ProjectStore.create(tmp_path, "مرجع")
    app = AppTest.from_file(str(ROOT/"app.py"),default_timeout=70)
    app.query_params["project"] = str(p.root)
    app.query_params["workspace"] = "bank"
    app.run()
    assert not app.exception
    app.button(key="qc_reference").click().run()
    assert not app.exception and not app.error
    rid = p.read()["runs"][-1]["run_id"]
    out = verified(p,rid)
    rows = read_csv(out/"row_audit.csv")
    obs = read_csv(out/"observations.csv")
    baseline = read_csv(ROOT/"results/pilot_v1/activities.csv")
    assert len(rows)==1635 and len(obs)==1093
    assert set(obs.activity_id)==set(baseline.activity_id)
    c1 = obs[(obs.target_species=="Agaricus bisporus") & (obs.substrate=="L-DOPA")]
    assert len(c1)==527 and c1.structure_id.nunique()==472
    app.button(key="use_"+rid).click().run()
    assert not app.exception and not app.error
    exported = [a for a in p.read()["assets"] if a["name"].startswith("QC_")][0]
    assert read_csv(p.asset_path(exported["asset_id"])).domain_id.nunique()==1


def test_synthetic_project_to_explorer(tmp_path):
    p = ProjectStore.create(tmp_path, "portable")
    app = AppTest.from_file(str(ROOT/"app.py"),default_timeout=70)
    app.query_params["project"] = str(p.root)
    app.query_params["workspace"] = "bank"
    app.run()
    app.button(key="qc_demo").click().run()
    assert not app.exception and not app.error
    rid = p.read()["runs"][-1]["run_id"]
    app.button(key="use_"+rid).click().run()
    app.radio(key="workspace_view").set_value("projects").run()
    selected = next(a["asset_id"] for a in p.read()["assets"] if a["name"].startswith("QC_"))
    app.selectbox(key="workspace_analyze_dataset").set_value(selected).run()
    app.button(key="workspace_analyze").click().run()
    assert not app.exception and not app.error
    assert len(read_csv(p.verified_output()/"activities.csv")) == 3
    app.radio(key="workspace_view").set_value("explorer").run()
    assert not app.exception and not app.error
    assert len(app.tabs) >= 9

