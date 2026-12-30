"""Run in the unmodified TyroSAR 0.10.0 root. Source data remain read-only."""
from pathlib import Path
import pandas as pd
import json,hashlib
from rdkit import Chem
from tyrosar.chemistry import standardize

out=Path(__file__).resolve().parent
raw=Path("data/raw")
study=Path("results/article2_reference")
p=Path("results/evaluation9/protocol")
unit="10.1016/j.ejmech.2017.09.059"
review="10.1016/j.bmc.2018.05.042"
extra="10.1016/j.ejmech.2018.07.007"
cur="10.1016/j.ejmech.2019.111704"
coum="10.1016/j.bioorg.2017.08.002"
orig="10.3390/molecules18043948"
def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()
rawfile=raw/"tyrosinase_raw_provenance.csv"
doc=raw/"chembl_document_refs_enriched.json"
refs=json.loads(doc.read_text())
r=pd.read_csv(rawfile,low_memory=False)
r["source_doi"]=r.document_chembl_id.map({k:str(v["doi"]).lower() for k,v in refs.items()})
s=r[r.source_doi.isin([unit,review,extra,cur])].copy()
assert len(s)==16 and s.measurement_id.is_unique
d=pd.read_csv(p/"cohort_manifest.csv")
s=s.merge(d[["source_measurement_ids","activity_id","cohort_C1","cohort_C2","cohort_C3","structure_id","substrate"]],left_on="measurement_id",right_on="source_measurement_ids",validate="1:1")
assert len(s)==16 and s.cohort_C1.sum()==14
assert all(standardize(row.SMILES)["structure_id"]==row.structure_id for row in s.itertuples())
s["primary_doi"]=s.source_doi.map({unit:unit,cur:orig,review:coum,extra:coum})
# Graphs independently encoded from the compound designations. Do not assign unspecified stereochemistry.
graphs={"7j":"O=c1oc2ccccc2cc1C1=NN(c2nc(-c3ccc(Br)cc3)cs2)C(c2cc(OC)c(OCc3ccccc3)cc2)C1",
"3d":"O=C1C(=Cc2ccc(O)cc2)CCC1=Cc1c(O)cc(O)cc1",
"4f":"COc1ccc(NC(=S)NC(=O)CCCC)cc1","kojic":"OCC1=CC(=O)C(O)=CO1"}
def canonical(smi):
    return Chem.MolToSmiles(Chem.MolFromSmiles(smi),isomericSmiles=False)
lookup={canonical(v):k for k,v in graphs.items()}
s["graph_match"]=s.SMILES.map(lambda x:lookup.get(canonical(x),""))
assert s.graph_match.value_counts().to_dict()=={"":9,"kojic":3,"7j":2,"3d":1,"4f":1}
s["source_label"]=""
s["source_number"]=""
s["source_unit"]=""
s["action"]=""
s["match_key"]=""
table={"4a":19.658,"4b":10.079,"4c":16.599,"4d":7.986,"4e":6.461,"4f":1.568,"4g":7.750,"4h":19.537,"4i":2.316,"4j":3.371,"kojic":16.051}
for i,row in s.iterrows():
    if row.source_doi==unit:
        label,number=next((k,v) for k,v in table.items() if abs(v*1000-row.IC50_nM)<1e-6)
        if row.graph_match: assert label==row.graph_match
        u="mM (text extraction; unresolved)"
        action="hold_unit_check_no_rescaling"
    else:
        label=row.graph_match
        number={"7j":0.00458,"kojic":16.84,"3d":1.74}[label]
        assert abs(number*1000-row.IC50_nM)<1e-6
        u="uM"
        action="trace_primary_pending_stereo" if label=="3d" else "collapse_secondary_pair_after_review"
    s.loc[i,["source_label","source_number","source_unit","action","match_key"]]=[label,number,u,action,row.primary_doi+"#"+label]
paths=[rawfile,doc,p/"cohort_manifest.csv",raw/"input_source_manifest.json"]
for cohort in ["fungal","pooled"]:
    f=study/(cohort+"_max_valid.csv")
    paths.append(f)
    model=pd.read_csv(f)
    ids=model.assign(mid=model.measurement_ids.str.split("|")).explode("mid").set_index("mid")
    assert ids.index.is_unique
    for field in ["model_structure_id","partition","active","n_observations"]:
        s[cohort+"_"+field]=s.measurement_id.map(ids[field])
    assert set(s[cohort+"_partition"].dropna())=={"development"}
cols=["measurement_id","assay_row_id","document_chembl_id","source_compound_id","source_doi","primary_doi","source_label","graph_match","source_number","source_unit","IC50_nM","pIC50","structure_id","SMILES","activity_id","substrate","cohort_C1","cohort_C2","cohort_C3","match_key","action"]
cols+= [k for k in s if k.startswith(("fungal_","pooled_"))]
s[cols].sort_values(["primary_doi","source_label"]).to_csv(out/"trace.csv",index=False)
seen=pd.read_csv(p/"known_seen_publications.csv")
records=set(seen.doi.str.lower())|set(s.source_doi)|set(s.primary_doi)
pd.DataFrame({"doi":sorted(records),"status":"previously_seen_or_linked_not_fresh"}).to_csv(out/"seen_dois.csv",index=False)
print(len(records))
for k in ["fungal","pooled"]:
    print(k,s[k+"_partition"].count(),s[k+"_model_structure_id"].nunique())
(out/"source_hashes.json").write_text(json.dumps({str(f):sha(f) for f in paths},indent=2))
