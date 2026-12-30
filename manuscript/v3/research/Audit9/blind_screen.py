"""Run from TyroSAR root with a label-free candidate list. No predictions are made."""
import sys,json,re,hashlib
import pandas as pd
from pathlib import Path
from tyrosar.chemistry import standardize
from tyrosar.data_bank import chemical_keys

folder=Path(__file__).resolve().parent
def doi(x):
    return re.sub(r"^(?:https?://(?:dx\.)?doi.org/|doi:\s*)","",str(x).strip().lower())

def screen(path):
    frame=pd.read_csv(path,dtype=str,keep_default_na=False)
    if list(frame)!=["blind_id","doi","pmid","smiles"] or not len(frame) or frame.blind_id.duplicated().any() or frame.blind_id.str.strip().eq("").any():
        raise ValueError("Supply unique blinded IDs and only the four permitted columns")
    seen=set(pd.read_csv(folder/"seen_dois.csv").doi.map(doi))
    refs=json.loads(Path("data/raw/chembl_document_refs_enriched.json").read_text())
    pmids={"28837887","23552906","29040952","30017112","31557608","30015075"}
    pmids.update(str(r["pubmed_id"]) for r in refs.values() if r.get("pubmed_id"))
    ids=set()
    for smi in pd.read_csv("data/raw/tyrosinase_structure_index.csv").SMILES:
        std=standardize(smi)["smiles_standardized"]
        if std: ids.add(std)
    connectivity,fp,scaffold=map(set,zip(*(chemical_keys(s) for s in ids)))
    rows=[]
    for r in frame.itertuples():
        std=standardize(r.smiles)["smiles_standardized"]
        c,f,s=chemical_keys(std)
        paper=doi(r.doi)
        match=paper in seen or r.pmid.strip() in pmids
        bad=not std or not re.fullmatch(r"10\.\d{4,9}/\S+",paper) or (r.pmid and not r.pmid.isdigit())
        action="quarantine" if bad else "seen_source" if match else "overlap_review" if std in ids or c in connectivity or f in fp else "manual_review"
        rows.append(dict(blind_id=r.blind_id,doi=paper,seen_source=match,exact=std in ids,
                         connectivity=c in connectivity,fingerprint=f in fp,scaffold=s in scaffold,action=action))
    return pd.DataFrame(rows)

if __name__=="__main__":
    path=Path(sys.argv[1])
    out=Path(sys.argv[2])
    frame=screen(path)
    frame["input_sha256"]=hashlib.sha256(path.read_bytes()).hexdigest()
    frame.to_csv(out,index=False,mode="x")
