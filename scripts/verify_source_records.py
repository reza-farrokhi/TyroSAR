"""Cross-check sampled pairs against the public ChEMBL API, not original paper tables."""
from datetime import datetime, timezone
from hashlib import sha256
import json
import math
from pathlib import Path

import pandas as pd
import requests

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/"results/pilot_v1"
review=pd.read_csv(OUT/"manual_review.csv").fillna("")
cliffs=pd.read_csv(OUT/"activity_cliffs.csv").fillna("")
review=pd.concat([review,cliffs],ignore_index=True).drop_duplicates("evidence_id")
records=pd.read_csv(OUT/"records.csv").fillna("")
selected=[]
for pair in review.to_dict("records"):
    for side in ["a","b"]:
        for row_id in json.loads(pair["source_records_"+side]):
            record=records[records.assay_row_id.eq(row_id)].iloc[0]
            selected.append({"evidence_id":pair["evidence_id"],"side":side,"assay_row_id":row_id,
                             "source_compound_id":record.source_compound_id,"source_assay_id":record.source_assay_id,
                             "IC50_nM":float(record.IC50_nM),"publication_doi":record.publication_doi})
assays=sorted({r["source_assay_id"] for r in selected if r["source_assay_id"].startswith("CHEMBL")})
compounds=sorted({r["source_compound_id"] for r in selected if r["source_compound_id"].startswith("CHEMBL")})
cache=OUT/"source_verification"
cache.mkdir(exist_ok=True)
log=[];observations=[]
for start in range(0,len(assays),15):
    batch=assays[start:start+15]
    url="https://www.ebi.ac.uk/chembl/api/data/activity.json"
    params={"assay_chembl_id__in":",".join(batch),"molecule_chembl_id__in":",".join(compounds),
            "standard_type":"IC50","limit":1000}
    page_number=0
    while url:
        response=requests.get(url,params=params,timeout=30)
        response.raise_for_status()
        response_data=response.json()
        (cache/f"activity_{start:03d}_{page_number:02d}.json").write_bytes(response.content)
        observations.extend(response_data["activities"])
        log.append({"url":response.url,"retrieved_utc":datetime.now(timezone.utc).isoformat(),
                    "sha256":sha256(response.content).hexdigest(),"records":len(response_data["activities"])})
        next_url=response_data.get("page_meta",{}).get("next")
        url="https://www.ebi.ac.uk"+next_url if next_url and next_url.startswith("/") else next_url
        params=None;page_number+=1
    print('Retrieved source batch',start,flush=True)
checks=[]
for item in selected:
    candidates=[r for r in observations if r["molecule_chembl_id"]==item["source_compound_id"] and
                r["assay_chembl_id"]==item["source_assay_id"] and r.get("standard_units")=="nM" and
                r.get("standard_relation")=="=" and r.get("standard_value") is not None]
    matched=[r for r in candidates if math.isclose(float(r["standard_value"]),item["IC50_nM"],rel_tol=1e-8,abs_tol=1e-8)]
    checks.append({**item,"public_source_check":"matched" if matched else "needs_review",
                   "matching_activity_ids":"|".join(str(r["activity_id"]) for r in matched),
                   "source_values_nm":"|".join(sorted({str(r["standard_value"]) for r in candidates})),
                   "original_paper_table_check":"pending"})
pd.DataFrame(checks).to_csv(OUT/"source_record_checks.csv",index=False)
(cache/"fetch_log.json").write_text(json.dumps(log,indent=2))
print(pd.DataFrame(checks).public_source_check.value_counts().to_dict(),flush=True)
