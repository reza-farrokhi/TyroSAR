"""Optional online metadata enrichment. Main analysis works offline from its cache."""
from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import requests
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
raw = pd.read_csv(ROOT / "data/raw/tyrosinase_raw_provenance.csv").fillna("")
ids = sorted(set(raw.document_chembl_id) - {""})
out = ROOT / "data/raw/chembl_document_refs_enriched.json"
cache = json.loads((ROOT / "data/raw/chembl_document_refs.json").read_text())
log = []
for start in range(0, len(ids), 35):
    batch = ids[start:start+35]
    response = requests.get("https://www.ebi.ac.uk/chembl/api/data/document.json",
                            params={"document_chembl_id__in": ",".join(batch), "limit": 1000}, timeout=30)
    response.raise_for_status()
    docs = response.json()["documents"]
    for doc in docs:
        cache[doc["document_chembl_id"]] = {k: doc.get(k) for k in
                                           ["document_chembl_id", "doi", "title", "year", "pubmed_id", "doc_type"]}
    log.append({"url": response.url, "retrieved_utc": datetime.now(timezone.utc).isoformat(),
                "response_sha256": hashlib.sha256(response.content).hexdigest(), "documents": len(docs)})
    out.write_text(json.dumps(cache, ensure_ascii=False, indent=2))
    print(f"Retrieved {len(docs)} documents; cache now {len(cache)}", flush=True)
(ROOT / "data/raw/reference_fetch_log.json").write_text(json.dumps(log, indent=2))
