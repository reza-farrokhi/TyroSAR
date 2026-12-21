from pathlib import Path
import argparse
import json

from tyrosar.analysis import run_analysis

ROOT=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser()
p.add_argument("--output",type=Path,default=ROOT/"results/reproduction")
args=p.parse_args()
run_analysis(ROOT/"data/raw/tyrosinase_assay_records.csv",ROOT/"data/raw/tyrosinase_raw_provenance.csv",
             ROOT/"data/raw/chembl_document_refs_enriched.json",ROOT/"configs/pilot_v1.yaml",args.output)
original=json.loads((ROOT/"results/pilot_v1/manifest.json").read_text())["table_hashes"]
fresh=json.loads((args.output/"manifest.json").read_text())["table_hashes"]
comparison={name:{"original":digest,"reproduced":fresh.get(name),"match":digest==fresh.get(name)} for name,digest in original.items()}
target=ROOT/"validation/reproduction_hashes.json"
target.parent.mkdir(exist_ok=True)
target.write_text(json.dumps(comparison,indent=2))
if not all(x["match"] for x in comparison.values()):
    raise SystemExit("Reproduction mismatch; see validation/reproduction_hashes.json")
print(f"All {len(comparison)} analysis tables reproduced byte-for-byte.")
