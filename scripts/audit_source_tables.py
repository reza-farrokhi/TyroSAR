from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
from tyrosar.source_audit import build_source_audit

if __name__ == '__main__':
    result = build_source_audit(ROOT / 'results/pilot_v1/pair_evidence.csv',
                                ROOT / 'data/curation/source_table_checks_v1.json',
                                ROOT / 'results/stage2/source_audit')
    print({key: result[key] for key in ['verified_cases', 'pending_cases', 'whole_dataset_verified']})
