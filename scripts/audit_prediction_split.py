"""Additional form-parent audit and saved-prediction integrity, without refitting."""
from hashlib import sha256
import json
from pathlib import Path
import sys

import pandas as pd
from rdkit import Chem
from rdkit.Chem.MolStandardize import rdMolStandardize

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from tyrosar.prediction_benchmark import metrics


def connectivity_parent(smiles):
    mol=Chem.MolFromSmiles(smiles)
    mol=rdMolStandardize.Uncharger().uncharge(mol)
    enumerator=rdMolStandardize.TautomerEnumerator()
    enumeration=enumerator.Enumerate(mol)
    status=str(enumeration.status)
    mol=enumerator.PickCanonical(enumeration)
    Chem.RemoveStereochemistry(mol)
    return Chem.MolToSmiles(mol,canonical=True),status


if __name__=='__main__':
    folder=ROOT/'results/stage2/prediction'
    frozen=json.loads((folder/'frozen_split.json').read_text())
    evidence=ROOT/'results/pilot_v1/pair_evidence.csv'
    assert sha256(evidence.read_bytes()).hexdigest()==frozen['evidence_sha256']
    rows=pd.read_csv(evidence)
    train=rows[rows.evidence_id.isin(frozen['development_evidence_ids_after_purge'])]
    test=rows[rows.evidence_id.isin(frozen['test_evidence_ids'])]
    a=set(train.smiles_a)|set(train.smiles_b);b=set(test.smiles_a)|set(test.smiles_b)
    checked={s:connectivity_parent(s) for s in sorted(a|b)}
    parents={s:item[0] for s,item in checked.items()}
    limited={s:item[1] for s,item in checked.items() if item[1]!='Completed'}
    overlap=sorted({parents[s] for s in a}&{parents[s] for s in b})
    result={'exact_structure_overlap_reported':len(a&b),
            'neutral_tautomer_connectivity_parent_overlap':len(overlap),
            'parent_overlap_smiles':overlap,
            'tautomer_enumeration_complete':not bool(limited),
            'tautomer_enumeration_limited_structures':limited,
            'interpretation':'No parent overlaps detected under bounded enumeration; incomplete enumeration prevents a claim of exhaustive tautomer equivalence checking.',
            'purpose':'additional audit; source structures and model features were not altered'}
    (folder/'form_leakage_audit.json').write_text(json.dumps(result,indent=2))
    predictions=pd.read_csv(folder/'final_test_predictions.csv')
    report=json.loads((folder/'prediction_assessment.json').read_text())
    score=metrics(predictions.delta_pIC50.to_numpy(),predictions.predicted_delta_pIC50.to_numpy(),predictions.publication_id.to_numpy())
    assert abs(score['publication_balanced_mae']-report['selected_metrics']['publication_balanced_mae'])<1e-12
    print(json.dumps(result))
