from pathlib import Path
import json
import pandas as pd

from tyrosar.chemistry import standardize,similarity

ROOT=Path(__file__).resolve().parents[1]
out=ROOT/"results/pilot_v1"
ref=json.loads((ROOT/"data/examples/rl10_reference.json").read_text())
query=standardize(ref["canonical_smiles"])
compounds=pd.read_csv(out/"compounds.csv").fillna("")
activities=pd.read_csv(out/"activities.csv").fillna("")
activities=activities[activities.target_species.eq('Agaricus bisporus')]
compounds=compounds[compounds.structure_id.isin(activities.structure_id)].copy()
compounds['query_tanimoto']=compounds.smiles_standardized.map(lambda x:similarity(query['smiles_standardized'],x))
neighbors=compounds.sort_values(['query_tanimoto','structure_id'],ascending=[False,True]).head(15)
neighbors.to_csv(out/'rl10_query_neighbors.csv',index=False)
seen=activities[activities.structure_id.isin(neighbors.structure_id)]
seen.to_csv(out/'rl10_neighbor_assay_evidence.csv',index=False)
summary={'query_label':'RL10','reference_molecule':'CHEMBL2333271','reference_source':ref['source_url'],
         'query_smiles':query['smiles_standardized'],'target_species':'Agaricus bisporus',
         'exact_match_in_eligible_snapshot':bool(compounds.structure_id.eq(query['structure_id']).any()),
         'maximum_tanimoto':float(neighbors.query_tanimoto.max()) if len(neighbors) else None,
         'experimental_activity_of_query_claimed':False,'role':'workflow demonstration, not scientific validation'}
(out/'rl10_case_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2))
print(json.dumps(summary,ensure_ascii=False))
