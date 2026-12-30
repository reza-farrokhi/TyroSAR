"""Check all Table 1 means against the immutable assay snapshot.

The source PDF is user-supplied; its full text is not redistributed.
"""
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from tyrosar.chemistry import canonical

CONTEXT='ChEMBL:CHEMBL1273206:61fc24027e8a2e49dfec'
# Structure assignments read from Scheme 1/2 and Table 1, printed p. 6570.
TABLE=[
 ('4a','CCSCc1cc(=O)c(O)co1',2.60),
 ('4b','CCCSCc1cc(=O)c(O)co1',1.93),
 ('4c','CCCCSCc1cc(=O)c(O)co1',1.48),
 ('4d','CCCCCSCc1cc(=O)c(O)co1',.097),
 ('4e','CCCCCCSCc1cc(=O)c(O)co1',.19),
 ('4f','CCCCCCCSCc1cc(=O)c(O)co1',2.65),
 ('4g','CCCCCCCCSCc1cc(=O)c(O)co1',46.18),
 ('4h','O=c1cc(CSC2CCCCC2)occ1O',.087),
 ('5d','CCCCC[S+]([O-])Cc1cc(=O)c(O)co1',79.87),
 ('5e','CCCCCC[S+]([O-])Cc1cc(=O)c(O)co1',73.75),
 ('5h','O=c1cc(C[S+]([O-])C2CCCCC2)occ1O',79.03),
 ('6d','CCCCCS(=O)(=O)Cc1cc(=O)c(O)co1',76.60),
 ('6e','CCCCCCS(=O)(=O)Cc1cc(=O)c(O)co1',49.15),
 ('6h','O=c1cc(CS(=O)(=O)C2CCCCC2)occ1O',69.01),
 ('Kojic acid','O=c1cc(CO)occ1O',87.38)
]

if __name__=='__main__':
    raw=ROOT/'data/raw/tyrosinase_assay_records.csv'
    frame=pd.read_csv(raw)
    frame=frame[frame.assay_context_id.eq(CONTEXT)].copy()
    frame['canonical_structure']=frame.SMILES.map(canonical)
    rows=[]
    for label,smiles,value in TABLE:
        found=frame[frame.canonical_structure.eq(canonical(smiles))]
        if len(found)!=1:
            raise ValueError(f'Expected one assay observation for {label}, found {len(found)}')
        row=found.iloc[0]
        match=bool(np.isclose(float(row.IC50_nM),value*1000,rtol=1e-10))
        if not match:raise ValueError(f'Original Table 1 mismatch: {label}')
        rows.append({'compound_label':label,'original_IC50_uM':value,'expected_IC50_nM':value*1000,
                     'snapshot_IC50_nM':float(row.IC50_nM),'value_matches':match,
                     'smiles':smiles,'assay_context_id':CONTEXT,'assay_row_id':row.assay_row_id,
                     'source_location':'Table 1 and Schemes 1/2, printed p. 6570'})
    output=ROOT/'results/stage2/source_audit'
    output.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(rows).to_csv(output/'rho2010_table1_checks.csv',index=False)
    result={'source_doi':'10.1016/j.bmcl.2010.09.042','source_pdf_sha256':'35cf0f9a2b6e83c7bdf08151c4fe589ca1659ac7631a1c6c8882cf6dc3f02c84',
            'source_pdf_filename':'rho2010.pdf','raw_input_sha256':sha256(raw.read_bytes()).hexdigest(),
            'matched_table1_observations':len(rows),'table1_compounds':15,
            'verified_substrate':'L-tyrosine','verified_pH':6.5,'verified_temperature_C':37,
            'verified_incubation_minutes':20,'verified_detection_nm':490,
            'reported_n_experiments':3,'reported_IC50_uncertainty':None,
            'substrate_stock_mM':1.5,'substrate_added_uL':36,'total_reaction_uL':197,
            'source_discrepancy':{'analyte':'Kojic acid','table1_IC50_uM':87.38,
                'prose_IC50_uM':97.38,'table_page':6570,'prose_page':6569,
                'snapshot_agrees_with':'Table 1','automatic_correction_performed':False},
            'full_dataset_verified':False,'model_inputs_modified':False}
    (output/'rho2010_table1_audit.json').write_text(json.dumps(result,indent=2))
    print(json.dumps({'matched_table1_observations':len(rows),'raw_data_changed':False}))
