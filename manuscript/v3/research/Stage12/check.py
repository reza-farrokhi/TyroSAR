from pathlib import Path
import pandas as pd,numpy as np
from rdkit import Chem
root=Path(__file__).resolve().parent
p=pd.read_csv(root/'predictions.csv')
d=pd.read_csv(root/'observations.csv')
t=pd.read_csv(root.parent/'TyroSAR/results/qsar_v1/training.csv')
def key(s):return Chem.MolToInchiKey(Chem.MolFromSmiles(s))[:14]
d['key']=d.smiles.map(key)
t['key']=t.smiles_standardized.map(key)
a=d.merge(t,on='key')
assert set(a.compound)=={'13c','13d'} and len(a)==2
a['ratio']=1000*a.IC50_uM/a.IC50_nM
a[['compound','key','publication_doi','IC50_nM','doi','IC50_uM','ratio']].to_csv(root/'paired.csv',index=False)
assert p.blind_id.nunique()==74 and len(p)==296 and not p.seen.any()
assert p.groupby('blind_id').model.nunique().eq(4).all()
assert not set(p.blind_id)&set(a.blind_id)
r=p.merge(d,on='blind_id',validate='many_to_one')
assert np.allclose(r.observed,6-np.log10(r.IC50_uM))
assert (r.supported==(r.max_tanimoto>=r.threshold)).all()
r['AE']=(r.observed-r.pIC50).abs()
s=r.groupby(['group_x','supported','model']).AE.agg(['size','mean','median']).reset_index()
s.columns=['group','supported','model','n','MAE','median_AE']
s.to_csv(root/'by_domain.csv',index=False)
print(s[s.model.isin(['Mean','RandomForestRegressor'])].round(4))
