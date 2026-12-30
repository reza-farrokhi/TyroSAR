from pathlib import Path
import os,hashlib
import pandas as pd,numpy as np
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"Validation"))
from blind_screen import screen
from tyrosar.qsar import score
from tyrosar.data_bank import chemical_keys
from tyrosar.chemistry import standardize
base=Path(__file__).resolve().parent
os.chdir(base.parent)
for f in [base/'lock.sha256',Path('Validation/pre.sha256'),Path('Validation/freeze.sha256')]:
 for l in f.read_text().splitlines():
  h,p=l.split(maxsplit=1)
  if hashlib.sha256(Path(p).read_bytes()).hexdigest()!=h: raise ValueError(p)
os.chdir('TyroSAR')
s=screen(base/'structures.csv')
pd.testing.assert_frame_equal(s,pd.read_csv(base/'screen.csv').drop(columns='input_sha256'))
d=pd.read_csv(base/'observations.csv')
pd.testing.assert_frame_equal(d.iloc[:,:4],pd.read_csv(base/'structures.csv'))
assert set(s.loc[s.action!='manual_review','blind_id'])=={'triazole13_pending_13c','triazole13_pending_13d'}
d=d[d.blind_id.isin(s.loc[s.action=='manual_review','blind_id'])]
assert len(set(chemical_keys(standardize(x)['smiles_standardized'])[0] for x in d.smiles))==len(d)
out=[]
for x in d.itertuples():
 y=6-np.log10(x.IC50_uM)
 for m in ['RandomForestRegressor','Mean','Ridge','SVR']:
  r=score(Path('results/qsar_v1'),m,x.smiles)
  assert not r['seen']
  out.append(dict(blind_id=x.blind_id,group=x.group,observed=y,error=r['pIC50']-y,**r))
p=pd.DataFrame(out)
old=pd.read_csv('../Validation/predictions.csv')
pd.testing.assert_frame_equal(old,p.iloc[:len(old)],atol=1e-10,rtol=0)
assert len(p)==296
p.to_csv(base/'predictions.csv',index=False)
metrics=[]
for (g,m),a in p.groupby(['group','model']):
 e=a.error
 metrics.append(dict(group=g,model=m,n=len(a),MAE=e.abs().mean(),RMSE=np.sqrt((e**2).mean()),R2=1-e.dot(e)/((a.observed-a.observed.mean())**2).sum(),supported=a.supported.sum(),bias=e.mean(),max_sim=a.max_tanimoto.max()))
t=pd.DataFrame(metrics)
print(t.round(4).to_string(index=False))
t.to_csv(base/'metrics.csv',index=False)
