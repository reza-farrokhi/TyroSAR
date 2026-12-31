"""Independent recomputation from frozen predictions, no model weights needed."""
from pathlib import Path
import pandas as pd,numpy as np,json
base=Path(__file__).resolve().parent
f=base/'figures'
def read(p):return pd.read_csv(p,float_precision='round_trip')
d=read(f/'Figure8/test.csv')
m=['Mean','Ridge','SVR','RandomForestRegressor']
assert (len(d),d.structure_id.nunique(),d.publication_id.nunique())==(527,472,61)
assert d.groupby('publication_id').fold.nunique().max()==1
assert (d.supported==(d.max_similarity>=d.threshold)).all()
rows={}
for k,t in d.groupby('fold'):
 rows[str(k+1)]=[round(t.threshold.iloc[0],4),len(t),int(t.supported.sum()),round(t.supported.mean()*100,1)]
print('T3',rows)
def mae(y):return np.abs(y)
err=d[m].sub(d.pIC50,axis=0).abs()
a=err.groupby([d.supported,d.publication_id]).mean()
delta=(a.loc[True]-a.loc[False]).dropna()
assert len(delta)==30
seven=pd.concat([err.groupby(d.publication_id).mean().mean(),err.mean(),(err.pow(2).mean())**.5,(err>=1).sum()],axis=1)
eight=pd.concat([a.loc[True].mean(),a.loc[False].mean(),delta.mean(),err.rank().corrwith(d.max_similarity.rank())],axis=1)
print('T7',seven.round(4),'T8',eight.round(6),sep='\n')
b=read(f/'Figure9/data.csv')
assert len(b)==b.blind_id.nunique()==74 and b.doi.nunique()==4
np.testing.assert_allclose(b.observed,6-np.log10(b.IC50_uM))
assert (b.supported==(b.max_tanimoto>=b.threshold)).all()
nine=[]
for group in ['strict','substrate_pending','species_pending','triazole13_pending','coumarin_pending']:
 t=b[b.group==group];e=t[[m[i] for i in (0,3,1,2)]].sub(t.observed,axis=0)
 nine.append(np.stack([e.abs().mean(),np.sqrt((e*e).mean())],axis=1))
 print('T9',group,len(t),int(t.supported.sum()),nine[-1].round(3).tolist())
five=read(f/'Figures10/paired/paired.csv')
assert five.iloc[:,1:6].isna().sum().tolist()==[0,0,0,0,3]
print('T5',five.iloc[:,:6].to_string(index=False))
