"""Python 3.10+, standard library only. Run with python verify.py"""
import csv, math,statistics as st
from pathlib import Path
from collections import defaultdict
base=Path(__file__).resolve().parent
def load(name):
 with (base/name).open(encoding='utf8',newline='') as f:return list(csv.DictReader(f))
data=load('predictions.csv')
keep=[r for r in data if r['Auto_refit']]
assert len(data)==527 and len(keep)==513 and len(set(r['row'] for r in data))==527
assert {r['row'] for r in data if not r['Auto_refit']}=={r['row'] for r in load('flags.csv')}
def calc(rows,model):
 groups=defaultdict(list);errors=[]
 for r in rows:
  v=abs(float(r[model])-float(r['pIC50']))
  groups[r['paper']].append(v);errors.append(v)
 assert len(groups)==(61 if len(rows)==527 else 58)
 return (st.mean(st.mean(v) for v in groups.values()),st.mean(errors),math.sqrt(st.mean(v*v for v in errors)),sum(e>=1 for e in errors))
expected={'Mean':(.6751,.7131,.8779,137),'Ridge':(.7847,.8396,1.0750,172),'SVR':(.7006,.7053,.8673,125),'RandomForestRegressor':(.6716,.7271,.8962,119)}
print('Table 7: model, publication MAE, pooled MAE, RMSE, errors >= 1')
for model,target in expected.items():
 v=tuple(round(x,4) for x in calc(data,model));assert v==target;print(model,*v)
assert all(float(r['Auto'])==float(r['RandomForestRegressor']) for r in data)
for suffix in ('','_refit'):
 vals=[calc(keep,m+suffix)[0] for m in ('Auto','RandomForestRegressor','Mean')]
 print('Shared rows',suffix or 'original','Auto, RF, Mean, Auto-Mean:',*[round(v,6) for v in vals+[vals[0]-vals[2]]])
for fold in range(5):
 print('Refit fold',fold+1,sorted({r['selected_refit'] for r in keep if int(r['fold'])==fold}))
