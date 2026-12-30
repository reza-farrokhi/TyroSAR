from tyrosar.qsar import score
import pandas as pd,numpy as np,shutil,tempfile
from pathlib import Path
src=Path('TyroSAR/results/qsar_v1')
d=pd.read_csv('Stage12/predictions.csv',float_precision='round_trip')
assert len(d)==296 and d.blind_id.nunique()==74 and not d.duplicated(['blind_id','model']).any()
for file in ['training.csv','RandomForestRegressor.npz']:
 with tempfile.TemporaryDirectory() as t:
  path=shutil.copytree(src,Path(t)/'models')
  with (path/file).open('ab') as f:f.write(b'X')
  try:score(path,'RandomForestRegressor',d.input_smiles[0])
  except ValueError as ex:print(file,ex)
  else:raise AssertionError
for i in [1,2]:
 z=pd.DataFrame([score(src,x.model,x.input_smiles) for x in d.itertuples()])
 for k in ['standardized','seen','supported','weight_sha256','training_sha256']:assert z[k].equals(d[k]),k
 for k in ['pIC50','max_tanimoto']:
  print(i,k,abs(z[k]-d[k]).max(), 'between',abs(z[k]-old[k]).max() if i==2 else '-')
 old=z
