from tyrosar.qsar import fit,predict,save_weights,raw_score,weights
import pytest
import numpy as np,pandas as pd,tempfile
from pathlib import Path
for kind in ['Mean','Ridge','RandomForestRegressor','SVR']:
 with tempfile.TemporaryDirectory() as t:
    tmp_path=Path(t)
    rng=np.random.default_rng(42)
    x=rng.integers(2,size=(60,24)).astype(float)
    x[:,1]=0
    d=pd.DataFrame({"pIC50":rng.normal(5,1,50),"publication_id":["a"]*40+["b"]*10})
    w=weights(d.publication_id)
    assert w[:40].sum()==pytest.approx(w[40:].sum())
    cfg={"family":kind,"parameters":{"n_estimators":12,"random_state":42} if kind=="RandomForestRegressor" else {}}
    bundle=fit(x[:50],d,cfg)
    save_weights(bundle,tmp_path,kind)
    y=[raw_score(tmp_path/(kind+".npz"),kind,row) for row in x[50:]]
    print(kind,max(abs(predict(bundle,x[50:])-y)))
