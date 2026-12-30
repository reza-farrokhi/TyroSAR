"""Optional. numpy==2.3.5. The same draw indices are used for each model pair."""
from verify import data,keep
import numpy as np
from collections import defaultdict
for rows,suf in [(data,''),(keep,''),(keep,'_refit')]:
 g=defaultdict(list)
 for r in rows:
  y=float(r['pIC50'])
  g[int(r['paper'])].append(abs(float(r['Auto'+suf])-y)-abs(float(r['Mean'+suf])-y))
 v=np.array([np.mean(g[k]) for k in sorted(g)])
 b=np.random.default_rng(20261209).choice(v,(10000,len(v))).mean(axis=1)
 print('Rows, fit, delta, 95% interval',len(rows),suf or 'original',round(v.mean(),6),np.round(np.percentile(b,[2.5,97.5]),6))
