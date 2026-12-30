"""Run with the private Stage 12 folders and TyroSAR beside Paper13."""
import sys, subprocess, hashlib
from pathlib import Path
here=Path(__file__).resolve().parent
parent=here.parent
for script in ('run.py','check.py'):
 subprocess.run([sys.executable,str(parent/'Stage12'/script)],cwd=parent,check=True)
for f in ('predictions.csv','metrics.csv','by_domain.csv'):
 data=(parent/'Stage12'/f).read_bytes()
 if data!=(here/f).read_bytes():raise ValueError('Different bytes in '+f)
 print(f,hashlib.sha256(data).hexdigest())
subprocess.run([sys.executable,str(here/'figure.py')],check=True)

