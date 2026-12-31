"""Copy already archived v3 plotting inputs into this edition without modifying the originals."""
from pathlib import Path
import shutil
here=Path(__file__).resolve().parent
src=here.parent/'v3/figures'
for old,new in [('Figures4_5','Figures4'),('Figures6_7','Figures6'),('Figure8','Figure8'),('Figure9','Figure9'),('Figures10_11','Figures10')]:
 target=here/'figures'/new
 for f in (src/old).glob('*.csv'):
  shutil.copyfile(f,target/f.name)
shutil.copytree(src/'Figures10_11/paired',here/'figures/Figures10/paired',dirs_exist_ok=True)
