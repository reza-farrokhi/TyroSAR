import hashlib
reference={'Backbone_RMSD': '6e2ab78a352e73338e156334c71d95ffdaeceaf0fd447faccdf575f494d0dec2', 'Ligand_RMSD': '5c3d145c10c514f568594317403a907c2438b34ec82f3af7dc6fe02519c6fd50', 'Docking': 'e61914dd888e100d0b62206148c9837c9dcdb515d199154af5fb53d0395738d0', 'Rg': 'd6bed17b7f7e5f2bcee63446d6203c28fbe750063dca84c3b9f068b1b1f41d7c', 'Ligand_Cu': 'b1a00c9f4833f06d4b6e2033f8ee14ec05ed28ea3ea3bdd23eb0b86b346c5893'}
import os,subprocess,sys,tempfile,shutil
from pathlib import Path
import numpy as np,pandas as pd
os.chdir(Path(__file__).resolve().parent)
d=pd.read_csv('paired/paired.csv').set_index('system').sort_values('vina_kcal_mol')
assert d.index.is_unique and len(d)==5
for name,key in zip(['Docking','Backbone_RMSD','Rg','Ligand_RMSD','Ligand_Cu'],d.columns[:5]):
 src=Path('paired')/name
 s=pd.read_csv(src/'data.csv').set_index('x').value
 assert s.index.is_unique and s.sort_index().to_dict()==d[key].dropna().sort_index().to_dict()
 with tempfile.TemporaryDirectory() as t:
  path=shutil.copytree(src,Path(t)/name)
  (path/'figure.png').unlink(missing_ok=True)
  subprocess.run([sys.executable,str(path/'plot.py')],check=True)
  print(name,len(s),'identical PNG:',hashlib.sha256((path/'figure.png').read_bytes()).hexdigest()==reference[name])
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
import arabic_reshaper
from bidi.algorithm import get_display
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from style import fa, save
plt.rcParams.update({'font.size':9,'text.color':'#122f45','axes.labelcolor':'#122f45','xtick.color':'#122f45','ytick.color':'#122f45','axes.edgecolor':'#6d8792','axes.spines.right':False,'axes.spines.top':False})
navy='#225779';teal='#007971';red='#b34218'
labels=['امتیاز وینا','انحراف ستون فقرات','شعاع ژیراسیون','انحراف لیگاند','کمترین فاصله تا مس']
units=[fa('کیلوکالری بر مول')]+[fa('نانومتر')]*4
ticks=[[-8,-7,-6],[.15,.20,.25],[2.06,2.07,2.08],[.05,.10,.15,.20],[.15,.30,.45]]
bounds=[(-8.5,-5.1),(.13,.28),(2.05,2.093),(.03,.24),(.08,.55)]
for keys,name in [([0,3,4],'TyroSAR_Figure10_Ligands'),([1,2],'TyroSAR_Figure11_Protein')]:
 f,axes=plt.subplots(1,len(keys),figsize=(7,3.05))
 f.subplots_adjust(left=.15,right=.98,top=.835,bottom=.19,wspace=.24)
 for j,(ax,k) in enumerate(zip(axes,keys)):
  ax.set(xlim=bounds[k],ylim=(4.55,-.55),xticks=ticks[k],yticks=range(5),yticklabels=[fa("اسید کوجیک") if u=="Kojic acid" else u for u in d.index] if not j else [],xlabel=units[k])
  ax.set_title(fa(labels[k]),weight='bold',size=10,pad=10)
  ax.tick_params(axis='y',length=0)
  ax.spines['left'].set_visible(False)
  for i,v in enumerate(d.iloc[:,k]):
   if pd.isna(v):
    ax.text(np.mean(bounds[k]),i,fa('گزارش نشده'),ha='center',va='center',color='#606f7d',size=8)
   else:
    ax.axhline(i,color='#dfe6ea',lw=.8,zorder=0)
    ax.scatter(v,i,s=46,color=[navy,teal,'#754495',teal,'#ae511d'][k])
 save(f,name)
