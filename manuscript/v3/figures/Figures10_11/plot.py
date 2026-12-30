import hashlib,os,subprocess,sys,tempfile,shutil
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
  print(name,len(s),'identical PNG:',hashlib.sha256((path/'figure.png').read_bytes()).hexdigest()==(src/'figure.sha256').read_text().strip())
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
import arabic_reshaper
from bidi.algorithm import get_display
def fa(s): return get_display(arabic_reshaper.reshape(s))
plt.rcParams.update({'font.size':9,'text.color':'#122f45','axes.labelcolor':'#122f45','xtick.color':'#122f45','ytick.color':'#122f45','axes.edgecolor':'#6d8792','axes.spines.right':False,'axes.spines.top':False})
navy='#225779';teal='#007971';red='#b34218'
def save(f,name):
 f.savefig(name+'.tif',dpi=600,pil_kwargs={'compression':'tiff_lzw'})
 f.savefig(name+'.png',dpi=400)
labels=['امتیاز وینا','انحراف ستون فقرات','شعاع ژیراسیون','انحراف لیگاند','کمترین فاصله تا مس']
units=['kcal/mol']+['nm']*4
ticks=[[-8,-7,-6],[.15,.20,.25],[2.06,2.07,2.08],[.05,.10,.15,.20],[.15,.30,.45]]
bounds=[(-8.5,-5.1),(.13,.28),(2.05,2.093),(.03,.24),(.08,.55)]
for keys,name in [([0,3,4],'TyroSAR_Figure10_Ligands'),([1,2],'TyroSAR_Figure11_Protein')]:
 f,axes=plt.subplots(1,len(keys),figsize=(7,3.05))
 f.subplots_adjust(left=.128,right=.98,top=.835,bottom=.19,wspace=.24)
 for j,(ax,k) in enumerate(zip(axes,keys)):
  ax.set(xlim=bounds[k],ylim=(4.55,-.55),xticks=ticks[k],yticks=range(5),yticklabels=d.index if not j else [],xlabel=units[k])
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
