import os
from pathlib import Path
import numpy as np,pandas as pd
os.chdir(Path(__file__).resolve().parent)
d=pd.read_csv("data.csv",float_precision='round_trip')
groups=['strict','substrate_pending','species_pending','triazole13_pending','coumarin_pending']
models=['Mean','RandomForestRegressor','Ridge','SVR']
assert len(d)==d.blind_id.nunique()==74 and d.doi.nunique()==4
assert np.allclose(d.observed,6-np.log10(d.IC50_uM))
assert (d.supported==(d.max_tanimoto>=d.threshold)).all()
err=d[models].sub(d.observed,axis=0).abs()
out=[]
for g in groups:
 x=d[d.group==g]
 for k in models:
  e=err.loc[x.index,k]
  out.append([g,k,len(e),e.mean(),np.sqrt((e**2).mean()),x.supported.sum()])
pd.DataFrame(out,columns=['group','model','n','MAE','RMSE','supported']).to_csv('summary.csv',index=False)
delta=err.RandomForestRegressor-err.Mean
print(delta.groupby(d.group).agg(['mean','median',lambda x:(x<0).sum()]))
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
f,ax=plt.subplots(figsize=(7,3.8));f.subplots_adjust(left=.215,right=.97,bottom=.2,top=.89)
ax.axvspan(-1.7,0,color='#f2faf9')
ax.axvline(0,color=navy,lw=1)
ax.axhline(.5,color=navy,ls='--',lw=.8)
for i,g in enumerate(groups):
 v=delta[d.group==g].sort_values().to_numpy()
 ax.hlines(i,-1.7,1.7,color='#dfe6ea',lw=.8,zorder=1)
 ax.scatter(v,i+np.resize([0,.14,-.14,.28,-.28],len(v)),s=21,c=np.where(v<0,teal,red),linewidths=0)
 ax.scatter(v.mean(),i,marker='D',s=55,color='#102435',edgecolor='white',linewidth=.8,zorder=5)
ax.set(yticks=range(5),yticklabels=list(map(fa,['تری‌پپتیدها','پیپرازین‌ها','سری ۶','سری ۱۳','مشتق‌های کومارین'])),ylim=(4.55,-.55),xlim=(-1.7,1.7),xlabel=fa('اختلاف قدرمطلق خطای جنگل تصادفی و مدل مرجع'))
assert delta.abs().max()<1.7
ax.tick_params(axis='y',length=0)
for x,t,c in [(-.85,'خطای کمتر جنگل تصادفی',teal),(.85,'خطای کمتر مدل مرجع',red)]:
 ax.text(x,-.71,fa(t),color=c,ha='center',weight='bold',fontsize=9)
save(f,'TyroSAR_Figure9_External')
