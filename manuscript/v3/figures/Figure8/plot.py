from pathlib import Path
import os,numpy as np,pandas as pd
os.chdir(Path(__file__).resolve().parent)
d=pd.read_csv('test.csv',float_precision='round_trip')
assert (d.supported==(d.max_similarity>=d.threshold)).all()
k=['Mean','Ridge','SVR','RandomForestRegressor']
e=d[k].sub(d.pIC50,axis=0).abs()
a=e.groupby([d.supported,d.publication_id]).mean()
delta=(a.loc[True]-a.loc[False]).dropna()
stats=a.groupby(level=0).mean()
rho=e.rank().corrwith(d.max_similarity.rank())
print(d.groupby('supported').nunique().iloc[:,:9],stats,delta.describe(),(delta<0).sum(),rho,sep='\n')
stats.loc['paired_difference']=delta.mean()
stats.loc['Spearman']=rho
stats.to_csv('results.csv')
delta.to_csv('paired.csv')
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
f,ax=plt.subplots(figsize=(7,3.55));f.subplots_adjust(left=.22,right=.977,bottom=.2,top=.92)
ax.axvline(0,color=navy,lw=1)
for i,col in enumerate(k):
 v=delta[col].sort_values().to_numpy()
 ax.axhline(i,color='#dfe6ea',lw=.8,zorder=0)
 ax.scatter(v,i+np.tile([0,.12,-.12,.24,-.24],6),s=18,c=np.where(v<0,teal,red),alpha=.82,linewidths=0)
 ax.scatter(v.mean(),i,marker='D',s=44,color='#102435',edgecolor='white',linewidth=.8,zorder=5)
ax.set(yticks=range(4),yticklabels=list(map(fa,['میانگین وزنی آموزش','رگرسیون ریج','رگرسیون بردار پشتیبان','جنگل تصادفی'])),ylim=(3.55,-.55),xlim=(-4,2.5),xlabel=fa('اختلاف میانگین قدرمطلق خطا در هر مقاله'))
ax.tick_params(axis='y',length=0)
for x,t,c in [(-2.2,'خطای کمتر در گروه تحت پوشش',teal),(1.2,'خطای بیشتر در گروه تحت پوشش',red)]:
 ax.text(x,-.51,fa(t),color=c,ha='center',weight='bold',fontsize=8)
save(f,'TyroSAR_Figure8_Domain')
