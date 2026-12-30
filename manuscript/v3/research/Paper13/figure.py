"""Rebuild descriptive figure and table from the archived Stage 12 predictions."""
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
root=Path(__file__).resolve().parent
p=pd.read_csv(root/'predictions.csv')
labels=['Tripeptides','Piperazines','Series 6','Coumarins','Series 13']
groups=['strict','substrate_pending','species_pending','coumarin_pending','triazole13_pending']
models=['Mean','RandomForestRegressor','Ridge','SVR']
doi=['10.3390/ijms252413509','10.1002/cmdc.202200305','10.1038/s41598-025-97075-3','10.3390/ijms24021678','10.1038/s41598-025-97075-3']
assert len(p)==296 and not p.duplicated(['blind_id','model']).any()
assert (p.supported==(p.max_tanimoto>=p.threshold)).all()
assert p.threshold.nunique()==1
threshold=p.threshold.iloc[0]
rows=[]
for i,g in enumerate(groups):
 q=p[p.group==g]
 for m in models:
  z=q[q.model==m]
  e=z.pIC50-z.observed
  rows.append(dict(series=labels[i],doi=doi[i],eligibility='primary pilot' if not i else 'exploratory',
      model=m,n=len(z),inside=int(z.supported.sum()),MAE=e.abs().mean(),
      RMSE=np.sqrt(e.pow(2).mean()),bias=e.mean(),R2=1-e.pow(2).sum()/((z.observed-z.observed.mean())**2).sum()))
t=pd.DataFrame(rows)
t.to_csv(root/'Table1.csv',index=False,float_format='%.6f')
plt.rcParams.update({'font.size':10,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#cbd5dc','text.color':'#173147','axes.labelcolor':'#173147','xtick.color':'#365165','ytick.color':'#173147'})
fig,(a,b)=plt.subplots(1,2,figsize=(10,4.7),sharey=True)
fig.subplots_adjust(left=.18,right=.97,top=.74,bottom=.22,wspace=.22)
fig.text(.03,.93,'Structural coverage and prediction error by series',fontsize=15,weight='bold')
fig.text(.03,.865,'74 compounds  /  4 publications     •     Series 6 and 13 share a source. Only tripeptides met all assay criteria.',fontsize=9)
a.set_title('A    Similarity to training data',loc='left',size=11,weight='bold',pad=12)
b.set_title('B    Mean absolute error',loc='left',size=11,weight='bold',pad=12)
a.axvline(threshold,ls='--',color='#708497',lw=1)
ticks=[]
for i,g in enumerate(groups):
 z=p[(p.group==g)&(p.model==models[1])].sort_values('max_tanimoto')
 ticks.append(labels[i]+'  ('+str(len(z))+')')
 for ax in (a,b):
  if i%2==0:ax.axhspan(i-.48,i+.48,color='#f2f6f8',zorder=-2)
 a.scatter(z.max_tanimoto,i+.14*np.sin(np.arange(len(z))*2.4),c=np.where(z.supported,'#087f80','#a4afbc'),s=23,edgecolors='white',linewidth=.45)
 a.text(1.13,i,f'{z.supported.sum()}/{len(z)}',ha='right',va='center',size=9)
 vals=t[t.series==labels[i]].MAE.values[:2]
 b.plot(vals,[i,i],color='#aab8c3',lw=2,zorder=1)
 for v,c,m in zip(vals,['#556677','#c75328'],['s','o']):
  b.scatter(v,i,c=c,marker=m,s=46,zorder=3)
a.set_yticks(range(5),ticks)
a.set_ylim(4.5,-.5)
a.set_xlim(0,1.15);a.set_xticks(np.arange(0,1.01,.2))
b.set_xlim(0,1.5)
for ax in (a,b):ax.tick_params(length=0,pad=7)
a.set_xlabel('Maximum Tanimoto similarity')
b.set_xlabel('MAE (pIC50 units)')
from matplotlib.lines import Line2D
def mark(c,m):return Line2D([],[],marker=m,color=c,linestyle='none',markersize=7)
for ax,handles,names in [(a,[mark('#087f80','o'),mark('#a4afbc','o'),Line2D([],[],ls='--',color='#708497')],['Inside','Outside',f'Cutoff {threshold:.4f}']),(b,[mark('#556677','s'),mark('#c75328','o')],['Training mean','Random forest'])]:
 ax.legend(handles,names,loc='upper center',bbox_to_anchor=(.5,-.22),ncol=len(names),frameon=False,fontsize=9,columnspacing=1.3,handlelength=1.3)
for ext in ('png','pdf'):fig.savefig(root/('Figure1.'+ext),dpi=400)

