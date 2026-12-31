from pathlib import Path
import os,numpy as np,pandas as pd
os.chdir(Path(__file__).resolve().parent)
d=pd.read_csv('heldout.csv',float_precision='round_trip')
keys=['Mean','Ridge','SVR','RandomForestRegressor']
err=d[keys].sub(d.pIC50,axis=0).abs()
a=err.groupby(d.publication_id).mean()
n=d.groupby('publication_id').size()
delta=a.RandomForestRegressor-a.Mean
boot=np.random.default_rng(20261209).choice(delta.to_numpy(),(10000,len(a))).mean(axis=1)
assert len(d)==527 and len(a)==61 and sum(delta<0)==31
print('RF vs mean',delta.mean(),np.percentile(boot,[2.5,97.5]))
b=pd.DataFrame(dict(macro_MAE=a.mean(),MAE=err.mean(),RMSE=err.pow(2).mean()**.5,abs_error_ge_1=err.ge(1).sum()))
b.to_csv('metrics.csv')
for mask in [n<=5,n>5]:
 print(mask.sum(),n[mask].sum(),delta[mask].mean())
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
import arabic_reshaper
from bidi.algorithm import get_display
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from style import fa, save
plt.rcParams.update({'font.size':9,'text.color':'#122f45','axes.labelcolor':'#122f45','xtick.color':'#122f45','ytick.color':'#122f45','axes.edgecolor':'#6d8792','axes.spines.right':False,'axes.spines.top':False})
navy='#225779';teal='#007971';red='#b34218'
f,ax=plt.subplots(figsize=(7.1,3.55));f.subplots_adjust(left=.11,right=.98,bottom=.215,top=.96)
z=delta.sort_values()
bars=ax.bar(np.arange(1,62),z.values,color=np.where(z<0,teal,red),width=.82)
for bar,value in zip(bars,z.values):
 if value>0:bar.set_hatch("///");bar.set_edgecolor("#572010")
ax.set(xlim=(0,62),ylim=(-.5,.5),xticks=[1,10,20,30,40,50,61],yticks=np.arange(-4,5,2)/10)
ax.set_axisbelow(True);ax.grid(axis='y',color='#d9e3e7',lw=.6);ax.axhline(0,color='#304650',lw=.9)
ax.set_xlabel(fa('رتبه مقاله بر اساس اختلاف خطا'),labelpad=7)
ax.set_ylabel(fa('اختلاف میانگین قدر مطلق خطا'))
for xx,yy,t,c in [(4,.31,'خطای کمتر جنگل تصادفی در ۳۱ مقاله',teal),(32,-.35,'خطای کمتر مدل مرجع در ۳۰ مقاله',red)]:
 ax.text(xx,yy,fa(t),color=c,fontsize=10,weight='bold')
save(f,'TyroSAR_Figure6_Paired_Errors')
f,ax=plt.subplots(2,2,figsize=(6.6,5.75),sharex=True,sharey=True)
f.subplots_adjust(left=.11,right=.98,bottom=.115,top=.925,hspace=.30,wspace=.10)
for x,k,txt,col in zip(ax.ravel(),['RandomForestRegressor','Mean','SVR','Ridge'],['جنگل تصادفی','میانگین وزنی آموزش','رگرسیون بردار پشتیبان','رگرسیون ریج'],[teal,'#66508c',navy,'#964d22']):
 x.set(xlim=(3.4,8.7),ylim=(3.4,8.7),xticks=range(4,9),yticks=range(4,9),aspect='equal')
 x.grid(color='#e1e9ed',lw=.55);x.set_axisbelow(True)
 x.plot([3.4,8.7],[3.4,8.7],ls='--',color='#394550',lw=1)
 x.scatter(d.pIC50,d[k],s=7,alpha=.42,c=col,linewidths=0)
 x.set_title(fa(txt),fontsize=10.4,fontweight='bold',pad=6)
f.text(.53,.019,'pIC₅₀    '+fa('مشاهده‌شده'),ha='center',fontsize=10)
f.text(.057,.52,'pIC₅₀    '+fa('پیش‌بینی‌شده'),rotation=90,ha='center',va='center',fontsize=10)
save(f,'TyroSAR_Figure7_Predictions')
high=d.pIC50.ge(7)
print('Ranges',d[['pIC50']+keys].agg(['min','max']))
print('High activity',high.sum(),d.loc[high,keys].lt(d.pIC50[high],axis=0).sum())
