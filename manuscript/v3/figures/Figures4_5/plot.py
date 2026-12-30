import pandas as pd,numpy as np,os
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
d=pd.read_csv("activity.csv",float_precision="round_trip")
p=pd.read_csv("papers.csv").observations
s=pd.read_csv("groups.csv").structures
u=pd.read_csv("neighbors.csv",float_precision="round_trip")
allnn=u.all_neighbors.to_numpy()
outnn=u.no_shared_paper.to_numpy()
assert len(u)==sum(s)==472 and len(d)==sum(p)==527
assert (allnn>outnn).sum()==387 and (allnn>=outnn).all()
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
import arabic_reshaper
from bidi.algorithm import get_display
def fa(s): return get_display(arabic_reshaper.reshape(s))
plt.rcParams.update({'font.size':9,'text.color':'#122f45','axes.labelcolor':'#122f45','xtick.color':'#122f45','ytick.color':'#122f45','axes.edgecolor':'#6d8792','axes.spines.right':False,'axes.spines.top':False})
navy='#225779';teal='#007971';red='#b34218'
def pair():
 f,ax=plt.subplots(1,2,figsize=(7.1,3.55));f.subplots_adjust(left=.085,right=.97,bottom=.18,top=.835,wspace=.31)
 for a in ax:
  a.set_axisbelow(True);a.grid(axis='y',color='#d9e3e7',lw=.6);a.tick_params(length=3,pad=4)
 return f,*ax
def title(ax,t,x):
 ax.set_title(fa(t),fontname='DejaVu Sans',fontsize=10,pad=13,weight='bold')
 ax.set_xlabel(fa(x),labelpad=7)
def save(f,name):
 f.savefig(name+'.tif',dpi=600,pil_kwargs={'compression':'tiff_lzw'})
 f.savefig(name+'.png',dpi=400)
f,a,b=pair()
title(a,'ب ـ تعداد مشاهدات هر مقاله','رتبه مقاله بر حسب تعداد مشاهدات')
a.bar(range(1,62),p.values,color=[navy]*10+['#83abae']*51,width=.83)
a.set(xticks=[1,10,20,30,40,50,61],xlim=(0,62),ylim=(0,58))
a.text(15,46,fa('۱۰ مقاله نخست'),weight='bold',color=navy)
a.text(15,39,fa('۲۸۲ مشاهده از ۵۲۷ مشاهده'),color=navy)
title(b,'الف ـ توزیع فعالیت مهاری','pIC₅₀')
b.hist(d.pIC50,bins=np.arange(4,8.751,.25),color=teal,edgecolor='white',linewidth=.75)
b.set(xticks=[4,5,6,7,8,9],xlim=(3.9,9),ylabel=fa('تعداد مشاهدات'))
b.axvline(d.pIC50.median(),ls='--',color=red,lw=1.5)
b.text(.95,.90,fa('میانه  ۵٫۳۱۰'),ha='right',transform=b.transAxes,color=red,weight='bold')
save(f,'TyroSAR_Figure4_Activity')
f,a,b=pair()
title(a,'ب ـ شباهت به نزدیک‌ترین همسایه','همه ساختارهای دیگر')
a.set(xlim=(0,1.02),ylim=(0,1.02),ylabel=fa('با حذف همسایه‌های دارای مقاله مشترک'))
a.plot([0,1],[0,1],ls='--',lw=1,color='#758690')
for ix,col in [(allnn>outnn,navy),(allnn==outnn,red)]:
 a.scatter(allnn[ix],outnn[ix],s=9,alpha=.55,color=col,linewidths=0)
a.text(.05,.88,fa('کاهش در ۳۸۷ ساختار'),color=navy,transform=a.transAxes,weight='bold')
a.text(.05,.78,fa('بدون تغییر در ۸۵ ساختار'),color=red,transform=a.transAxes)
title(b,'الف ـ سهم تجمعی گروه‌های ساختاری','رتبه گروه بر حسب فراوانی')
b.set(xlim=(0,132),ylim=(0,104),xticks=[1,30,60,90,129],ylabel=fa('درصد تجمعی ساختارهای یکتا'))
v=100*s.cumsum().values/len(u)
b.plot(range(1,len(v)+1),v,color=teal,lw=1.8)
b.fill_between(range(1,len(v)+1),v,color=teal,alpha=.08)
b.plot([10,10],[0,v[9]],color=red,ls='--',lw=1)
b.scatter(10,v[9],s=27,color=red,zorder=4)
b.text(21,43,fa('۱۰ گروه نخست'),color=red,weight='bold');b.text(21,32,fa('۵۱٫۱ درصد ساختارها'),color=red)
save(f,'TyroSAR_Figure5_Space')
