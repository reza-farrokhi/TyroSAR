import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from style import fa,save
from pathlib import Path
import os
os.chdir(Path(__file__).parent)
fig,ax=plt.subplots(figsize=(6.23,3.86))
fig.subplots_adjust(0,0,1,1)
ax.set(xlim=(0,100),ylim=(0,100));ax.axis('off')
def block(x,y,w,h,a,b,special=False):
 c='#006861' if special else '#173e5c'
 ax.add_patch(FancyBboxPatch((x-w/2,y-h/2),w,h,boxstyle='round,pad=0,rounding_size=1.7',lw=.85,edgecolor=c,facecolor='#e0f3ee' if special else '#f2f6fa'))
 for dy,t in [(3.1,a),(-3,b)]:ax.text(x,y+dy,fa(t),ha='center',va='center',color=c if dy>0 else '#263d4a')
def arrow(x,u,v):
 ax.annotate('',(x,v),(x,u),arrowprops=dict(arrowstyle='-|>',color='#304b61',lw=1,shrinkA=0,shrinkB=1))
block(50,92,58,15,'پروژهٔ محلی تایروسار','ثبت ورودی‌ها و تنظیمات اجرا',True)
for x,items in [(75,[('داده‌های فعالیت زیستی','شناسهٔ مقاله، گروه و سنجش مشترک'),('کنترل کیفیت و انتخاب داده','بررسی تکرار، گروه و همسایه'),('مدل‌سازی و اعتبارسنجی','ثبت پیش‌بینی و وضعیت پوشش ساختاری')]),(25,[('نتایج محاسبات پیشین','داده‌های داکینگ و دینامیک مولکولی'),('بررسی مشخصات تحلیل','کنترل منبع، واحد و یکنواختی تحلیل'),('ترسیم نمودار','ذخیرهٔ داده، تنظیمات شکل و کد رسم')])]:
 for j,(a,b) in enumerate(items):block(x,71-j*21,47,15,a,b);arrow(x,84.5-j*21,78.5-j*21)
 arrow(x,21.5,15.5)
block(50,8,72,15,'ثبت خروجی هر اجرا در پروژه','نگهداری جداگانهٔ پیش‌بینی و شواهد ساختاری',True)
save(fig,'TyroSAR_Figure1_Workflow')
