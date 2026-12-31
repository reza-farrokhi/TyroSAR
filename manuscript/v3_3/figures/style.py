from matplotlib import font_manager as fm,rcParams
from matplotlib.text import Text
from matplotlib.ticker import FuncFormatter,ScalarFormatter
from pathlib import Path
from lxml import etree as ET
import re
from bidi.algorithm import get_display
import arabic_reshaper
rcParams['svg.fonttype']='none'
rcParams['svg.hashsalt']='TyroSAR'
mapping={}
def fa(s):
 t=get_display(arabic_reshaper.reshape(s));mapping[t]=s
 return t
def number(v,i):
 return '۰' if abs(v)<1e-9 else f'{v:.3f}'.rstrip('0').rstrip('.').translate(str.maketrans('0123456789.','۰۱۲۳۴۵۶۷۸۹٫'))
font=Path(__file__).resolve().parent/'fonts'/'NotoNaskhArabic-Bold.ttf'
if font.exists():fm.fontManager.addfont(font)
else:fm.findfont('Noto Naskh Arabic',fallback_to_default=False)
def save(f,name):
 width=14 if 'Figure7_' in name else 15.8 if 'Figure1_' in name else 16 if 'Figure1' in name else 15.7
 size=9*f.get_figwidth()*2.54/width
 for ax in f.axes:
  for axis in (ax.xaxis,ax.yaxis):
   if isinstance(axis.get_major_formatter(),ScalarFormatter):axis.set_major_formatter(FuncFormatter(number))
  ax.tick_params(pad=3)
 f.canvas.draw()
 for t in f.findobj(Text):
  s=t.get_text()
  if not s:continue
  t.set_fontfamily(['Noto Naskh Arabic','DejaVu Sans'] if any(ord(c)>1500 and c not in '₅₀' for c in s) else ['DejaVu Sans'])
  t.set_weight('bold');t.set_fontsize(size if any(ord(c)>1500 for c in s) else size*.91)
 f.savefig(name+'.tif',dpi=600,pil_kwargs={'compression':'tiff_lzw'})
 f.savefig(name+'.png',dpi=400)
 f.savefig(name+'.svg')
 z=ET.parse(name+'.svg')
 for t in z.xpath('//*[local-name()="text"]'):
  s=t.text or ''
  if any(ord(c)>1500 and c not in '₅₀' for c in s):
   for k in sorted(mapping,key=len,reverse=True):
    if k in s:s=s.replace(k,mapping[k]);break
   t.text=s
   t.set('style',t.get('style','')+";font-family:'B Mitra','Noto Naskh Arabic',serif;font-weight:bold")
 z.write(name+'.svg',encoding='UTF-8',xml_declaration=True)
