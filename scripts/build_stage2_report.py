"""Build the stage-2 report from saved assessments; never refit on final test."""
from html import escape
import io
import json
from pathlib import Path
import re

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
PRED=ROOT/'results/stage2/prediction'
DOC=ROOT/'docs/stage2'
FIG=ROOT/'figures/stage2'
DOC.mkdir(parents=True,exist_ok=True)
FIG.mkdir(parents=True,exist_ok=True)
assessment=json.loads((PRED/'prediction_assessment.json').read_text())
sources=json.loads((ROOT/'results/stage2/source_audit/source_table_checks.json').read_text())
test=pd.read_csv(PRED/'final_test_predictions.csv')
ci=assessment['publication_bootstrap_model_minus_zero']
macro=assessment['selected_metrics']['publication_balanced_mae']
zero=assessment['zero_change_metrics']['publication_balanced_mae']

plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
fig,axes=plt.subplots(1,2,figsize=(10,3.7),gridspec_kw={'width_ratios':[1,1.4]})
bars=axes[0].bar(['Zero change','Selected RF'],[zero,macro],color=['#80949c','#167d8d'],width=.55)
axes[0].bar_label(bars,fmt='%.3f',padding=5)
axes[0].set_ylabel('Publication-balanced MAE (pIC50 units)')
axes[0].set_ylim(0,.42)
axes[0].set_title('199 held-out pair observations / 7 papers',fontsize=10)
by_paper=test.assign(difference=test.absolute_error-test.zero_change_error).groupby('publication_id').difference.mean()
axes[1].scatter(by_paper.values,np.full(len(by_paper),.15),s=25,color='#80949c',alpha=.8,label='Individual held-out paper')
axes[1].errorbar(ci['mean_difference'],0,xerr=np.array([[ci['mean_difference']-ci['ci_low']],[ci['ci_high']-ci['mean_difference']]]),fmt='o',color='#167d8d',capsize=7,linewidth=3,label='Mean + publication bootstrap 95% interval')
axes[1].axvline(0,color='#d38542',linestyle='--')
axes[1].set_ylim(-.15,.35);axes[1].set_yticks([])
axes[1].set_xlabel('MAE difference: model minus zero change\nNegative values favor model')
axes[1].set_title('Uncertainty includes no improvement',fontsize=10)
axes[1].legend(loc='upper center',fontsize=7,frameon=False)
fig.tight_layout()
fig.savefig(FIG/'prediction_assessment.svg',bbox_inches='tight')
fig.savefig(FIG/'prediction_assessment.png',dpi=180,bbox_inches='tight')
plt.close(fig)

md=f'''# گزارش مرحلهٔ دوم مقالهٔ سوم — نسخهٔ ۰.۲.۱

تاریخ: ۲۵ نوامبر ۲۰۲۶

## پاسخ به پرسش اصلی

**برای مقاله‌شدن، اضافه‌کردن ادعای پیش‌بینی فعالیت الزام عمومی نیست.** ابزار تحلیل روابط ساختار–فعالیت می‌تواند سهم پژوهشی داشته باشد، اگر مسئله، تفاوت با ابزارهای موجود، ارزیابی و یافتهٔ شیمیایی آن روشن باشد. مقالهٔ SPARFlow در سال ۲۰۲۶ نمونهٔ انتشار یک گردش‌کار SAR و ارزیابی داده است [۱]. این مثال، پذیرش در ژورنال خاص ایرانی یا تازگی پروژهٔ ما را ثابت نمی‌کند. اگر نشریه مقالهٔ کاملاً محاسباتی را نپذیرد، افزودن QSAR به‌خودی‌خود آن محدودیت را برطرف نمی‌کند.

در این مرحله، بخش پیش‌بینی واقعاً پیاده‌سازی و ارزیابی شد. نتیجهٔ فعلی از ادعای «پیش‌بینی معتبر فعالیت مولکول تازه» پشتیبانی نمی‌کند. مسیر پیشنهادی مقاله همچنان توسعه و ارزیابی ابزارِ تحلیل شواهد است.

## چه چیزی به نسخهٔ ۰.۲.۱ اضافه شد؟

- تطبیق مقادیر و نگاشت ساختار هر ۶ شاهد پرتگاه منتخب با جدول ۴ مقالهٔ اصلی تکمیل شد. PDF مقالهٔ Rho توسط پژوهشگر تأمین و جدول و شکل‌های آن بررسی شدند.
- ثبت مستقل شرایط آزمون تأییدشده، بدون تغییر دادهٔ خام یا ورودی منجمد مدل.
- تحلیل حساسیت برچسب پرتگاه در حضور SE گزارش‌شدهٔ فعالیت.
- مدل‌های Ridge و Random Forest برای تغییر فعالیت درون‌آزمون، با انتخاب مدل در دادهٔ توسعه و آزمون کنارگذاشته‌شده بر اساس مقاله.
- زبانهٔ «اعتبارسنجی پژوهشی» در برنامهٔ فارسی، همراه با وضعیت منابع، خروجی ارزیابی و دریافت پروتکل.

فایل HTML پایلوت در `results/pilot_v1` تصویر ثابت نسخهٔ قبلی است. گزارش حاضر و زبانهٔ جدید برنامه وضعیت مرحلهٔ دوم را نشان می‌دهند. هیچ مقاله‌ای سابمیت و هیچ ریپویی منتشر نشده است.

## تطبیق شش پرتگاه منتخب با منبع اصلی

| مقاله | ترکیب‌های A و B | IC50 اصلی A و B، µM | نسبت اختلاف میانگین‌ها | وضعیت |
|---|---|---|---:|---|
| Rho 2010 [۵] | 4g / 4e | 46.18 / 0.19 | 243.05 | جدول ۱ و طرح ۱، ص. 6570 تطبیق شد |
| Khatib 2007 [۲] | 5 / 3 | 14.87 / 0.07 | 212.43 | جدول ۱، ص. 2677، ستون تجربی تطبیق شد |
| Ha 2011 [۳] | 2d / 2a | 0.01 / 1.14 | 114.00 | جدول ۲، ص. 2446؛ SE نیز ثبت شد |
| Criton 2008 [۴] | 3 / 1 | 32 / 0.29 | 110.34 | جدول ۲، ص. 3608 و اسکلت اوره تطبیق شد |
| Criton 2008 [۴] | 2 / 1 | 41 / 0.29 | 141.38 | همان جدول و نگاشت جانشین‌ها تطبیق شد |
| Rho 2010 [۵] | 4g / 4d | 46.18 / 0.097 | 476.08 | همان جدول و نگاشت زنجیره‌های آلکیلی تطبیق شد |

دو مورد Rho نیز اکنون با جدول اصلی و نگاشت ساختارها تطبیق داده شده‌اند. این تکمیلِ شش نمونهٔ منتخب است؛ تمام داده‌های پروژه با جدول اصلی تطبیق داده نشده‌اند و بازبینی انسانی مستقل هنوز انجام نشده است.

### تکمیل بررسی Rho 2010

تمام ۱۵ مقدار جدول ۱، شامل ۱۴ مشتق و اسید کوجیک، با ردیف‌های همان آزمون در دادهٔ خام تطبیق داده شدند و همخوان بودند. ترکیب 4g زنجیرهٔ n-octyl، ترکیب 4e زنجیرهٔ n-hexyl و 4d زنجیرهٔ n-pentyl دارد. بر اساس یادداشت روش شمارهٔ ۱۰، ص. 6571، آزمایش با L-tyrosine، pH برابر 6.5، دمای 37 درجه، زمان ۲۰ دقیقه و خوانش 490 نانومتر انجام شده است [۵]. مقدار 1.5 mM غلظت محلول سوبسترای افزوده‌شده است، نه غلظت نهایی مخلوط. مقادیر جدول میانگین سه آزمایش‌اند؛ SE یا SD برای IC50 گزارش نشده است.

یک ناسازگاری در خود منبع ثبت شد: مقدار IC50 اسید کوجیک در جدول ۱ برابر 87.38 µM و در متن ص. 6569 برابر 97.38 µM است. مقدار دادهٔ ما، 87.38 µM، با جدول همخوان است؛ هیچ اصلاح خودکاری انجام نشد. جدول ۲ مربوط به NO و سمیت سلولی است و به‌جای دادهٔ مهار تیروزیناز استفاده نشد. روند وابسته به طول زنجیره در مقالهٔ اصلی بحث شده است و آن را به‌عنوان کشف شیمیایی تازه معرفی نمی‌کنیم.

این بررسی، سوبسترای دو شاهد منتخب Rho را از «نامشخص» به L-tyrosine در لایهٔ بازبینی مشخص کرد. این شاهدها وارد بنچمارک منجمد L-DOPA نشده‌اند؛ ورودی، تقسیم و نتیجهٔ مدل تغییر نکرده است. فایل‌های `rho2010_table1_checks.csv` و `rho2010_table1_audit.json` در پوشهٔ خروجی بازبینی منابع قرار دارند.

در مقالهٔ Khatib، روش آزمایش سوبسترای L-tyrosine را مشخص می‌کند؛ شرح پایگاه برای این سنجش «نامشخص» بود. این اطلاعات در لایهٔ بازبینی ثبت شد. ورود آن به بنچمارک منجمد L-DOPA انجام نشد. ستون IC50 محاسبه‌شدهٔ آن مقاله هم به‌جای ستون تجربی استفاده نشد. در جدول Criton، خطاهای کنار درصد تولید ملانین، خطای IC50 نیستند؛ برای IC50 خطای ساختگی اختصاص ندادیم.

## یافتهٔ جدیدِ کنترل کیفیت: پرتگاه ۱۱۴برابری حساس است

در Ha 2011، مقادیر 0.01 ± 0.0002 و 1.14 ± 0.48 µM به‌صورت میانگین ± SE، از سه آزمایش گزارش شده‌اند [۳]. با جابه‌جایی هر میانگین به اندازهٔ یک SE گزارش‌شده، اختلاف فعالیت از حدود **64.7 تا 165.3 برابر** تغییر می‌کند. بنابراین برچسب مبتنی بر آستانهٔ ۱۰۰ برابر به این تغییر حساس است.

**این بازه، فاصلهٔ اطمینان یا احتمال درست‌بودن پرتگاه نیست.** فقط تحلیل حساسیت به خطای گزارش‌شده است؛ گردکردن عددها، توزیع خطا و هم‌بستگی آزمایش‌ها را مدل نمی‌کند. نتیجه نیز اثبات نمی‌کند که این جفت پرتگاه نیست. نبود SE برای جفت‌های دیگر، به معنی صفر بودن خطا یا قطعی بودن برچسب آن‌ها نیست.

## پروتکل آزمون پیش‌بینی

هدف، **ΔpIC50 بین دو عضو یک MMP در یک آزمون** بود؛ نه IC50 مطلق یک لیگاند تازه. داده‌ها به تیروزیناز قارچی و L-DOPA طبق شرح منبع محدود شدند: 1,223 شاهد جفت از 33 مقاله. مقادیر pIC50 با رابطهٔ `9 − log10(IC50_nM)` محاسبه و جهت اثر از A به B تعریف شد.

کل مقاله‌ها با seed برابر 20261125 به توسعه و آزمون تقسیم شدند. تمام مولکول‌های ثبت‌شده برای مقاله‌های آزمون از آموزش حذف شدند. 1,024 شاهد برای توسعه و 199 شاهد از 7 مقاله برای آزمون نهایی باقی ماند. هم‌پوشانی مقاله و ساختار دقیق صفر بود. در کنترل تکمیلیِ والد اتصال پس از خنثی‌سازی، پردازش تاتومری و حذف استریوشیمی نیز هم‌پوشانی پیدا نشد؛ اما شمارش تاتومر برای برخی ساختارها به سقف محاسباتی رسید و بررسی تاتومری جامع محسوب نمی‌شود. این کنترل‌ها تفاوت کامل خانواده‌های شیمیایی یا استقلال آزمایشگاهی همهٔ منابع را تضمین نمی‌کنند.

ویژگی‌ها شامل اختلاف 2,048 بیت Morgan، 2,048 بیت مشترک و اختلاف ۶ توصیفگر بودند. دادهٔ جهت معکوس فقط پس از تقسیم اضافه شد. پیش‌بینی دو جهت به‌صورت ضدتقارن ترکیب شد. وزن کل هر مقاله برابر بود. Ridge با alphaهای 10 و 100 و Random Forest با 300 درخت، حداقل برگ 5 و عمق 12، همراه با روش پایهٔ «تغییر صفر» مقایسه شدند. انتخاب مدل فقط در اعتبارسنجی چهاربخشیِ گروه‌بندی‌شده بر اساس مقاله و با حذف مولکول‌های مقاله‌های اعتبارسنجی انجام شد. Random Forest پیش از امتیازدهی آزمون نهایی انتخاب شد.

پروتکل و شناسه‌های تقسیم پیش از برازش ذخیره شدند؛ این یک ارزیابی اکتشافیِ پس‌نگر است و پیش‌ثبت عمومی یا آزمایش آینده‌نگر محسوب نمی‌شود. بررسی کامل جدول و شرایط تمام مقاله‌های مدل هنوز انجام نشده است.

## نتیجهٔ واقعی آزمون نهایی

| معیار | Random Forest منتخب | روش پایهٔ تغییر صفر |
|---|---:|---:|
| MAE با وزن برابر مقاله‌ها | {macro:.6f} | {zero:.6f} |
| MAE با وزن برابر شواهد جفت | {assessment['selected_metrics']['micro_mae']:.6f} | {assessment['zero_change_metrics']['micro_mae']:.6f} |
| RMSE | {assessment['selected_metrics']['rmse']:.6f} | {assessment['zero_change_metrics']['rmse']:.6f} |

کاهش MAE اصلی حدود **{assessment['relative_macro_mae_improvement']*100:.2f}٪** است. اختلاف خطای مدل منهای پایه برابر **{ci['mean_difference']:.6f}** و بازهٔ بوت‌استرپ ۹۵٪ بر اساس بازنمونه‌گیری مقاله‌ها، با 5,000 تکرار، **[{ci['ci_low']:.6f}, {ci['ci_high']:.6f}]** است. چون این بازه صفر را در بر می‌گیرد، بهبود قابل اتکایی اثبات نشده است. برآورد عدم قطعیت هم بر فقط ۷ مقاله تکیه دارد.

در تنها {assessment['similarity_support_coverage']*100:.2f}٪ جفت‌های آزمون، هر دو عضو همسایه‌ای با شباهت Tanimoto حداقل 0.6 در آموزش داشتند. این آستانه معیار اکتشافی پشتوانهٔ ساختاری است و اطمینان کالیبره‌شدهٔ پیش‌بینی نیست.

قاعدهٔ داخلی ما برای بررسی امکان یک ادعای پیش‌بینی محدود، حداقل ۵ مقاله و ۵۰ شاهد آزمون، حداقل ۱۰٪ بهبود MAE و قرارگرفتن کل بازهٔ اختلاف خطا زیر صفر بود. این قاعده **استاندارد پذیرش مجله نیست** و مدل فعلی آن را پاس نکرد. آزمون قواعد سادهٔ نسخهٔ ۰.۱ روی مجموعهٔ دیگری انجام شده بود؛ مقادیر آن را نباید مستقیماً با این آزمون مقایسه کرد.

## چه ادعایی در مقاله قابل دفاع‌تر است؟

عبارت کاری برای ادامهٔ نگارش:

«گردش‌کاری قابل بازتولید برای استخراج و کاوش جفت‌های مولکولی همسان در مهارکننده‌های تیروزیناز، با حفظ بافت آزمون و ردیابی منبع، توسعه یافت. بررسی نمونه‌های منتخب، حساسیت یک برچسب پرتگاه به خطای گزارش‌شده را نشان داد. در ارزیابی اکتشافیِ مقاله‌محور، مدل تغییر فعالیت بهبود قابل اتکایی نسبت به فرض تغییر صفر نشان نداد.»

فعلاً عبارت‌های «پیش‌بینی معتبر فعالیت لیگاند تازه»، «اثبات فعالیت RL10»، «اعتبارسنجی آزمایشگاهی»، «اولین ابزار در جهان» یا «آمادهٔ پذیرش در ژورنال» پشتوانه ندارند. سهم مستقل مقاله باید با ابزارهای موجود و مطالعات قبلی تیروزیناز مقایسه و توسط پژوهشگر تأیید شود؛ ساخت رابط فارسی یا افزودن Random Forest به‌تنهایی نوآوری پژوهشی محسوب نمی‌شود.

## اجرای نسخه و بازتولید

راهنمای نصب و اجرای برنامه در `README_FA.md` است. پس از نصب، `streamlit run app.py` را اجرا کنید. بخش جدید در زبانهٔ «اعتبارسنجی پژوهشی» قرار دارد. این بخش همیشه به مجموعهٔ مرجع همراه برنامه مربوط است.

```bash
python scripts/audit_source_tables.py
python scripts/audit_rho2010_series.py
python scripts/audit_prediction_split.py
python -m pytest -q
python scripts/build_stage2_report.py
```

برای اجرای مجدد برازش کامل، ابتدا خروجی قبلی را حفظ کنید و سپس `python scripts/run_prediction_benchmark.py` را اجرا کنید. فایل‌های اصلی ارزیابی در `results/stage2/prediction`، لایهٔ بازبینی در `data/curation` و خروجی آن در `results/stage2/source_audit` قرار دارند. مدل ذخیره‌شده، پروتکل، خروجی شاهدهای آزمون و تقسیم منجمد همراه کد هستند. آزمون‌های فنی جایگزین تأیید مستقل علمی نیستند.

در محیط مستقل Python 3.12 روی Linux، ۴۲ آزمون پاس شدند؛ این بررسی رفتار رابط، جهت اثر، حذف هم‌پوشانی، محاسبهٔ خطا و حساسیت به SE را پوشش داد. نتیجهٔ آزمون و کنترل فایل‌های مدل در `validation/stage2_validation.json` ثبت می‌شود. راه‌انداز ویندوز در این محیط مستقیماً اجرا نشده است.

## کار بعدی برای آماده‌کردن مقاله

1. بازبینی انسانی مستقل نگاشت ساختارها و تفسیر شش شاهد منتخب؛ نیاز به دریافت PDF برای این شش مورد برطرف شده است.
2. تأیید شرایط و تفسیر چند سری منتخب و مقایسهٔ صریح قابلیت‌ها و یافته‌ها با پیشینه؛ همین پرتگاه‌ها ممکن است در متن مقاله‌های اصلی بحث شده باشند و کشف شیمیایی تازه محسوب نشوند.
3. نگارش روش‌ها و یافته‌ها با ادعای متناسب با شواهد و بررسی راهنمای روز نشریهٔ فارسی منتخب پیش از سابمیت.

اگر هدف پژوهش به مدل پیش‌بینی تغییر کند، دادهٔ همگن‌تر و پوشش شیمیایی بیشتر لازم است. مجموعهٔ آزمون فعلی بعد از مشاهدهٔ نتیجه، معیار انتخاب مدل‌های بعدی نخواهد بود؛ برای ادعای تازه آزمون نهایی دست‌نخوردهٔ دیگری لازم خواهد شد.

## منابع منتخب

۱. SPARFlow، مقالهٔ نرم‌افزار، ۲۰۲۶: https://doi.org/10.1186/s13321-026-01156-y

۲. Khatib 2007، DOI: https://doi.org/10.1021/jm061361d ؛ متن اصلی و جدول: https://www.lookchem.com/FreePDFArticle/55144-50-8.htm

۳. Ha 2011، DOI: https://doi.org/10.1016/j.bmcl.2011.02.064 ؛ متن اصلی و جدول: https://www.lookchem.com/FreePDFArticle_137350-78-8_9033407.htm

۴. Criton 2008، DOI: https://doi.org/10.1016/j.bmcl.2008.04.079 ؛ PDF اصلیِ خوانده‌شده: https://file1.lookchem.com/doi/2022/1/26/84475fef-5359-44b5-b457-71d101acc55e.pdf

۵. Rho 2010، DOI: https://doi.org/10.1016/j.bmcl.2010.09.042 ؛ PDF ارسال‌شده توسط پژوهشگر، جدول ۱ و طرح ۱ ص. 6570، یادداشت روش ۱۰ ص. 6571. شناسهٔ hash فایل در لایهٔ بازبینی ثبت شده است.

متن کامل مقاله‌های ناشر در بسته بازنشر نشده است؛ فایل بازبینی فقط استخراج محدود عددها، نگاشت‌ها و محل شواهد را نگه می‌دارد.
'''

(DOC/'Article3_Tyrosinase_SAR_Stage2_Report_FA.md').write_text(md)

# Minimal renderer for this controlled Markdown source; no third-party runtime needed.
def inline(text):
    text=escape(text)
    text=re.sub(r'\*\*(.*?)\*\*',r'<strong>\1</strong>',text)
    text=re.sub(r'`([^`]+)`',r'<code dir="ltr">\1</code>',text)
    text=re.sub(r'https://[^\s؛<]+',lambda m:f'<a href="{m.group(0)}" dir="ltr">{m.group(0)}</a>',text)
    return text

html=[];table=False;code=False;listed=False
for line in md.splitlines():
    if line.startswith('```'):
        if table:html.append('</tbody></table></div>');table=False
        html.append('</code></pre>' if code else '<pre dir="ltr"><code>');code=not code;continue
    if code:html.append(escape(line)+'\n');continue
    if line.startswith('|'):
        cells=[c.strip() for c in line.strip('|').split('|')]
        if all(re.fullmatch(r'[-: ]+',c) for c in cells):continue
        if not table:html.append('<div class="table-wrap"><table><tbody>');table=True
        html.append('<tr>'+''.join('<td>'+inline(c)+'</td>' for c in cells)+'</tr>');continue
    if table:html.append('</tbody></table></div>');table=False
    if not line.strip():continue
    if line.startswith('# '):html.append('<h1>'+inline(line[2:])+'</h1>')
    elif line.startswith('## '):
        html.append('<h2>'+inline(line[3:])+'</h2>')
        if 'نتیجهٔ واقعی' in line:
            svg=(FIG/'prediction_assessment.svg').read_text()
            svg=svg[svg.index('<svg'):]
            html.append('<figure dir="ltr">'+svg+'<figcaption dir="rtl">مقایسهٔ خطا و عدم قطعیت بر اساس مقاله‌های کنارگذاشته‌شده.</figcaption></figure>')
    elif line.startswith('### '):html.append('<h3>'+inline(line[4:])+'</h3>')
    elif line.startswith('- '):html.append('<p class="item">• '+inline(line[2:])+'</p>')
    else:html.append('<p>'+inline(line)+'</p>')
page='''<!doctype html><html lang="fa" dir="rtl"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>مقالهٔ سوم — گزارش مرحلهٔ دوم</title><style>
body{font:16px/2 Tahoma,Arial,sans-serif;background:#f3f7f9;color:#213a48;margin:0}main{max-width:1060px;margin:36px auto;padding:28px 38px;background:white;border-radius:18px}h1{font-size:27px;color:#125d6d}h2{font-size:21px;border-bottom:1px solid #dce6eb;padding-top:20px}a{color:#096f85;overflow-wrap:anywhere}code,pre{font-family:Consolas,monospace;font-size:13px}pre{background:#edf3f6;padding:18px;overflow:auto;text-align:left}td{padding:10px;border-bottom:1px solid #dce6eb;vertical-align:top}tr:first-child{background:#e8f3f5;font-weight:bold}.table-wrap{overflow-x:auto}table{border-collapse:collapse;width:100%;font-size:14px}figure{margin:24px 0}figure svg{max-width:100%;height:auto}figcaption{color:#526c7d;font-size:14px}strong{color:#125d6d}.item{margin:3px 0}@media(max-width:700px){main{margin:0;padding:18px}h1{font-size:23px}}@media print{body{background:white}main{margin:0;padding:0}h2{break-after:avoid}tr{break-inside:avoid}}
</style></head><body><main>'''+''.join(html)+'</main></body></html>'
(DOC/'Article3_Tyrosinase_SAR_Stage2_Report_FA.html').write_text(page)
print(json.dumps({'report_md':str(DOC/'Article3_Tyrosinase_SAR_Stage2_Report_FA.md'),'report_html':str(DOC/'Article3_Tyrosinase_SAR_Stage2_Report_FA.html'),'source_cases':len(sources['cases'])}))
