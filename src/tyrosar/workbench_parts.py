"""Shared, escaped visual components for the local app and its HTML preview."""
from __future__ import annotations
import base64
from html import escape
import json
from pathlib import Path
import re

VIEWS = {'overview': 'فضای کار', 'projects': 'پروژه‌ها', 'explorer': 'کاوش ساختار–فعالیت',
         'roadmap': 'رودمپ پژوهش', 'assets': 'فایل‌ها و منابع', 'runs': 'تاریخچهٔ اجرا', 'bank': 'بانک داده', 'models': 'بانک مدل و امتیازدهی', 'evidence':'داکینگ و دینامیک', 'reference':'مطالعهٔ مرجع مقالهٔ دوم', 'evaluation':'ارزیابی علمی'}
ROADMAP = [
 (1, 'دامنه و سؤال پژوهش', 'مشخصات ثبت شده', 'مرز قابلیت‌ها و سؤال علمی نسخهٔ اول مشخص شده است.', 'done'),
 (2, 'ممیزی داده و مدل', 'ممیزی ثبت شده', 'منشأ، نسخه و وضعیت دسترسی دارایی‌ها مشخص شده‌اند.', 'done'),
 (3, 'پروتکل ارزیابی', 'پروتکل ثبت شده', 'تقسیم‌ها و معیارها ثبت شده‌اند؛ آزمون خارجی تازه هنوز نیازمند داده است.', 'done'),
 (4, 'پروژه و ثبت اجرا', 'قابل استفاده', 'ساخت و بازکردن پروژه، نگهداری ورودی و تنظیمات و تاریخچهٔ اجرا.', 'done'),
 (5, 'بانک داده و کنترل کیفیت', 'قابل استفاده', 'ورود CSV، تبدیل واحد، بررسی ردیف‌ها و مقایسهٔ منابع.', 'done'),
 (6, 'بانک مدل و آموزش', 'قابل استفاده', 'رگرسیون، امتیازدهی و ارزیابی داخلی.', 'done'),
 (7, 'نتایج داکینگ و MD', 'قابل استفاده', 'ورود دادهٔ عددی، کنترل سازگاری و بازتولید شکل‌ها.', 'done'),
 (8, 'مطالعهٔ مرجع مقالهٔ دوم', 'در انتظار MD نهایی', 'کنترل مدل‌ها، کاندیدها و داکینگ اکتشافی.', 'planned'),
 (9, 'ارزیابی علمی و کاربردی', 'ارزیابی داخلی', 'آزمون خارجی و مشارکت کاربران هنوز انجام نشده است.', 'planned'),
 (10, 'انتشار و آزمون Windows', 'بستهٔ آزمایشی', 'آزمون بومی ویندوز و بازتولید مستقل باقی است.', 'current'),
 (11, 'نهایی‌کردن مقاله', 'برنامه‌ریزی شده', 'تطبیق ادعاها، شکل‌ها و فایل‌های همراه با نتیجهٔ واقعی.', 'planned'),
 (12, 'مدارک و سابمیت', 'برنامه‌ریزی شده', 'تأیید نویسندگان و ارسال نسخهٔ نهایی.', 'planned'),
]
KIND_LABELS = {'dataset': 'دادهٔ سنجش', 'provenance': 'ردیابی منبع', 'configuration': 'تنظیمات',
               'references': 'ارجاع‌ها', 'model': 'فایل مدل', 'document': 'مستند'}
STATUS_LABELS = {'completed': 'کامل', 'running': 'در حال اجرا', 'failed': 'ناموفق', 'interrupted': 'متوقف‌شده'}


def fa(value):
    return str(value).translate(str.maketrans('0123456789', '۰۱۲۳۴۵۶۷۸۹'))


def icon(name, size=20):
    paths = {
      'grid': '<rect x="3" y="3" width="7" height="7" rx="1.5"/><rect x="14" y="3" width="7" height="7" rx="1.5"/><rect x="3" y="14" width="7" height="7" rx="1.5"/><rect x="14" y="14" width="7" height="7" rx="1.5"/>',
      'folder': '<path d="M3 7a2 2 0 0 1 2-2h5l2 2h7a2 2 0 0 1 2 2v10H3z"/>',
      'molecule': '<path d="m12 3 8 4.5v9L12 21l-8-4.5v-9zM12 3v7m8-2.5-8 2.5-8-2.5m8 2.5v11"/>',
      'roadmap': '<circle cx="6" cy="5" r="2"/><circle cx="18" cy="12" r="2"/><circle cx="6" cy="19" r="2"/><path d="M8 5h4a5 5 0 0 1 5 5M16 14a5 5 0 0 1-5 5H8"/>',
      'database': '<ellipse cx="12" cy="5" rx="8" ry="3"/><path d="M4 5v7c0 1.7 3.6 3 8 3s8-1.3 8-3V5M4 12v7c0 1.7 3.6 3 8 3s8-1.3 8-3v-7"/>',
      'clock': '<circle cx="12" cy="12" r="9"/><path d="M12 7v5l3 2"/>',
      'arrow': '<path d="M19 12H5m6-6-6 6 6 6"/>',
      'check': '<path d="m5 12 4 4L19 6"/>',
      'file': '<path d="M6 3h8l4 4v14H6zM14 3v5h5M9 12h6m-6 4h6"/>',
      'shield': '<path d="m12 3 8 3v6c0 5-8 9-8 9s-8-4-8-9V6z"/><path d="m8 12 3 3 5-6"/>',
    }
    return f'<svg xmlns="http://www.w3.org/2000/svg" width="{size}" height="{size}" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.65" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">{paths.get(name, paths["file"])}</svg>'


def svg_images(markup, color='#5c9187'):
    """Use SVG image sources: Streamlit's HTML sanitizer omits inline SVG tags."""
    def convert(match):
        svg = match[0].replace('stroke="currentColor"', f'stroke="{color}"')
        width = re.search(r'width=[\"\x27]([0-9.]+)', svg)
        height = re.search(r'height=[\"\x27]([0-9.]+)', svg)
        dims = f' width="{width[1]}"' if width else ''
        dims += f' height="{height[1]}"' if height else ''
        encoded = base64.b64encode(svg.encode()).decode()
        return f'<img class="ws-svg" src="data:image/svg+xml;base64,{encoded}"{dims} alt="">'
    return re.sub(r'<svg\b.*?</svg>', convert, markup, flags=re.S)


def stylesheet():
    font = base64.b64encode((Path(__file__).parent / 'ui_assets/NotoKufiArabic-Regular.ttf').read_bytes()).decode()
    return '''@font-face{font-family:TyroNoto;src:url(data:font/ttf;base64,'''+font+''') format('truetype');font-display:swap}
:root{--ink:#172e3c;--muted:#75848d;--teal:#13877e;--teal-soft:#e9f5f2;--line:#e4e9ec;--paper:#fff;--bg:#f4f6f8;--nav:#142b38}
.ws-page,.ws-page *{box-sizing:border-box}.ws-page{direction:rtl;text-align:right;font-family:TyroNoto,Tahoma,sans-serif;color:var(--ink);font-size:12px;line-height:2}.ws-page h1,.ws-page h2,.ws-page h3,.ws-page p{margin:0}.ws-page h1{font-size:27px;font-weight:600;letter-spacing:-.7px;line-height:1.75}.ws-page h2{font-size:15px;font-weight:600}.ws-page h3{font-size:13px;font-weight:600}.ws-page a{text-decoration:none;color:inherit}.ws-page .latin{font-family:Arial,sans-serif;direction:ltr;unicode-bidi:isolate;display:inline-block;letter-spacing:.1px}.ws-kicker{font-size:10px;color:var(--teal);font-weight:bold;letter-spacing:.5px;margin-bottom:8px}.ws-muted{color:var(--muted)}.ws-tiny{font-size:10px}.ws-topline{display:flex;justify-content:space-between;align-items:center;margin-bottom:26px;gap:12px}.ws-breadcrumb{font-size:10px;color:var(--muted)}.ws-tag{display:inline-flex;align-items:center;gap:6px;border:1px solid var(--line);border-radius:20px;padding:3px 11px;background:white;font-size:10px;color:#627683;white-space:nowrap}.ws-tag.good{background:var(--teal-soft);color:#16786c;border-color:#d5ebe4}.ws-dot{width:6px;height:6px;border-radius:50%;background:#34a38a;display:inline-block}.ws-hero{display:grid;grid-template-columns:1fr 200px;gap:28px;align-items:center;background:var(--paper);border:1px solid var(--line);border-radius:18px;padding:30px 32px;position:relative;overflow:hidden}.ws-hero:before{content:'';position:absolute;inset:0 auto 0 0;width:5px;background:#d1e9e1}.ws-hero p{margin-top:11px;color:#74818a;max-width:570px;font-size:11px;line-height:2.2}.ws-hero .ws-tags{display:flex;gap:7px;flex-wrap:wrap;margin-top:18px}.ws-mol{background:linear-gradient(140deg,#f7faf8,#f0f7f5);border:1px solid #e6eeea;border-radius:15px;padding:12px;text-align:center}.ws-mol svg{width:150px;height:113px;max-width:100%}.ws-mol-label{font-size:9px;color:#789087}.ws-actions{display:flex;gap:9px;align-items:center;margin-top:20px;flex-wrap:wrap}.ws-btn{display:inline-flex;gap:9px;align-items:center;justify-content:center;border:1px solid var(--line);background:#fff;border-radius:9px;color:var(--ink);padding:9px 16px;font-family:inherit;font-size:10px;cursor:pointer;line-height:2}.ws-btn.primary{background:var(--teal);border-color:var(--teal);color:white}.ws-btn:hover{filter:brightness(.97)}.ws-metrics{display:grid;grid-template-columns:repeat(4,1fr);gap:14px;margin:20px 0 28px}.ws-metric{background:white;border:1px solid var(--line);border-radius:13px;padding:16px 19px}.ws-metric-top{display:flex;justify-content:space-between;gap:8px;align-items:center;color:#8aa09e}.ws-metric-label{font-size:10px;color:#73818b}.ws-metric-number{display:block;font-family:Arial,TyroNoto,sans-serif;font-size:29px;font-weight:600;line-height:1.7;color:var(--ink);margin-top:5px}.ws-metric-note{font-size:9px;color:#99a3aa}.ws-columns{display:grid;grid-template-columns:1.5fr 1fr;gap:20px;align-items:start}.ws-card{border:1px solid var(--line);background:white;border-radius:14px;overflow:hidden}.ws-card-head{display:flex;align-items:center;justify-content:space-between;gap:10px;padding:19px 22px 15px}.ws-link{color:var(--teal)!important;font-size:10px}.ws-card-body{padding:0 22px 20px}.ws-file-row{display:flex;align-items:center;gap:12px;padding:13px 0;border-top:1px solid #f0f2f4}.ws-file-icon{width:35px;height:40px;border-radius:9px;background:#edf5f2;color:#39887c;display:flex;align-items:center;justify-content:center;flex-shrink:0}.ws-file-text{flex:1;min-width:0}.ws-file-name{font-family:Arial,TyroNoto,sans-serif;font-size:11px;font-weight:600;white-space:nowrap;overflow:hidden;text-overflow:ellipsis;direction:ltr;text-align:right}.ws-file-sub{font-size:9px;color:#8a969d;margin-top:1px}.ws-file-state{font-size:9px;color:#4b9282;white-space:nowrap}.ws-track{padding:0 22px 22px}.ws-step{display:flex;gap:12px;position:relative;padding:11px 0}.ws-step:not(:last-child):after{content:'';position:absolute;width:1px;background:#e6eeeb;right:12px;top:37px;bottom:-10px}.ws-step-number{background:#edf5f1;color:#4d9383;width:25px;height:25px;border:1px solid #e1ece6;border-radius:50%;display:flex;align-items:center;justify-content:center;font-size:10px;flex-shrink:0;z-index:1}.ws-step.current .ws-step-number{background:var(--teal);color:white;border-color:var(--teal)}.ws-step.future .ws-step-number{background:#f6f7f8;color:#aab1b5;border-color:#edf0f2}.ws-step-title{font-size:11px;line-height:1.8}.ws-step-desc{font-size:9px;color:#929ca3;margin-top:2px}.ws-step-state{font-size:8px;color:#409481;margin-right:auto;padding-right:6px;white-space:nowrap}.ws-note{display:flex;gap:11px;border:1px solid #e0eae5;background:#f0f7f3;border-radius:12px;padding:16px 19px;margin-top:18px;color:#517b6f;font-size:10px;align-items:flex-start}.ws-note svg{flex-shrink:0;margin-top:2px}.ws-section-title{display:flex;justify-content:space-between;align-items:center;margin:24px 0 13px}.ws-mini-cards{display:grid;grid-template-columns:repeat(3,1fr);gap:13px}.ws-mini{display:block;border:1px solid var(--line);background:white;border-radius:12px;padding:17px}.ws-mini-title{display:flex;justify-content:space-between;align-items:center;color:#4e7a74;margin-bottom:7px}.ws-mini p{font-size:9px;color:#8a969e;margin-top:6px}.ws-table{width:100%;border-collapse:collapse;font-size:10px}.ws-table th{color:#8e9ba3;font-size:9px;font-weight:400;background:#fafbfc}.ws-table th,.ws-table td{padding:13px 15px;border-bottom:1px solid #edf1f3;text-align:right}.ws-table tr:last-child td{border-bottom:0}.ws-table .path{font-family:Arial,sans-serif;font-size:10px;direction:ltr;unicode-bidi:isolate}.ws-page .ws-empty{padding:28px;text-align:center;color:#98a3aa}.ws-foot{display:flex;justify-content:space-between;gap:12px;color:#a4aeb5;font-size:9px;margin-top:30px;padding-top:16px;border-top:1px solid #e4e9ec}.ws-page .ws-roadmap-list{display:grid;grid-template-columns:repeat(2,1fr);gap:15px}.ws-roadmap-box{padding:19px;border:1px solid var(--line);border-radius:12px;background:white;display:flex;gap:13px}.ws-roadmap-box.current{border-color:#9fcfc0;background:#f4faf7}.ws-roadmap-box p{font-size:10px;color:#8b979f;margin-top:5px}.ws-pill{font-size:9px;padding:1px 9px;border-radius:9px;background:#f1f3f5;color:#8c989f;display:inline-block}.ws-pill.good{background:#e8f4ef;color:#32846d}.ws-pill.current{background:#def0e9;color:#13877e}
@media(max-width:850px){.ws-hero{grid-template-columns:1fr 140px;padding:24px;gap:15px}.ws-columns{grid-template-columns:1fr}.ws-metrics{gap:9px}.ws-metric{padding:12px}.ws-metric-number{font-size:25px}.ws-mini-cards{grid-template-columns:1fr}}
@media(max-width:560px){.ws-hero{grid-template-columns:1fr}.ws-mol{display:none}.ws-page h1{font-size:23px}.ws-metrics{grid-template-columns:repeat(2,1fr)}.ws-page .ws-roadmap-list{grid-template-columns:1fr}.ws-topline{margin-bottom:15px}.ws-table th,.ws-table td{padding:9px 8px}}
.ws-svg{vertical-align:middle;flex-shrink:0}.ws-mol img.ws-svg{width:150px;height:113px;max-width:100%}.ws-note img.ws-svg{margin-top:2px;flex-shrink:0}
'''


def navigation_link(view, label, primary=False):
    return f'<a class="ws-btn{" primary" if primary else ""}" href="?workspace={escape(view)}" data-view="{escape(view)}" target="_self">{escape(label)}{icon("arrow",16)}</a>'


def home_markup(project_data, summary, molecule_svg, *, reference=False):
    data = project_data or {}
    summary = summary or {}
    title = data.get('name') or 'از داده تا تصمیم پژوهشی'
    subtitle = data.get('description') or 'داده، شواهد و مسیر پژوهشت را در یک فضای محلی و قابل پیگیری کنار هم نگه دار.'
    assets = data.get('assets', [])
    runs = data.get('runs', [])
    metrics = [(summary.get('input_rows', '—'), 'ردیف دادهٔ ورودی', 'با حفظ اطلاعات منبع', 'database'),
               (summary.get('distinct_input_smiles', '—'), 'ساختار ورودی', 'بر پایهٔ SMILES ثبت‌شده', 'molecule'),
               (summary.get('eligible_observations', '—'), 'فعالیت واجد شرایط', 'پس از کنترل زمینهٔ سنجش', 'shield'),
               (len(runs), 'اجرای ثبت‌شده', 'ورودی و خروجی قابل پیگیری', 'clock')]
    cards = ''.join(f'<div class="ws-metric"><div class="ws-metric-top"><span class="ws-metric-label">{label}</span>{icon(ic,19)}</div><span class="ws-metric-number">{fa(format(value,",") if isinstance(value,int) else value)}</span><span class="ws-metric-note">{note}</span></div>' for value,label,note,ic in metrics)
    rows = ''.join(f'<div class="ws-file-row"><div class="ws-file-icon">{icon("file",18)}</div><div class="ws-file-text"><div class="ws-file-name">{escape(a["name"])}</div><div class="ws-file-sub">{KIND_LABELS.get(a["kind"],"فایل")} · <span class="latin">SHA256 {escape(a["sha256"][:10])}</span></div></div><span class="ws-file-state">ثبت شده</span></div>' for a in assets[:4]) or '<div class="ws-empty">برای شروع، یک پروژه بساز یا پروژهٔ نمونه را باز کن.</div>'
    steps = ''.join(f'<div class="ws-step {"current" if number==10 else "future" if number==11 else ""}"><div class="ws-step-number">{icon("check",12) if number<8 else fa(number)}</div><div><div class="ws-step-title">{escape(label)}</div><div class="ws-step-desc">{escape(status)}</div></div><span class="ws-step-state">{"اکنون" if number==10 else ""}</span></div>' for number,label,status,_,_ in ROADMAP[:10])
    source_label = 'منبع مرجع همراه برنامه' if reference else 'دادهٔ اجرای فعال پروژه' if summary else 'پروژهٔ آمادهٔ شروع'
    return f'''<div class="ws-page"><div class="ws-topline"><div class="ws-breadcrumb">فضای پژوهش <span style="padding:0 9px">/</span> نمای کلی</div><span class="ws-tag"><span class="ws-dot"></span> روی کامپیوتر شما</span></div>
<section class="ws-hero"><div><div class="ws-kicker">فضای کار پژوهشی</div><h1>{escape(title)}</h1><p>{escape(subtitle)}</p><div class="ws-tags"><span class="ws-tag good"><span class="latin">{escape(data.get('primary_species','Agaricus bisporus'))}</span></span><span class="ws-tag">{source_label}</span></div><div class="ws-actions">{navigation_link('explorer','ورود به کاوشگر',True)}{navigation_link('bank','بانک داده')}{navigation_link('projects','مدیریت پروژه')}</div></div><div class="ws-mol">{molecule_svg}<div class="ws-mol-label">ساختار نمونهٔ کوجیک‌اسید</div></div></section>
<div class="ws-metrics">{cards}</div><div class="ws-columns"><section class="ws-card"><div class="ws-card-head"><h2>فایل‌های پروژه</h2><a class="ws-link" href="?workspace=assets" data-view="assets">مشاهدهٔ همه ←</a></div><div class="ws-card-body">{rows}</div></section><section class="ws-card"><div class="ws-card-head"><h2>مسیر پژوهش</h2><a class="ws-link" href="?workspace=roadmap" data-view="roadmap">۱۲ گام ←</a></div><div class="ws-track">{steps}</div></section></div>
<div class="ws-section-title"><h2>ادامهٔ کار با شواهد موجود</h2><span class="ws-tiny ws-muted">قابلیت‌های نسخهٔ قبلی در دسترس‌اند</span></div><div class="ws-mini-cards"><a class="ws-mini" href="?workspace=explorer" data-view="explorer"><div class="ws-mini-title">{icon('molecule',21)}{icon('arrow',15)}</div><h3>کاوش ساختار–فعالیت</h3><p>جست‌وجوی مولکول، مقایسهٔ جفت‌ها و بررسی شواهد.</p></a><a class="ws-mini" href="?workspace=runs" data-view="runs"><div class="ws-mini-title">{icon('clock',21)}{icon('arrow',15)}</div><h3>تاریخچهٔ قابل پیگیری</h3><p>هر اجرا کنار ورودی، تنظیمات و خروجی خودش باقی می‌ماند.</p></a><a class="ws-mini" href="?workspace=roadmap" data-view="roadmap"><div class="ws-mini-title">{icon('roadmap',21)}{icon('arrow',15)}</div><h3>گام بعدی روشن</h3><p>بخش‌های آماده، برنامه‌ریزی‌شده و در انتظار داده را ببین.</p></a></div>
<div class="ws-note">{icon('shield',20)}<div>مقایسه‌ها به گونه، نوع سنجش و زمینهٔ آزمون وابسته‌اند. شواهد همسایه، فعالیت آزمایشگاهی مولکول تازه محسوب نمی‌شوند.</div></div><div class="ws-foot"><span>داده و محاسبه در فضای محلی شما</span><span class="latin">TyroSAR · Research 0.10.0</span></div></div>'''


def roadmap_markup():
    rows = ''.join(f'<div class="ws-roadmap-box {status}"><div class="ws-step-number">{icon("check",12) if status=="done" else fa(n)}</div><div><h3>{escape(title)}</h3><p>{escape(desc)}</p><span class="ws-pill {"good" if status=="done" else status}">{escape(label)}</span></div></div>' for n,title,label,desc,status in ROADMAP)
    return f'<div class="ws-page"><div class="ws-kicker">مسیر محصول و مقاله</div><h1>هر گام، یک خروجی روشن</h1><p class="ws-muted" style="margin:8px 0 25px">ثبت پروتکل، اجرای مدل یا اعتبارسنجی زیستی نیست. وضعیت هر گام با نوع خروجی آن مشخص شده است.</p><div class="ws-roadmap-list">{rows}</div></div>'


def assets_markup(data):
    rows = ''.join(f'<tr><td class="path">{escape(a["name"])}</td><td>{KIND_LABELS.get(a["kind"],"فایل")}</td><td>{fa(round(a["bytes"]/1024,1))} KB</td><td><span class="latin">{escape(a["sha256"][:12])}</span></td></tr>' for a in data.get('assets', []))
    return f'<div class="ws-page"><div class="ws-kicker">منابع همین پروژه</div><h1>فایل‌ها و منابع</h1><p class="ws-muted" style="margin:8px 0 24px">هر فایل با نسخهٔ خودش ثبت می‌شود؛ ورودی اصلی در کنار نتیجه باقی می‌ماند.</p><section class="ws-card"><table class="ws-table"><thead><tr><th>نام فایل</th><th>نوع</th><th>اندازه</th><th>شناسهٔ محتوا</th></tr></thead><tbody>{rows}</tbody></table></section></div>'


def runs_markup(data):
    rows = ''.join(f'<tr><td class="path">{escape(r["run_id"][-8:])}</td><td>{"تحلیل سنجش‌ها" if r["kind"]=="assay_analysis" else "کنترل کیفیت داده" if r["kind"]=="dataset_qc" else "مقایسهٔ دیتاست‌ها" if r["kind"]=="dataset_overlap" else escape(r["kind"])}</td><td><span class="ws-pill {"good" if r["status"]=="completed" else ""}">{STATUS_LABELS.get(r["status"],r["status"])}</span></td><td>{fa(len(r["input_assets"]))} فایل</td><td>{fa(len(r.get("outputs",[])))} فایل</td></tr>' for r in reversed(data.get('runs', [])))
    return f'<div class="ws-page"><div class="ws-kicker">تاریخچهٔ همین پروژه</div><h1>از ورودی تا نتیجه</h1><p class="ws-muted" style="margin:8px 0 24px">هر اجرای واقعی، وضعیت و فایل‌های خودش را دارد. اجرای ناموفق به‌عنوان نتیجهٔ کامل نمایش داده نمی‌شود.</p><section class="ws-card"><table class="ws-table"><thead><tr><th>اجرا</th><th>کار</th><th>وضعیت</th><th>ورودی</th><th>خروجی</th></tr></thead><tbody>{rows}</tbody></table>{"" if rows else '<div class="ws-empty">هنوز اجرایی ثبت نشده است.</div>'}</section></div>'
