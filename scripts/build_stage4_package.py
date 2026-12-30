"""Assemble the Stage4local release and its self-contained HTML preview."""
from __future__ import annotations
from datetime import datetime,timezone
import csv
import hashlib
import json
from pathlib import Path
import re
import shutil
import zipfile

ROOT=Path(__file__).resolve().parents[1]
OUTPUT=ROOT.parent.parent/'outputs'
OUTPUT.mkdir(exist_ok=True)
validation=ROOT/'validation/stage4'
tests=(validation/'pytest_results.txt').read_text()
assert re.search(r'107 passed',tests)
browser=json.loads((validation/'browser_checks.json').read_text())
assert browser['all_app_svg_images_loaded'] and browser['same_project_preserved_after_quick_link']
assert browser['legacy_tabs']==9 and not browser['app_page_errors'] and not browser['app_exception_count']
assert browser['preview_nav_views_tested']==6 and browser['preview_tabs_tested']==9
assert not browser['preview_external_requests'] and not browser['preview_page_errors'] and not browser['preview_mobile_horizontal_overflow']
preservation=json.loads((validation/'scientific_preservation.json').read_text())
assert preservation['existing_scientific_modules_unchanged']==11
assert preservation['existing_data_config_results_files_unchanged']==81 and preservation['removed_files']==0
replay=json.loads((validation/'reference_replay.json').read_text())
assert replay['all_byte_identical'] and replay['table_count']==16
portable=json.loads((validation/'project_portability.json').read_text())
assert portable['project_zip_portability_verified']

checks=dict(stage=4,software_version='0.5.0',date='2026-12-11',status='implemented_and_verified_on_Linux',
 base_software='TyroSAR0.4.0',rewrite_from_scratch=False,
 implemented=['create_local_project','save_notes_and_view','reopen_project','portable_full_project_zip','content_hash_registry','run_status_and_artifacts_ledger','existing_analysis_in_project','roadmap_status_display','workbench_visual_shell','self_contained_HTML_preview'],
 previous_explorer_tabs_preserved=9,existing_scientific_modules_unchanged=11,
 existing_scientific_data_config_result_files_unchanged=81,original_files_removed=0,
 pytest_passed=107,prior_tests_preserved_and_passed=88,new_project_tests_passed=19,
 legacy_UI_test_change='Only initialization route selects retained explorer; original assertions unchanged',
 reference_csv_tables_byte_identical=16,reference_replay_is_new_biological_validation=False,
 project_zip_reopen_verified=True,Persian_and_spaced_paths_verified_on_Linux=True,
 actual_browser_smoke_test=True,preview_navigation_views=6,preview_tabs=9,
 preview_widths_px=[1440,390],preview_external_requests=0,
 new_model_fit=False,new_potency_predictor_implemented=False,new_docking_or_MD=False,
 external_test_or_user_study_performed=False,native_Windows_execution_verified=False,
 windows_delivery='Python3.12program with existing BAT launcher; not a standalone EXE installer',
 next_roadmap_step=5)
(validation/'stage4_completion_check.json').write_text(json.dumps(checks,ensure_ascii=False,indent=2)+'\n')

report='''# گام چهارم — مدیریت پروژه و ثبت اجرا روی همان نرم‌افزار

۱۱ دسامبر ۲۰۲۶ / ۲۰ آذر ۱۴۰۵. نسخهٔ نرم‌افزار: TyroSAR Local Workbench0.5.0.

**گام چهارم روی TyroSAR0.4.0 پیاده‌سازی شد؛ نرم‌افزار از ابتدا نوشته نشد.** صفحهٔ فضای کار، مدیریت پروژه، رودمپ و تاریخچه دور همان کاوشگر اضافه شدند. هر۹تب قبلی در «کاوش ساختار–فعالیت» در دسترس است. ۱۱ماژول علمی قبلی و ۸۱فایل داده/تنظیمات/نتیجهٔ مرجع بدون تغییر باقی ماندند. هیچ فایل نسخهٔ پایه حذف نشد. نسخهٔ بسته و راهنمای شروع به۰٫۵٫۰ به‌روز شدند.

## قابلیت واقعی افزوده‌شده

کاربر پوشهٔ دلخواه پروژه را انتخاب می‌کند؛ داده و نتیجه به درایو Cیا مسیر نصب تحمیل نمی‌شوند. پروژه، ورودی اصلی، تنظیمات، ارجاع‌ها، یادداشت، فیلترهای ذخیره‌شده و مشخصات اجرا را نگه می‌دارد. مسیر فایل‌ها نسبت به پروژه است. پروژه را می‌توان بست، دوباره باز کرد، به پوشهٔ فارسی/دارای فاصله منتقل کرد یا ZIPکامل آن را دریافت و در جای دیگر استخراج کرد.

هر فایل با نقش، نام، اندازه، SHA256 و منشأ ثبت می‌شود. فایل یکسان برای همان نقش، ورودی تازهٔ مستقل به شمار نمی‌آید. فایل مدل قابل ثبت است و به‌صورت خودکار بارگذاری یا اجرا نمی‌شود.

تحلیل فایل تازه به همان pipelineقبلی وصل است و در پروژهٔ باز اجرا می‌شود. ثبت شروع، ورودی‌ها و هش آن‌ها، تنظیمات، وضعیت واقعی و خروجی‌ها همراه اجراست. شکست اجرا به‌عنوان نتیجهٔ کامل نشان داده نمی‌شود. نتیجهٔ ناقص یا فایلی که پس از ثبت تغییر کرده، بدون هشدار به‌عنوان خروجی معتبر مصرف نمی‌شود. ذخیرهٔ JSONبا جایگزینی اتمی انجام می‌شود و نوشتن هم‌زمان در یک پروژه کنترل شده است.

رودمپ، مشخصات ثبت‌شده، قابلیت پیاده‌سازی‌شده و مراحل آینده را جدا نشان می‌دهد. گام۳ثبت پروتکل است؛ با آموزش یا اعتبارسنجی اشتباه نمی‌شود. بانک دادهٔ گسترده، اجرای مدل‌های جدید و بخش شبیه‌سازی، همچنان مرحلهٔ آینده دارند.

## پیش‌نمایش HTML

فایل TyroSAR_Workbench_Preview_FA.html مستقل و بدون وابستگی به فونت یا کتابخانهٔ بیرونی است. اجزای بصری، متن وضعیت مراحل و دادهٔ مرجع با برنامه مشترک‌اند. شش نمای اصلی و۹تب نمایشی قابل مرورند. نماهای داده، جست‌وجوی نمونه، مقایسهٔ جفت و گزارش ارزیابی، از خروجی واقعیِ ثبت‌شدهٔ مرجع ساخته شده‌اند؛ جای خالیِ قابلیت اجرا در HTMLبا نتیجهٔ ساختگی پر نشده است.

HTML، پیش‌نمایش رابط است؛ تحلیل روی ورودی تازه و دسترسی به پوشهٔ واقعی پروژه در برنامهٔ Pythonاجرا می‌شود. هیچ وب‌سایت یا سرویس عمومی منتشر نشد. این HTML محصول دوم یا یک backendعلمی جدا نیست.

فونت Noto Kufi با مجوز OFL1.1 همراه است. رابط راست‌به‌چپ و نام‌های علمی/SMILESبا جهت مناسب نمایش داده می‌شوند. در مرورگر، نمای۱۴۴۰پیکسلی و نمای باریک۳۹۰پیکسلی کنترل شدند؛ این بررسی، آزمون روی تلفن فیزیکی نیست.

## شواهد کنترل

| بررسی | نتیجهٔ واقعی |
|---|---|
| مجموعهٔ آزمون‌ها | ۱۰۷آزمون پاس شد؛ شامل۸۸آزمون قبلی و۱۹آزمون پروژه |
| قابلیت‌های قبلی | ۹تب و انتظارهای علمی قبلی حفظ شدند؛ آغاز آزمون‌های رابط فقط به مسیر جدید هدایت شد |
| ماژول‌های علمی | ۱۱فایل بدون تغییر محتوایی |
| فایل‌های داده/تنظیمات/نتیجهٔ قبلی | ۸۱فایل با هش قبلی برابر |
| بازاجرای تحلیل مرجع | هر۱۶جدول CSVبایت‌به‌بایت برابر با مرجع قبلی |
| ذخیره و بازکردن | یادداشت، ورودی و فیلتر در نشست تازه بازیابی شدند |
| انتقال پروژه | ZIPکامل در پوشهٔ فارسی و دارای فاصله باز شد و هش فایل‌ها برابر ماند |
| خرابی/تغییر فایل | تغییر ورودی، تغییر خروجی و تغییر نتیجهٔ تاریخی شناسایی شدند |
| شکست ذخیره/اجرا | فایل قبلی در خطای ذخیره باقی ماند؛ اجرای ناموفق به‌صورت ناموفق ثبت شد |
| مرورگر واقعی Linux | ساختار نمونه و آیکن‌ها بارگذاری شدند؛ پیوند سریع، پروژه را پس از جابه‌جایی حفظ کرد |
| HTMLآفلاین | شش نما و۹تب بدون خطای JavaScript؛ درخواست HTTP/HTTPSبیرونی صفر؛ سرریز افقی در عرض۳۹۰نبود |
| اجرای بومی Windows | هنوز انجام نشده است |

گزارش آزمون‌ها و کنترل‌ها در validation/stage4 است. یک هشدار تغییرAPIدر افزونهٔ محیط آزمون ثبت شد؛ هیچ آزمونی شکست نخورد. اسکرین‌شات‌های داخلی بررسی بصری، جزو دادهٔ پژوهشی یا نتیجهٔ ارزیابی کاربر نیستند و همراه خروجی انتشار داده نشده‌اند.

## پروژهٔ نمونه و حدود ادعا

پروژهٔ همراه، چهار ورودی منبع و یک بازاجرای واقعی تحلیل مرجع را دارد. مشخصات اجرای نمونه منشأ «همراه بسته» را ثبت می‌کند. کپی‌کردن این پروژه روی کامپیوتر کاربر به‌عنوان اجرای علمی تازه معرفی نمی‌شود.

این مرحله، مدل رگرسیونی جدید، امتیازدهی با مدل مقالهٔ دوم، داکینگ یا MDتازه ایجاد نکرد. مدل‌ها و نتایج قدیمی حفظ شده‌اند. بازاجرای جدول‌های قبلی، آزمون بیرونی یا اعتبارسنجی زیستی تازه نیست. مطالعهٔ کاربر مستقل و اجرای بومی Windows به مراحل بعد مربوط‌اند. بستهٔ فعلی، برنامهٔ Pythonبا راه‌انداز Windows است؛ نصب‌کنندهٔ مستقل EXEنیست.

گام بعد **۵: گسترش بانک داده، ورود CSV و بررسی کیفیت/هم‌پوشانی** روی همین برنامه است. مشخصات گام۱، ممیزی گام۲ و پروتکل گام۳ در docs/workbench حفظ شده‌اند. ادعای نوآوری و آمادگی ارسال مقاله، همچنان به ارزیابی علمی و کاربردی واقعی وابسته است.
'''
target=ROOT/'docs/Article3_Stage4_Implementation_FA_v1.md';target.write_text(report)

def included(path):
    rel=path.relative_to(ROOT)
    return not any(p in {'__pycache__','.pytest_cache','.venv','.git'} or p.endswith('.egg-info') for p in rel.parts) and path.suffix not in {'.pyc','.pyo'}

files=sorted(p for p in ROOT.rglob('*') if p.is_file() and included(p) and p.name!='release_manifest_v0_5_0.json')
manifest=dict(software_version='0.5.0',built_at_utc=datetime.now(timezone.utc).isoformat(),
 stage=4,base_software_version='0.4.0',rewrite_from_scratch=False,
 scientific_core_modules_unchanged=11,reference_table_replay_matches=16,tests_passed=107,
 Windows_native_tested=False,new_model_fit=False,new_docking_or_MD=False,
 files={str(p.relative_to(ROOT)):{'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in files})
(ROOT/'release_manifest_v0_5_0.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n')
package=OUTPUT/'Article3_Stage4_Local_Workbench_v0_5_0.zip'
with zipfile.ZipFile(package,'w',zipfile.ZIP_DEFLATED) as z:
    for p in sorted(ROOT.rglob('*')):
        if p.is_file() and included(p):z.write(p,ROOT.name+'/'+str(p.relative_to(ROOT)))
with zipfile.ZipFile(package) as z:
    assert z.testzip() is None
    assert not any('/__pycache__/' in n or '/.pytest_cache/' in n or '.egg-info/' in n for n in z.namelist())
preview=OUTPUT/'TyroSAR_Workbench_Preview_FA.html'
shutil.copyfile(ROOT/preview.name,preview)
print(json.dumps(dict(package=str(package),package_bytes=package.stat().st_size,
                     package_sha256=hashlib.sha256(package.read_bytes()).hexdigest(),
                     preview=str(preview),preview_bytes=preview.stat().st_size,
                     preview_sha256=hashlib.sha256(preview.read_bytes()).hexdigest(),
                     files=len(manifest['files'])+1),indent=2))
