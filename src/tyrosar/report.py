from __future__ import annotations

import base64
from html import escape
import json
from pathlib import Path

import pandas as pd

from .chemistry import molecule_svg


def publication_figures(output: Path, evidence: pd.DataFrame, sensitivity: pd.DataFrame, primary: str):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    figures = output / "figures"
    figures.mkdir(exist_ok=True)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "svg.fonttype": "none"})
    group = evidence[evidence.target_species.eq(primary)]
    if len(group):
        fig, ax = plt.subplots(figsize=(5.6, 5.2))
        ax.scatter(group.pIC50_a, group.pIC50_b, c=group.abs_delta_pIC50,
                   cmap="viridis", s=18, alpha=.7, edgecolors="none")
        lo = min(group.pIC50_a.min(), group.pIC50_b.min())-.2
        hi = max(group.pIC50_a.max(), group.pIC50_b.max())+.2
        ax.plot([lo,hi], [lo,hi], color="#263445", lw=1)
        for shift in [-2,2]:
            ax.plot([lo,hi], [lo+shift,hi+shift], ls="--", color="#d38a3d", lw=1)
        ax.set(xlim=(lo,hi), ylim=(lo,hi), xlabel="pIC50, compound A", ylabel="pIC50, compound B",
               title="Within-assay MMP evidence — " + primary)
        ax.set_aspect("equal")
        ax.spines[["top","right"]].set_visible(False)
        fig.tight_layout()
        for ext in ["svg","png"]:fig.savefig(figures/f"pair_potency.{ext}",dpi=220,bbox_inches="tight")
        plt.close(fig)
    sub = sensitivity[sensitivity.target_species.eq(primary)]
    fig, ax = plt.subplots(figsize=(6.2,4.2))
    for method, label, color in [("MMP","MMP", "#167d8d"), ("Morgan","Morgan, Tanimoto ≥ 0.8", "#dc873f")]:
        curve = sub[sub.method.eq(method)]
        if method == "Morgan":curve=curve[pd.to_numeric(curve.tanimoto_min,errors="coerce").eq(.8)]
        if len(curve):ax.plot(curve.delta_pic50_min,curve.cliff_observations,marker="o",label=label,color=color,lw=2)
    ax.set(xlabel="Minimum |ΔpIC50|",ylabel="Cliff pair observations", title="Sensitivity to the potency-difference threshold")
    ax.set_xticks([1,1.5,2]); ax.spines[["top","right"]].set_visible(False)
    if ax.lines:ax.legend(frameon=False)
    fig.tight_layout()
    for ext in ["svg","png"]:fig.savefig(figures/f"threshold_sensitivity.{ext}",dpi=220,bbox_inches="tight")
    plt.close(fig)


def build_report(output: Path):
    summary = json.loads((output/"summary.json").read_text())
    evidence = pd.read_csv(output/"pair_evidence.csv").fillna("")
    sensitivity = pd.read_csv(output/"sensitivity.csv").fillna("")
    compounds = pd.read_csv(output/"compounds.csv").fillna("")
    primary = summary["primary_species"]
    publication_figures(output,evidence,sensitivity,primary)
    ids = set(evidence.structure_id_a) | set(evidence.structure_id_b)
    images = {r.structure_id:molecule_svg(r.smiles_standardized,size=(340,240))
              for r in compounds[compounds.structure_id.isin(ids)].itertuples()}
    payload = {"summary":summary,"evidence":json.loads(evidence.to_json(orient="records",double_precision=15)),"images":images}
    packed = json.dumps(payload,ensure_ascii=False).replace("<","\\u003c")
    html = HTML_TEMPLATE.replace("__PAYLOAD__",packed)
    (output/"pilot_report_fa.html").write_text(html,encoding="utf-8")
    primary_summary = next((s for s in summary["species"] if s["species"]==primary),{})
    parts = ["# گزارش امکان‌سنجی و اجرای پایلوت مقالهٔ سوم", "", "وضعیت: تحلیل ماشینی و نرم‌افزار اولیه؛ بازبینی جدول‌های مقالات اصلی هنوز تکمیل نشده است.", "",
             "## پوشش واقعی", "", f"ورودی: {summary['input_rows']} ردیف، {summary['distinct_input_smiles']} SMILES خام متمایز.",
             f"ساختارهای استاندارد در دامنه: {summary['standardized_structures_in_scope']}؛ ساختارهای دارای فعالیت واجد شرایط: {summary['eligible_structures']}.", "",
             "| گونه | ردیف ورودی | مشاهدهٔ واجد شرایط | شاهد جفت در آزمون | جفت یکتا | شاهد پرتگاه ۱۰۰برابری | مقالات دارای جفت |", "|---|---:|---:|---:|---:|---:|---:|"]
    for s in summary["species"]:
        parts.append(f"| {s['species']} | {s['input_rows']} | {s['eligible_observations']} | {s['pair_observations']} | {s['unique_pairs']} | {s['cliff_observations']} | {s['publications_with_pairs']} |")
    parts += ["", "## تصمیم روش‌شناختی", "", "تحلیل اصلی درون بافت آزمونِ دارای شناسه و قالب تک‌پروتئینی انجام شده است. این وضعیت بر متادیتای منبع متکی است و به معنی تأیید کامل روش آزمایش در متن مقاله نیست.",
              "اندازهٔ تغییر: برش تک‌پیوندی، حداکثر ۸ اتم سنگین در جزء متغیر و حداکثر نسبت یک‌سوم. انتخاب نمایش جفت مستقل از فعالیت است.",
              "بار، استریوشیمی و تاتومرها به‌طور خودکار با هم ادغام نشده‌اند. فقط یون‌های همراه مشخص جدا شده‌اند.",
              "تعریف اصلی پرتگاه: |ΔpIC50| ≥ ۲؛ آستانه‌های ۱ و ۱٫۵ نیز گزارش شده‌اند.", "",
              "## وضعیت شواهد", "", f"{summary['species_description_conflict_rows']} ردیف دارای تعارض احتمالی گونه با شرح آزمون علامت‌گذاری و از تحلیل اصلی حذف شدند.",
              "رکوردهای منتسب به مرورها، بافت حل‌نشده و قالب‌های غیرمستقیم برای بازبینی جدا شده‌اند. دادهٔ خام تغییر نکرده است.",
              "اختلاف تعداد جفت‌ها در تحلیل ادغام‌شده و درون‌آزمون، اثبات وجود پرتگاه کاذب نیست.", "",
              "## ارزیابی بازاستفادهٔ قواعد", "", f"شواهد قابل آزمون با حذف کامل مقاله و مولکول‌های مقالهٔ آزمون، و حداقل دو مقالهٔ آموزش: {summary['external_rule_test_observations']}."]
    if summary["external_rule_test_observations"]:
        parts += [f"MAE اختلاف pIC50 برای قواعد: {summary['external_rule_mae']:.4f}؛ خط مبنای تغییر صفر: {summary['external_zero_change_mae']:.4f}.",
                  "این نتایج اکتشافی‌اند؛ کوچک‌بودن نمونه و وابستگی درون مقاله باید در تفسیر لحاظ شود."]
        parts += ["قواعد ساده در این اجرا از خط مبنای تغییر صفر بهتر نبودند؛ این نتیجه پشتوانهٔ ادعای پیش‌بینی فعالیت برای مولکول تازه نیست."
                  if summary["external_rule_mae"] >= summary["external_zero_change_mae"] else
                  "خطای قواعد در این اجرای اکتشافی کمتر از خط مبنا بود؛ ارزیابی عدم‌قطعیت و آزمون مستقل بیشتری برای ادعای تعمیم لازم است."]
    else:
        parts += ["با قیود فعلی، پوشش برای این آزمون کافی نیست؛ ادعای پیش‌بینی معتبر برای مولکول تازه مطرح نمی‌شود."]
    parts += ["", "## ارزیابی اولیهٔ ادامهٔ پروژه", "",
              ("داده برای ساخت کاوشگر شواهد و ادامهٔ تحلیل توصیفی SAR پوشش دارد. سهم مستقل مقاله باید با مرور نمونه‌های شیمیایی و مقایسهٔ دقیق با پیشینه نهایی شود."
               if primary_summary.get("pair_observations",0) else "با تنظیمات فعلی، شاهد جفتِ کافی استخراج نشد؛ تکمیل داده و بازنگری دامنه لازم است."),
              "این گزارش تأیید تازگی جهانی یا تضمین پذیرش مقاله نیست.", "", "## کارهای باز", "",
              "- تطبیق چند نمونهٔ اصلی با جدول مقاله و ثبت صفحه/شمارهٔ ترکیب.",
              "- بازبینی شیمیایی نمونه‌های manual_review.csv و نشانه‌های تداخل در سنجش.",
              "- تأیید دستی سوبسترا و شرایط سری‌های منتخب.",
              "- تثبیت صورت سؤال مستقل نسبت به SPARFlow، Matcher و مطالعهٔ قبلی تیروزیناز.",
              "- نگارش یافته‌های شیمیایی پس از تکمیل بازبینی منابع.", "",
              "## منابع روش", "", "- https://github.com/rdkit/mmpdb", "- https://swissbioisostere.ch/FAQ.html",
              "- https://doi.org/10.1186/s13321-026-01156-y", "- https://doi.org/10.1021/acs.jcim.4c00049", "",
              "## فایل‌های کلیدی", "", "pair_evidence.csv، transformation_summary.csv، sensitivity.csv، manual_review.csv، excluded_records.csv، manifest.json، validation.json"]
    (output/"01_feasibility_audit.md").write_text("\n".join(parts),encoding="utf-8")


HTML_TEMPLATE = r'''<!doctype html>
<html lang="fa" dir="rtl"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>کاوشگر شواهد ساختار–فعالیت</title>
<style>
:root{--ink:#163044;--muted:#5c7281;--teal:#137a82;--line:#dce7eb;--paper:#f3f7f9;--amber:#a45c15}
*{box-sizing:border-box}body{margin:0;background:var(--paper);font-family:Tahoma,Arial,sans-serif;color:var(--ink);line-height:1.9}main{max-width:1220px;margin:auto;padding:32px 24px 70px}.eyebrow{color:#a8e1df;font-size:13px}header{background:#143347;color:white;border-radius:22px;padding:34px;margin-bottom:24px}h1{font-size:28px;margin:8px 0 14px;font-weight:600}header p{color:#d1e0e7;margin:0;max-width:850px}.badge{display:inline-block;border:1px solid #527183;border-radius:20px;padding:2px 12px;font-size:12px;margin-top:18px}.panel{background:white;border:1px solid var(--line);border-radius:18px;padding:22px;margin-top:20px}.note{background:#fff5e9;color:#83501f;border:1px solid #efdcc2;border-radius:12px;padding:12px 16px;font-size:13px}.filters{display:grid;grid-template-columns:1fr 2fr 1fr;gap:16px}label{font-size:13px;color:var(--muted);display:block}select,input{font:inherit;border:1px solid #c9d9df;border-radius:9px;padding:8px;background:white;width:100%;color:var(--ink)}.inline{display:flex;gap:10px;align-items:center;margin-top:16px}.inline input{width:auto}.stats{display:grid;grid-template-columns:repeat(4,1fr);gap:14px;margin:20px 0}.stat{background:white;border:1px solid var(--line);border-radius:15px;padding:18px}.stat b{display:block;font-size:28px;color:var(--teal);font-weight:500}.stat span{font-size:12px;color:var(--muted)}table{border-collapse:collapse;width:100%;font-size:12px;text-align:right}th{background:#edf5f6;font-weight:500}td,th{padding:11px;border-bottom:1px solid var(--line)}tbody tr{cursor:pointer}tbody tr:hover,tbody tr.active{background:#e7f5f3}.scroll{overflow:auto;max-height:450px}.pair{display:grid;grid-template-columns:1fr 1fr;gap:18px}.mol{border:1px solid var(--line);border-radius:14px;padding:15px;text-align:center;min-width:0}.mol svg{width:100%;height:240px}.latin{direction:ltr;unicode-bidi:embed;font-family:Arial,sans-serif}.rule{direction:ltr;overflow-wrap:anywhere;background:#eef5f6;border-radius:8px;padding:12px;text-align:center;font-family:monospace}.meta{font-size:13px;color:var(--muted)}a{color:#117c8a}button{font:inherit;background:var(--teal);color:white;border:0;border-radius:9px;padding:8px 18px;cursor:pointer}h2{font-size:19px;font-weight:500;margin:0 0 16px}details{margin-top:15px}summary{cursor:pointer}.foot{margin-top:28px;color:var(--muted);font-size:12px}#empty{padding:25px;color:var(--muted);display:none}@media(max-width:720px){main{padding:16px}header{padding:24px}h1{font-size:23px}.filters,.pair{grid-template-columns:1fr}.stats{grid-template-columns:repeat(2,1fr)}}
</style></head><body><main>
<header><div class="eyebrow">مقالهٔ سوم · پایلوت پژوهشی ۰.۱</div><h1>کاوشگر شواهد ساختار–فعالیت</h1><p>دو مولکول، یک تغییر ساختاری و فعالیت‌هایی که در یک بافت آزمون ثبت شده‌اند. گونه و آزمون را انتخاب کنید و هر شاهد را تا منبع آن دنبال کنید.</p><span class="badge">گزارش تعاملی نتایج محاسبه‌شده · قابل استفاده بدون اینترنت</span></header>
<div class="note">این نسخه بر داده و شرح آزمون پایگاه‌های منبع تکیه دارد. بازبینی جدول‌های مقاله‌های اصلی هنوز کامل نشده است؛ نتایج، شواهد اولیه برای تحلیل پژوهشی‌اند.</div>
<section class="panel"><div class="filters"><div><label for="species">گونهٔ آنزیم</label><select id="species"></select></div><div><label for="assay">بافت آزمون</label><select id="assay"></select></div><div><label for="threshold">حداقل اختلاف فعالیت برای پرتگاه</label><select id="threshold"><option value="2">۱۰۰ برابر — ΔpIC₅₀ ≥ ۲</option><option value="1.5">حدود ۳۲ برابر — ΔpIC₅₀ ≥ ۱٫۵</option><option value="1">۱۰ برابر — ΔpIC₅₀ ≥ ۱</option></select></div></div><label class="inline"><input id="onlycliffs" type="checkbox" checked>فقط شواهد دارای اختلاف بالا در جدول نمایش داده شوند</label></section>
<div class="stats"><div class="stat"><b id="nobs">—</b><span>شاهد جفت در آزمون‌های انتخابی</span></div><div class="stat"><b id="npairs">—</b><span>جفت ساختاری یکتا</span></div><div class="stat"><b id="ncliffs">—</b><span>شاهد دارای اختلاف بالای انتخابی</span></div><div class="stat"><b id="npubs">—</b><span>مقالهٔ منبع دارای شاهد جفت</span></div></div>
<section class="panel"><h2>شواهد جفت‌های مولکولی</h2><div class="meta">برای دیدن ساختار، فعالیت و مرجع روی یک ردیف بزنید. جهت A→B بر اساس نمایش ساختاری ثابت شده است و از قدرت مهار انتخاب نشده است.</div><div class="scroll"><table><thead><tr><th>ردیف</th><th>شناسهٔ A</th><th>شناسهٔ B</th><th>اختلاف pIC₅₀</th><th>نسبت اختلاف</th><th>شباهت</th><th>سال</th></tr></thead><tbody id="rows"></tbody></table><div id="empty">با این انتخاب، شاهدی پیدا نشد. می‌توانید همهٔ جفت‌ها را نمایش بدهید یا آزمون دیگری انتخاب کنید.</div></div><div class="inline"><button id="download">دریافت CSV همین انتخاب</button><span id="rowcount" class="meta"></span></div></section>
<section id="detail" class="panel" hidden><h2>مقایسهٔ دو مولکول</h2><div class="pair"><div class="mol"><b>مولکول A</b><div id="mola"></div><div id="ida" class="latin"></div><div id="acta"></div></div><div class="mol"><b>مولکول B</b><div id="molb"></div><div id="idb" class="latin"></div><div id="actb"></div></div></div><p id="effect"></p><div id="rule" class="rule"></div><p id="context" class="meta"></p><p id="source"></p><details><summary>شرح آزمون در منبع</summary><p id="description" class="latin"></p></details><details><summary>ساختارها به فرمت SMILES</summary><p id="smilesa" class="latin"></p><p id="smilesb" class="latin"></p></details></section>
<section class="panel"><h2>روش و حدود تفسیر</h2><p class="meta">جفت‌ها با mmpdb و برش تک‌پیوندی استخراج شده‌اند. جزء متغیر حداکثر ۸ اتم سنگین و حداکثر یک‌سوم ساختار هر عضو است. فعالیت‌ها درون گونه، تارگت و بافت آزمون متصل شده‌اند. نمک‌های مشخص جدا شده‌اند و بار، استریوشیمی و تاتومرها به‌طور خودکار با هم ادغام نشده‌اند.</p><p class="meta">نمایش یک تغییر با فعالیت بهتر، تضمین اثر آن تغییر روی مولکول تازه نیست. جفت‌های یک سری یا مقاله نیز مستقل از هم محسوب نمی‌شوند. برای ورود SMILES تازه، استخراج جفت از CSV جدید و نقشهٔ شبکه، برنامهٔ Python همراه بسته را اجرا کنید.</p><details><summary>آمار کل ورودی و موارد کنارگذاشته‌شده</summary><pre id="audit" style="white-space:pre-wrap;direction:ltr;font-size:12px"></pre></details></section>
<div class="foot">منبع ورودی و شناسهٔ تارگت‌ها در بخش آمار و مشخصات اجرای همراه ثبت شده‌اند. کد و تنظیمات بازاجرا در بستهٔ همراه است. منابع روش: <a href="https://github.com/rdkit/mmpdb" target="_blank" rel="noopener">mmpdb</a> و <a href="https://doi.org/10.1186/s13321-026-01156-y" target="_blank" rel="noopener">SPARFlow، برای مقایسه با پیشینه</a></div>
</main><script id="payload" type="application/json">__PAYLOAD__</script><script>
const DATA=JSON.parse(document.getElementById('payload').textContent),$=id=>document.getElementById(id),fmt=new Intl.NumberFormat('fa-IR',{maximumFractionDigits:2});let filtered=[];
const species=[...new Set(DATA.evidence.map(e=>e.target_species))].sort();species.forEach(s=>{const o=new Option(s,s);$('species').add(o)});$('species').value=DATA.summary.primary_species;
function setupAssays(){const s=$('species').value;$('assay').replaceChildren(new Option('همهٔ آزمون‌ها','*'));[...new Set(DATA.evidence.filter(e=>e.target_species===s).map(e=>JSON.stringify([e.target_id,e.assay_context_id])))].sort().forEach(a=>{const [target,context]=JSON.parse(a);const ex=DATA.evidence.find(e=>e.target_species===s&&e.target_id===target&&e.assay_context_id===context);$('assay').add(new Option(target+' · '+context.split(':').slice(0,2).join(':')+' · '+ex.substrate,a))});render()}
function cell(tr,text){const td=document.createElement('td');td.textContent=text;tr.appendChild(td)}
function render(){const s=$('species').value,a=$('assay').value,t=Number($('threshold').value);let all=DATA.evidence.filter(e=>e.target_species===s&&(a==='*'||(e.target_id===JSON.parse(a)[0]&&e.assay_context_id===JSON.parse(a)[1])));let cliffs=all.filter(e=>e.abs_delta_pIC50>=t-1e-12);$('nobs').textContent=fmt.format(all.length);$('npairs').textContent=fmt.format(new Set(all.map(e=>e.pair_id)).size);$('ncliffs').textContent=fmt.format(cliffs.length);$('npubs').textContent=fmt.format(new Set(all.map(e=>e.publication_id).filter(Boolean)).size);filtered=($('onlycliffs').checked?cliffs:all).sort((a,b)=>b.abs_delta_pIC50-a.abs_delta_pIC50||a.evidence_id.localeCompare(b.evidence_id));$('rows').replaceChildren();filtered.slice(0,300).forEach((e,i)=>{const tr=document.createElement('tr');cell(tr,fmt.format(i+1));cell(tr,e.source_compounds_a||e.structure_id_a.slice(-8));cell(tr,e.source_compounds_b||e.structure_id_b.slice(-8));cell(tr,fmt.format(e.delta_pIC50));cell(tr,fmt.format(e.fold_difference)+' برابر');cell(tr,fmt.format(e.tanimoto));cell(tr,e.publication_year||'—');tr.onclick=()=>{document.querySelectorAll('tbody tr').forEach(x=>x.classList.remove('active'));tr.classList.add('active');detail(e)};$('rows').appendChild(tr)});$('rowcount').textContent='نمایش '+fmt.format(Math.min(300,filtered.length))+' از '+fmt.format(filtered.length)+' شاهد؛ فایل CSV همهٔ انتخاب را دارد.';$('empty').style.display=filtered.length?'none':'block';$('detail').hidden=!filtered.length;if(filtered.length){detail(filtered[0]);$('rows').firstChild.classList.add('active')}}
function detail(e){$('detail').hidden=false;$('mola').innerHTML=DATA.images[e.structure_id_a]||'';$('molb').innerHTML=DATA.images[e.structure_id_b]||'';$('ida').textContent=e.source_compounds_a||e.structure_id_a;$('idb').textContent=e.source_compounds_b||e.structure_id_b;$('acta').textContent='IC₅₀: '+fmt.format(e.IC50_nM_a)+' نانومولار';$('actb').textContent='IC₅₀: '+fmt.format(e.IC50_nM_b)+' نانومولار';$('effect').textContent=e.fold_b_over_a>=1?'مولکول B در این آزمون '+fmt.format(e.fold_b_over_a)+' برابر قوی‌تر از A ثبت شده است.':'مولکول B در این آزمون '+fmt.format(1/e.fold_b_over_a)+' برابر ضعیف‌تر از A ثبت شده است.';$('rule').textContent=e.transformation;$('context').textContent='تارگت: '+e.target_id+' · بافت آزمون: '+e.assay_context_id+' · سوبسترای استخراج‌شده از شرح: '+e.substrate;$('description').textContent=e.assay_description;$('smilesa').textContent='A: '+e.smiles_a;$('smilesb').textContent='B: '+e.smiles_b;$('source').replaceChildren();if(e.reference_url){const a=document.createElement('a');a.href=e.reference_url;a.target='_blank';a.rel='noopener';a.textContent=e.publication_title||e.publication_doi||e.publication_id;$('source').appendChild(a)}else $('source').textContent='منبع: '+(e.publication_id||'نامشخص')}
$('species').onchange=setupAssays;['assay','threshold','onlycliffs'].forEach(id=>$(id).onchange=render);$('audit').textContent=JSON.stringify({input_filename:DATA.summary.input_filename,target_ids:DATA.summary.target_ids,input_rows:DATA.summary.input_rows,species:DATA.summary.species,exclusions:DATA.summary.exclusion_counts},null,2);$('download').onclick=()=>{if(!filtered.length)return;const keys=Object.keys(filtered[0]),q=x=>'"'+String(x??'').replaceAll('"','""')+'"';const csv='\ufeff'+[keys.map(q).join(','),...filtered.map(r=>keys.map(k=>q(r[k])).join(','))].join('\r\n');const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([csv],{type:'text/csv;charset=utf-8'}));a.download='tyrosar_selected_evidence.csv';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1000)};setupAssays();
</script></body></html>'''
