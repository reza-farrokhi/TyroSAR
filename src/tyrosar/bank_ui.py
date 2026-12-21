"""Dataset selection, mapping, inspection and comparison in the existing project."""
import hashlib
import json
import streamlit as st
import pandas as pd

from .data_bank import FIELDS, REQUIRED, DOMAIN, assess, assess_reference, compare, parse_csv, suggest, verified
from .records import read_csv
from .decisions import safe_csv
from .workbench_parts import fa

LABEL = dict(SMILES="ساختار SMILES", value="مقدار IC50", unit="واحد", target_id="شناسهٔ هدف",
             target_species="گونه", assay_context_id="شناسهٔ شرایط آزمون", assay_format="قالب آزمون",
             raw_relation="رابطهٔ اندازه‌گیری", raw_measurement_type="نوع خروجی", substrate="سوبسترا",
             Source="پایگاه منبع", source_article_doi="شناسهٔ DOI", source_article_pmid="شناسهٔ PMID",
             assay_description="شرح آزمون", assay_row_id="شناسهٔ رکورد")
KEYS = dict(structure_id="ساختار استاندارد", paper_keys="شناسه‌های منبع", connectivity="اتصال اتم‌های سنگین",
            morgan2048_sha256="اثر انگشت یکسان", scaffold_group="گروه اسکفولد", target_species="گونه",
            target_id="هدف", assay_format="قالب آزمون", substrate="سوبسترا", endpoint="نوع خروجی",
            original_unit="واحد ورودی", Source="پایگاه منبع")


def download(path, label):
    # Preserve the exact analysis CSV on disk. Escape spreadsheet formulas only in display exports.
    payload = safe_csv(read_csv(path)) if path.suffix==".csv" else path.read_bytes()
    st.download_button(label, payload, file_name=path.name,
                       mime="application/json" if path.suffix == ".json" else "text/csv", key=str(path))


def _intake(project, root):
    st.download_button("دریافت الگوی CSV", (root/"data/examples/bank_template.csv").read_bytes(),
                       file_name="bank_template.csv", mime="text/csv")
    reference = root/"data/raw/tyrosinase_assay_records.csv"
    if reference.is_file():
        st.caption("دادهٔ مرجع شامل ۱٬۶۳۵ ردیف از نسخهٔ بازبینی‌شدهٔ دیتاست تیروزیناز است. برای استفاده از آن، اطلاعات منبع هم خوانده می‌شود.")
        sources = {"all": "کل دادهٔ همراه · ۱٬۶۳۵ ردیف", "ChEMBL": "ChEMBL · ۱٬۲۵۲ ردیف", "BindingDB": "BindingDB · ۳۸۳ ردیف"}
        selection = st.selectbox("دادهٔ همراه بر اساس مسیر دریافت", list(sources), format_func=sources.get, key="qc_selection")
        st.caption("این دو زیرمجموعه ممکن است از یک مقاله یا ساختار مشترک آمده باشند. برای مقایسه، هر کدام را جدا بررسی کنید.")
        if st.button("بررسی دادهٔ مرجع همراه", key="qc_reference", type="primary"):
            with st.spinner("بررسی ساختارها و اتصال رکوردها به منابع…"):
                assess_reference(project, root, selection)
            st.success("گزارش مرجع ذخیره شد. آن را در «گزارش کیفیت» ببینید.")
    else:
        st.info("دادهٔ مرجع در این نصب موجود نیست. فایل خودتان یا نمونهٔ ساختگی را بررسی کنید.")
    if st.button("آزمودن با سه ردیف ساختگی", key="qc_demo"):
        demo = root/"data/examples/assay_input_template.csv"
        asset = project.add_asset(demo.name, demo.read_bytes(), "dataset", source_label="synthetic_demo")
        assess(project, asset["asset_id"], source="نمونهٔ ساختگی", version="demo")
        st.success("گزارش نمونهٔ ساختگی آماده شد. این داده برای آزمون رابط است.")
    st.divider()
    datasets = {a["asset_id"]: a for a in project.read()["assets"] if a["kind"] == "dataset"}
    choice = st.selectbox("دادهٔ ورودی", [""] + list(datasets),
                          format_func=lambda k: datasets[k]["name"]+" · "+datasets[k]["sha256"][:8] if k else "بارگذاری CSV تازه")
    if choice:
        content = project.asset_path(choice).read_bytes()
        name = datasets[choice]["name"]
    else:
        upload = st.file_uploader("انتخاب فایل UTF-8", type=["csv", "tsv"], key="bank_upload_"+project.root.name)
        if not upload:
            return
        name, content = upload.name, upload.getvalue()
    if (choice and datasets[choice]["source_label"].startswith("revised_v3_source_")) or (reference.is_file() and hashlib.sha256(content).digest() == hashlib.sha256(reference.read_bytes()).digest()):
        st.info("این فایل همان دادهٔ همراه است. دکمهٔ «بررسی دادهٔ مرجع همراه» را بزنید تا پیوندهای منبع حفظ شوند.")
        return
    sep = st.selectbox("جداکننده", [",", ";", "\t"], format_func=lambda s: {",":"ویرگول", ";":"نقطه‌ویرگول", "\t":"Tab"}[s])
    frame = parse_csv(content, sep)
    st.dataframe(frame.head(5), hide_index=True)
    st.caption(f"{fa(len(frame))} ردیف داده  ·  نام ستون‌ها را با محتوای فایل تطبیق دهید.")
    digest = hashlib.sha256(content).hexdigest()[:12]
    defaults = suggest(frame.columns)
    opts = [""] + list(frame.columns)
    mapping = {}
    def choose(key):
        mapping[key] = st.selectbox(LABEL.get(key, key), opts, index=opts.index(defaults[key]),
                                    format_func=lambda x:x or "انتخاب نشده", key=f"bank_{digest}_{sep}_{key}")
    columns = st.columns(3)
    for i, key in enumerate(REQUIRED + ("unit", "raw_relation", "raw_measurement_type")):
        with columns[i % 3]:
            choose(key)
    fixed = ""
    if not mapping["unit"]:
        fixed = st.selectbox("واحد ثابت برای همهٔ ردیف‌ها", ["", "nM", "µM", "M"],
                             index=int(mapping["value"].casefold() == "ic50_nm"), key="bank_unit_"+digest)
    with st.expander("سوبسترا، مقاله و سایر ستون‌ها", expanded=True):
        columns = st.columns(3)
        for i, key in enumerate([k for k in FIELDS if k not in mapping]):
            with columns[i % 3]:
                choose(key)
    left, right = st.columns(2)
    source = left.text_input("نام منبع", value=name, key="src_"+digest)
    version = right.text_input("نسخهٔ داده", value=digest, key="ver_"+digest)
    confirmed = True
    if not (mapping["raw_measurement_type"] and mapping["raw_relation"]):
        confirmed = st.checkbox("در ستون‌های تعیین‌نشده، نوع سنجش IC50 و رابطهٔ آن مساوی است.", key="exact_"+digest)
    st.caption("قالب مورد پذیرش برای تحلیل single protein format است. واحدهای قابل تبدیل nM، µM، μM، uM و M هستند.")
    if st.button("ثبت و بررسی فایل", type="primary", disabled=not confirmed or not source.strip() or not version.strip()):
        with st.spinner("استانداردسازی و کنترل داده…"):
            asset = project.add_asset(name, content, "dataset", source_label=source)
            assess(project, asset["asset_id"], mapping=mapping, fixed_unit=fixed, delimiter=sep,
                   source=source.strip(), version=version.strip())
        st.success("فایل و گزارش در پروژه ثبت شدند.")


def _report(project, rid, root):
    out = verified(project, rid)
    info = json.loads((out/"quality.json").read_text(encoding="utf-8"))
    st.caption(f"کنترل خودکار  ·  {info['source']}  ·  {info['version']}  ·  {rid}")
    metrics = [("ردیف ورودی","input_rows"),("مشاهدهٔ یکتا","observations"),
               ("ردیف تکراری","duplicates"),("کنارگذاشته‌شده","excluded")]
    for col, (title, key) in zip(st.columns(4), metrics):
        col.metric(title, fa(f"{info[key]:,}"))
    st.caption(f"از {fa(info['structures'])} ساختار معتبر، {fa(info['eligible_structures'])} ساختار در مشاهدات پذیرفته‌شده حضور دارند. {fa(info['unknown_source'])} ردیف شناسهٔ مقاله ندارند.")
    domains = read_csv(out/"domains.csv")
    st.dataframe(domains.drop(columns="domain_id"), hide_index=True)
    st.caption("گروه‌ها بر اساس هدف، گونه، قالب آزمون، سوبسترا و نوع خروجی جدا شده‌اند. سوبسترای نامشخص باید جداگانه بررسی شود.")
    rows = read_csv(out/"row_audit.csv")
    reason = st.selectbox("بررسی ردیف‌ها بر اساس علت", [""] + sorted(set(rows.reason)-{""}),
                          format_func=lambda v:v or "همهٔ ردیف‌ها", key="reason_"+rid)
    if reason:
        rows = rows[rows.reason == reason]
    st.dataframe(rows[["input_record","original_record_id","status","reason","original_value","original_unit",
                       "IC50_nM","pIC50_calculated","target_species","substrate","paper_keys","smiles_standardized"]],
                 hide_index=True, height=265)
    st.caption("خروجی‌های دانلودی برای نمایش در صفحه‌گسترده تهیه شده‌اند. برای تحلیل دوباره، از فایل اصلی در پوشهٔ اجرای پروژه استفاده کنید.")
    cols = st.columns(3)
    for i,(name,label) in enumerate([("row_audit.csv","همهٔ ردیف‌ها"), ("issues.csv","موارد نیازمند بررسی"),
                                    ("domains.csv","گروه‌ها"), ("observations.csv","مشاهدات استاندارد"),
                                    ("quality.json","تنظیمات و منشأ")]):
        with cols[i%3]:
            download(out/name,label)
    valid = domains[domains.observations.ne("0")]
    if not valid.empty:
        with st.expander("انتقال یک گروه به کاوشگر"):
            groups = {r["domain_id"]: " · ".join(r[k] for k in DOMAIN) for r in valid.to_dict("records")}
            group = st.selectbox("یک گروه برای تحلیل", list(groups), format_func=groups.get, key="export_"+rid)
            if st.button("ثبت گروه به‌عنوان دیتاست پروژه", key="use_"+rid):
                obs = read_csv(out/"observations.csv")
                data = obs[obs.domain_id.eq(group)].copy()
                data["bank_run_id"] = rid
                asset = project.add_asset(f"QC_{rid[-6:]}_{group[-6:]}.csv", data.to_csv(index=False).encode("utf-8-sig"),
                                          "dataset", source_label=f"{rid}/{group}")
                project.add_asset("pilot_v1.yaml", (root/"configs/pilot_v1.yaml").read_bytes(),
                                  "configuration", source_label="bundled_scientific_policy")
                st.success(f"از بخش پروژه‌ها، فایل {asset['name']} را با تنظیمات pilot_v1.yaml و بدون فایل اختیاری تحلیل کنید.")


def _comparison(project, labels, history):
    if len(labels) < 2:
        st.info("ابتدا دو فایل متفاوت را در بخش ورود داده بررسی کنید.")
        return
    a, b = st.columns(2)
    left = a.selectbox("دادهٔ اول", list(labels), format_func=labels.get)
    right = b.selectbox("دادهٔ دوم", [k for k in labels if k != left], format_func=labels.get)
    if st.button("محاسبهٔ هم‌پوشانی", type="primary"):
        rid = compare(project, left, right)
        history = project.read()["runs"]
        st.success("مقایسه ثبت شد.")
    matches = [r for r in reversed(history) if r["kind"] == "dataset_overlap" and r["status"] == "completed"
               and r["parameters"]["left"] == left and r["parameters"]["right"] == right]
    if not matches:
        return
    verified(project, left)
    verified(project, right)
    out = verified(project, matches[0]["run_id"], "dataset_overlap")
    result = json.loads((out/"overlap.json").read_text(encoding="utf-8"))
    st.dataframe(pd.DataFrame.from_dict(result["counts"], orient="index").rename(index=KEYS,
                 columns={"left":"اول", "right":"دوم", "shared":"مشترک", "left_only":"فقط اول", "right_only":"فقط دوم"}))
    st.caption("همهٔ ردیف‌ها بررسی می‌شوند، از جمله موارد کنارگذاشته‌شده. هر شناسهٔ DOI، PMID و ChEMBL جدا شمرده می‌شود. تعداد شناسه‌ها معادل تعداد مقاله‌ها نیست.")
    missing = result["unknown_source_rows"]
    st.caption(f"ردیف بدون شناسهٔ مقاله در فایل اول و دوم به‌ترتیب {fa(missing[0])} و {fa(missing[1])} است.")
    if not result["shared_domains"]:
        st.warning("گروه پذیرفته‌شدهٔ مشترکی وجود ندارد. داده‌ها جدا نگه داشته شدند.")
    else:
        st.info(f"{fa(len(result['shared_domains']))} گروه با مشخصات یکسان پیدا شد. پیش از هر ادغام، شرایط آزمون و ردیف‌های مشترک را بازبینی کنید.")
    st.caption("تطابق ساختار، مقاله یا اثر انگشت می‌تواند نشانهٔ نشت داده باشد. فایل‌ها خودکار ادغام نمی‌شوند و استقلال آزمون تأیید نشده است.")
    cols = st.columns(3)
    for col, name, label in zip(cols, ["matches.csv", "domains.csv", "overlap.json"],
                               ["تطابق‌ها و شمارهٔ ردیف‌ها", "گروه‌های دو فایل", "گزارش مقایسه"]):
        with col:
            download(out/name, label)


def show_bank(project, root):
    st.title("بانک داده")
    if not project:
        st.info("از «پروژه‌ها» یک پروژه بسازید یا باز کنید تا فایل اصلی و گزارش‌ها کنار هم ذخیره شوند.")
        return
    st.caption("فایل اصلی، تبدیل واحدها و دلیل پذیرش یا حذف هر ردیف در همین پروژه می‌ماند.")
    intake, report, comparison = st.tabs(["ورود داده", "گزارش کیفیت", "مقایسهٔ دو دیتاست"])
    with intake:
        try:
            _intake(project, root)
        except (ValueError, OSError, RuntimeError) as exc:
            st.error(str(exc))
    history = project.read()["runs"]
    labels = {r["run_id"]: f"{r['parameters']['source']} · {r['parameters']['version']} · {r['run_id'][-6:]}"
              for r in reversed(history) if r["kind"] == "dataset_qc" and r["status"] == "completed"}
    with report:
        if labels:
            rid = st.selectbox("گزارش ذخیره‌شده", list(labels), format_func=labels.get)
            _report(project, rid, root)
        else:
            st.info("برای ایجاد گزارش، از «ورود داده» شروع کنید.")
    with comparison:
        _comparison(project, labels, history)

