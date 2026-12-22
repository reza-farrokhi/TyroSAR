"""Local model cards and project-based training."""
import json
import pandas as pd
import streamlit as st
from .qsar import score, classifier, train_project, training_data
from .data_bank import verified
from .records import read_csv


def coverage_note(result):
    """Describe structural support separately from training identity and error."""
    sim = float(result["max_tanimoto"])
    limit = float(result["threshold"])
    if not (0 <= sim <= 1 and 0 <= limit <= 1) or (sim >= limit) != bool(result["supported"]):
        raise ValueError("اطلاعات پوشش ساختاری ناسازگار است.")
    inside = sim >= limit
    status = "در دامنهٔ ساختاری" if inside else "خارج از دامنهٔ ساختاری"
    if result.get("seen"):
        identity = "این ساختار استاندارد در آموزش مدل بوده است. این پیش‌بینی آزمون مستقل نیست."
    elif sim == 1:
        identity = "اثر انگشت یکسان در مرجع آموزشی وجود دارد. یکسان بودن ساختار را جداگانه بررسی کنید."
    else:
        identity = ""
    if inside:
        detail = "مدل نمونه‌ای با شباهت کافی در آموزش دارد. خطای پیش‌بینی این مولکول همچنان نامعلوم است."
    else:
        detail = "شباهت به داده‌های آموزش کمتر از آستانه است. این امتیاز را فقط برای بررسی اولیه به کار ببرید."
    return dict(structural_domain="inside" if inside else "outside",
                similarity_margin=sim-limit, status_fa=status, guidance_fa=detail,
                overlap_fa=identity, confidence_estimated=False,
                limitation_fa="شباهت تانیموتو درصد اطمینان نیست. گونه، سوبسترا و شرایط آزمون را با مرجع مدل مقایسه کنید.")


def show_coverage(result):
    note = coverage_note(result)
    if note["overlap_fa"]:
        st.warning(note["overlap_fa"])
    inside = note["structural_domain"] == "inside"
    with st.container(border=True):
        st.markdown("**" + note["status_fa"] + "**")
        st.progress(float(result["max_tanimoto"]))
        delta = note["similarity_margin"]
        distance = "برابر با آستانه" if delta == 0 else (
            f"{abs(delta):.4g} " + ("بالاتر از آستانه" if inside else "پایین‌تر از آستانه"))
        st.caption(f"مقیاس شباهت از صفر تا یک  ·  آستانه {result['threshold']:.4f}  ·  {distance}")
        (st.info if inside else st.warning)(note["guidance_fa"])
        st.caption(note["limitation_fa"])
    return note


def show_models(project,root):
    st.title("بانک مدل و امتیازدهی")
    st.caption("رگرسیون برای تیروزیناز قارچی با L-DOPA و طبقه‌بندی مقالهٔ دوم دو خروجی جدا دارند.")
    tab, build, results, library=st.tabs(["امتیازدهی", "آموزش مدل", "ارزیابی", "فهرست مدل‌ها"])
    runs=project.read()["runs"] if project else []
    sources={r["run_id"]:"مدل پروژه · "+r["run_id"][-8:] for r in reversed(runs)
             if r["kind"]=="qsar_train" and r["status"]=="completed"}
    ref=root/"results/qsar_v1"
    if (ref/"models.json").is_file():
        sources["C1"]="مدل‌های مرجع C1"
    binary=root/"results/article2_models"
    catalog=json.loads((binary/"catalog.json").read_text()) if (binary/"catalog.json").is_file() else {}
    with build:
        st.subheader("آموزش از گزارش کیفیت")
        st.write("فقط مشاهدات دقیق IC50 برای Agaricus bisporus با هدف ChEMBL:CHEMBL3318، سوبسترای L-DOPA، آزمون مستقیم تک‌پروتئینی و DOI معتبر وارد آموزش می‌شوند.")
        st.caption("در هر بخش آموزش حداقل ۱۰ مقاله و ۵۰ گروه شیمیایی لازم است. بررسی همهٔ ۲۰ تنظیم و پنج بخش بیرونی ممکن است چند دقیقه طول بکشد.")
        choices={r["run_id"]:r["parameters"]["source"]+" · "+r["run_id"][-6:] for r in reversed(runs)
                 if r["kind"]=="dataset_qc" and r["status"]=="completed"}
        if not choices:
            st.info("ابتدا در پروژهٔ باز، یک فایل را در بانک داده بررسی کنید.")
        else:
            rid=st.selectbox("گزارش کیفیت",list(choices),format_func=choices.get,key="qsar_data")
            try:
                data=training_data(verified(project,rid))
            except ValueError as exc:
                st.warning(str(exc))
            else:
                st.write(f"{len(data)} مشاهده از {data.publication_id.nunique()} مقاله")
                if st.button("آموزش سه مدل و خط پایه",type="primary",key="fit_qsar"):
                    bar=st.progress(0)
                    train_project(project,root,rid,lambda i:bar.progress(i/6,text=f"بخش {i+1} از ۶"))
                    st.rerun()
    with tab:
        if sources:
            source=st.selectbox("بستهٔ رگرسیون برای امتیازدهی و ارزیابی",list(sources),format_func=sources.get)
            out=ref if source=="C1" else verified(project,source,"qsar_train")
            info=json.loads((out/"models.json").read_text())
        options={}
        if sources:
            options={name:"pIC50 · "+name for name in info["models"]}
        for k,r in catalog.items():
            options[k]=k+" · "+r["cohort"]+" · "+r["scope"]
        if not options:
            st.info("پس از آموزش مدل، امتیازدهی فعال می‌شود. وزن‌های پژوهشی در بستهٔ کامل موجودند.")
        else:
            name=st.selectbox("مدل",list(options),format_func=options.get,key="qsar_choice")
            if name in catalog:
                st.caption("طبقه‌بندی مقالهٔ دوم بر اساس آستانهٔ IC50 کمتر از ۱۰۰۰ نانومولار. خروجی بدون واحد است و احتمال موفقیت آزمایش را نشان نمی‌دهد.")
                st.json(catalog[name],expanded=False)
            else:
                st.caption("پیش‌بینی pIC50 برای سنجش قارچی L-DOPA است. ارزیابی داخلی است و برای انسان اعتبارسنجی نشده است.")
                st.json(info["models"][name],expanded=False)
            smi=st.text_input("SMILES",value="O=c1cc(CO)occ1O",key="qsar_molecule")
            if st.button("محاسبهٔ امتیاز",type="primary",key="score_qsar"):
                result=classifier(binary,name,smi) if name in catalog else score(out,name,smi)
                a,b,c=st.columns(3)
                if name in catalog:
                    a.metric("امتیاز خام",f"{result['score_native']:.4f}")
                    b.metric("امتیاز کالیبره",f"{result['score_calibrated']:.4f}")
                else:
                    a.metric("pIC50",f"{result['pIC50']:.3f}")
                    b.metric("آستانهٔ پوشش", f"{result['threshold']:.4f}")
                c.metric("بیشترین شباهت تانیموتو", f"{result['max_tanimoto']:.4f}")
                result["interpretation"] = show_coverage(result)
                encoded=json.dumps(result,ensure_ascii=False,indent=2).encode()
                if project:
                    run=project.begin_run("qsar_score",parameters=dict(model=name,origin="Article2" if name in catalog else source,
                                                                   weight_sha256=result["weight_sha256"]))
                    try:
                        (project.output_directory(run)/"prediction.json").write_bytes(encoded)
                        project.finish_run(run)
                    except Exception as exc:
                        project.finish_run(run,status="failed",error=str(exc))
                        raise
                st.download_button("دریافت نتیجه و شناسهٔ مدل",encoded,"prediction.json","application/json")
    with results:
        if sources:
            st.subheader("پیش‌بینی‌های خارج از بخش آموزش")
            st.caption("هر مقاله وزن یکسان دارد. سطرهای all برای تمام مشاهدات و supported برای بخش دارای پوشش ساختاری هستند.")
            st.dataframe(pd.read_csv(out/"metrics.csv"),hide_index=True)
            st.write(f"اختلاف MAE انتخاب خودکار و میانگین با وزن برابر مقاله‌ها {info['macro_difference']:.3f} است. فاصلهٔ ۹۵٪ از {info['ci95'][0]:.3f} تا {info['ci95'][1]:.3f} است.")
            st.caption("انتخاب خودکار در هر بخش داخلی انجام شده است. این ارزیابی روی منابع قبلاً دیده‌شده است و بازبینی همهٔ مقالات اولیه هنوز کامل نشده است.")
            st.json(info,expanded=False)
            for filename in ["metrics.csv","predictions.csv","search.csv","splits.csv","models.json"]:
                st.download_button(filename,(out/filename).read_bytes(),file_name=filename)
        else:
            st.info("هنوز بستهٔ رگرسیون قابل ارزیابی موجود نیست.")
    with library:
        st.write("مدل‌های قابل آموزش شامل Ridge، Random Forest و SVR هستند. خط پایه میانگین با وزن برابر مقاله‌هاست.")
        registry=read_csv(root/"configs/model_catalog.csv")
        registry["وضعیت"]=registry.model_id.map(lambda k:"قابل اجرا" if k in catalog else "صرفاً معرفی")
        st.dataframe(registry[["model_id","name","وضعیت","task","output","DOI"]],hide_index=True)
        st.caption("مدل قدیمی ΔpIC50 به دو ساختار نیاز دارد. مدل‌های معرفی‌شدهٔ دیگران تا تأیید وزن و روش محاسبه قابل اجرا نیستند.")

