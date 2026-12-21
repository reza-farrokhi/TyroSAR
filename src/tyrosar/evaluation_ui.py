"""Report the fixed internal benchmark, independently of participant outcomes."""
import json
import pandas as pd
import streamlit as st
from .project_store import sha256_file


def show_evaluation(root):
    st.title("ارزیابی علمی")
    base=root/"results/evaluation9"
    if not (base/"report_hashes.json").is_file():
        st.info("داده‌ها و گزارش ارزیابی داخلی در بستهٔ پژوهشی قرار دارند.")
        return
    for name,digest in json.loads((base/"report_hashes.json").read_text()).items():
        if name not in ("metrics.csv","effects.csv","papers.csv","review_queue.csv","sources.csv","mapping.csv") or sha256_file(base/name)!=digest:
            raise ValueError("فایل گزارش تغییر کرده است. گزارش را دوباره تولید کنید.")
    st.caption("اعتبارسنجی داخلی • ۵۲۷ مشاهده از ۶۱ مقاله • هر بار همان آزمون قارچی L-DOPA")
    st.warning("آزمون خارجی و مطالعه با کاربر انجام نشده‌اند. برای سه منبع، واحد یا منشأ داده هنوز نیاز به بررسی دارد.")
    m=pd.read_csv(base/"metrics.csv")
    effects=pd.read_csv(base/"effects.csv")
    results,detail,quality,study=st.tabs(["نتیجهٔ اصلی","دامنه و مدل‌ها","بررسی منابع","ارزیابی کاربری"])
    with results:
        st.write("C1 فقط L-DOPA، C2 با افزودن L-tyrosine و C3 همهٔ مشاهدات قارچی واجد شرایط، شامل سوبسترای نامشخص است. تفاوت فقط در داده‌های آموزشی است.")
        t=m[m.scope=="all"].pivot(index="cohort",columns="model",values="macro_MAE")
        t=t[["Auto","Mean"]].join(effects[(effects.scope=="all")&(effects.contrast=="Auto-Mean")].set_index("cohort")[["delta","low","high"]])
        st.dataframe(t.rename(columns={"Auto":"مدل منتخب","Mean":"میانگین پایه","delta":"اختلاف","low":"کران پایین","high":"کران بالا"}))
        st.write("معیار اصلی میانگین خطای مطلق مقاله‌هاست. اختلاف منفی به نفع مدل است. فاصلهٔ ۹۵٪ با بازنمونه‌گیری جفت‌شده از مقاله‌ها محاسبه شد.")
        st.info("برتری C1 نسبت به خط پایه تأیید نشد. در مقایسهٔ اکتشافی، خطای C3 کمتر بود. R² آن حدود ۰٫۰۴ است. این نتیجه برای توصیهٔ کاربرد قطعی کافی نیست.")
        st.caption("جداسازی هم‌زمان مقاله و اسکفولد در C1 به حداقل گروه‌های آموزشی نرسید. برای این طرح نتیجهٔ کامل گزارش نمی‌شود.")
    with detail:
        scope=st.selectbox("دامنه",["all","supported","unsupported","posthoc_eval_only"],
            format_func=lambda k:{"all":"همه","supported":"در دامنهٔ ساختاری","unsupported":"خارج از دامنه","posthoc_eval_only":"تحلیل پسینی بدون سه منبع در محاسبهٔ خطا"}[k])
        st.dataframe(m[m.scope==scope],hide_index=True)
        st.dataframe(effects[effects.scope==scope],hide_index=True)
        st.caption("مجموعهٔ داخل دامنه با آموزش تغییر می‌کند. در تحلیل پسینی پیش‌بینی‌ها ثابت‌اند و سه منبع فقط از محاسبهٔ خطا حذف شده‌اند.")
        for n in ["metrics","effects","papers"]:
            st.download_button(n+".csv",(base/(n+".csv")).read_bytes(),n+".csv")
    with quality:
        st.write("تطبیق ۹۸۲ مشاهده با فایل ورودی، صحت استخراج از مقالهٔ اصلی را تضمین نمی‌کند. برای ۴۶ مشاهده از ۱۰ مقاله، بازبینی مستقل لازم است.")
        st.dataframe(pd.read_csv(base/"sources.csv"),hide_index=True)
        st.warning("واحد 4f و کوجیک‌اسید در چکیده و دادهٔ ثبت‌شده هزار برابر اختلاف دارد. تا رفع ابهام جدول اصلی، اعداد تصحیح نشده‌اند.")
        for n in ["review_queue","mapping","sources"]:
            st.download_button(n+".csv",(base/(n+".csv")).read_bytes(),n+".csv")
    with study:
        st.write("متقاضی ثبت‌شده در این بسته صفر نفر است. فرم‌های A و B شامل کنترل ورودی، امتیازدهی، تشخیص سازگاری و بازتولید شکل‌اند.")
        st.caption("برای اجرای مطالعه، راهنمای گام ۹ و پوشهٔ study را ببینید. پیش از شروع، رضایت، ضوابط مؤسسه، زمان پایان جذب، سخت‌افزار و نسخهٔ آزمون باید ثبت شوند.")
        for name in ["usability_task_protocol.csv","participant_counterbalance_plan.csv","user_study_log_TEMPLATE.csv"]:
            st.download_button(name,(base/"protocol"/name).read_bytes(),name)
