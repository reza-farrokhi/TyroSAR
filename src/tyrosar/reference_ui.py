"""Research-only study viewer, safe to open without bundled data."""
import io
import zipfile
import streamlit as st
import pandas as pd
from .reference import tables,verify,audit
from .evidence import package,parse
from tempfile import TemporaryDirectory
from pathlib import Path


def show_reference(root):
    st.title("مطالعهٔ مرجع مقالهٔ دوم")
    st.warning("نسخهٔ موقت • پیش‌اجرای فنی، نتیجهٔ نهایی دینامیک نیست. نتایج تاریخی در بخش داکینگ و دینامیک جدا مانده‌اند.")
    base=root/"results/article2_reference"
    if not (base/"manifest.json").is_file():
        st.info("داده‌های منتشرنشده در بستهٔ پژوهشی قرار دارند. برای مثال‌های آموزشی به داکینگ و دینامیک بروید.")
        return
    results=tables(base)
    report=results["metrics"]
    common=report[(report.scope=="common_fungal")&(report.score=="score_native")]
    tabs=st.tabs(["ارزیابی مدل‌ها","کاندیدها و داکینگ","آماده‌سازی دینامیک","بازتولید و منابع"])
    with tabs[0]:
        st.write("مقایسه روی ۱۳۴ ساختار آزمون مشترک قارچی شامل ۲۳ مورد فعال، با تعریف IC50 کمتر از ۱۰۰۰ نانومولار")
        st.dataframe(common.pivot(index="model",columns="metric",values="computed").reset_index(),hide_index=True)
        st.caption("M01 قارچی و M03 تجمیعی فقط روی بخش توسعه برازش شده‌اند. اختلاف شاخص‌ها توصیفی است. این آزمون داخلی مقالهٔ دوم با اعتبارسنجی مستقل نرم‌افزار تفاوت دارد.")
        st.write("جدول کامل شامل امتیاز خام و کالیبره، آزمون اختصاصی هر مدل و مجموعهٔ مشترک")
        st.dataframe(report,hide_index=True)
    with tabs[1]:
        st.warning("بازداکینگ معیار از پیش تعیین‌شده را برآورده نکرد. همهٔ نتایج داکینگ اکتشافی هستند.")
        st.caption("M02 و M04 با تمام داده‌های واجد شرایط آموزش دیده‌اند. امتیازهای طبقه‌بندی، CNNscore و Vina در مقیاس‌های متفاوت‌اند.")
        frame=results["candidates"]
        st.dataframe(frame[["parent","role","state","charge","M02_calibrated","M04_calibrated","Vina_parent","Vina_state","GNINA_state"]],hide_index=True)
        st.write("Vina بر حسب kcal/mol • میانهٔ سه بذر برای هر حالت و سپس میانهٔ حالت‌ها برای هر مولکول")
        st.dataframe(results["docking"],hide_index=True)
        raw=(root/"results/evidence/Iteration 3 docking.csv").read_bytes()
        rows,_=parse(raw)
        expected=results["docking"].set_index("parent_id").computed.to_dict()
        if len(rows)!=len(expected) or any(r["x"] not in expected or abs(float(r["value"])-expected[r["x"]])>1e-9 for r in rows):
            st.error("دادهٔ شکل با محاسبهٔ تازه همخوان نیست.")
        else:
            image,archive=package(raw)
            st.image(image)
            st.download_button("شکل داکینگ، داده و کد رسم",archive,"docking.zip")
    with tabs[2]:
        st.write("در تکرار سوم، برای کاندید دوم در انتخاب اولیه s01 خنثی گزارش شد. برای R3A حالت کربوکسیلات s02 با بار منفی یک آماده شده است. امتیاز حالت اول به حالت دوم منتقل نمی‌شود.")
        st.dataframe(results["preflight"][["alias","state_id","formal_charge","technical_preflight_pass","production_MD_executed","state_smiles"]],hide_index=True)
        st.caption("KON و KOA دو حالت کوجیک‌اسید هستند. کاندید ذخیره در این پیش‌اجرا حضور ندارد. برای ثبت نتیجهٔ نهایی، فایل اجرای تولیدی و خروجی تحلیل متناظر با هر سیستم لازم است.")
    with tabs[3]:
        st.caption("در بازآزمایی، وزن‌های ذخیره‌شده دوباره امتیازدهی می‌کنند. آموزش و شبیه‌سازی تکرار نمی‌شود.")
        st.dataframe(pd.DataFrame.from_dict(verify(base),orient="index"))
        if st.button("بازآزمایی همهٔ امتیازها و دریافت گزارش",key="article2_audit"):
            with TemporaryDirectory() as tmp, st.spinner("در حال کنترل امتیازها و شناسه‌ها"):
                replay=audit(base,Path(tmp))
                buf=io.BytesIO()
                with zipfile.ZipFile(buf,"w",zipfile.ZIP_DEFLATED) as z:
                    for p in Path(tmp).glob("*.csv"):
                        z.write(p,p.name)
                    z.write(base/"manifest.json","manifest.json")
                st.session_state["article2_export"]=buf.getvalue()
                st.success(f"{len(replay['scores'])} پیش‌بینی با تلورانس یک‌میلیونیم تأیید شد.")
        if "article2_export" in st.session_state:
            st.download_button("گزارش بازآزمایی",st.session_state["article2_export"],"article2_audit.zip")
        for key,df in results.items():
            if not df.empty:
                st.download_button(key+".csv",df.to_csv(index=False).encode("utf-8-sig"),key+".csv")
