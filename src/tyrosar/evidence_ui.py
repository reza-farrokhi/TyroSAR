import csv
import streamlit as st
from .evidence import parse, package, record

LABELS = {"Legacy docking":"تکرار قبلی · داکینگ، جدول ۲",
          "Legacy MD 1":"تکرار قبلی · میانگین RMSD ستون فقرات",
          "Legacy MD 2":"تکرار قبلی · میانگین شعاع ژیراسیون",
          "Legacy MD 3":"تکرار قبلی · میانگین RMSD لیگاند",
          "Legacy MD 4":"تکرار قبلی · فاصلهٔ لیگاند تا مس، دو سیستم",
          "Iteration 3 docking":"تکرار سوم · داکینگ اکتشافی",
          "Published kojic acid":"مقاله · کوجیک‌اسید"}


def show_evidence(project,root):
    st.title("داکینگ و دینامیک")
    st.caption("هر شکل یک پروتکل دارد. امتیاز داکینگ یا پایداری هندسی به‌تنهایی قدرت مهار را نشان نمی‌دهد.")
    view, sources, guide = st.tabs(["مقایسه و رسم","مطالعات منتشرشده","ورود داده و روش‌ها"])
    samples=root/"data/examples/series"
    files={p.stem:p.read_bytes() for folder in (root/"results/evidence",samples)
           for p in sorted(folder.glob("*.csv"))}
    with guide:
        st.write("برای هر سیستم و تکرار دینامیک یک CSV با مشخصات ثابت بسازید. در داکینگ هر ردیف یک سیستم یکتا است. برای داده‌های خود status را user data بگذارید.")
        for p in sorted(samples.glob("Demo*.csv")):
            st.download_button("الگوی ساختگی "+p.stem,p.read_bytes(),p.name)
        st.write("RMSD بر حسب زمان صعودی با time (ps) یا time (ns) و RMSF بر حسب شمارهٔ جایگاه با residue وارد می‌شود. واحد طول nm یا A است. گروه اتمی، ساختار مرجع، هم‌ترازی، بازه، شناسهٔ سیستم و تکرار را ثبت کنید. برای Docking از kcal/mol یا kJ/mol استفاده کنید.")
        st.write("روش‌های تکمیلی که این بخش اجرا نمی‌کند")
        st.markdown("- [GROMACS rmsf](https://manual.gromacs.org/current/onlinehelp/gmx-rmsf.html) برای محاسبهٔ نوسان به مسیر، مرجع و انتخاب اتمی نیاز دارد. ابزار جداگانه و متن‌باز است.\n- [OpenFE](https://docs.openfree.energy/) برای محاسبات اختلاف انرژی آزاد به ساختار کمپلکس، نگاشت لیگاندها، پارامترها و منابع محاسباتی نیاز دارد. ابزار جداگانه و متن‌باز است.")
    with sources:
        st.markdown("[مطالعهٔ مشتقات تیواکسازولیدینون](https://pmc.ncbi.nlm.nih.gov/articles/PMC7753086/) · داکینگ 2Y9X با Vina 1.1.2 برای کوجیک‌اسید امتیاز −۵٫۷ kcal/mol گزارش کرد. نتیجه در فهرست شکل‌ها قابل انتخاب است.")
        st.markdown("[مطالعهٔ آربوتین، شکل ۴](https://pmc.ncbi.nlm.nih.gov/articles/PMC12464207/#Fig4) · نویسندگان برای دو حالت اتصال آربوتین به تیروزیناز قارچی، RMSD ستون فقرات را پس از ۲۰۰ نانوثانیه عموماً بالاتر از ۱٫۴ آنگستروم گزارش کردند. بازهٔ RMSF در شکل ۳۰۰ تا ۵۰۰ نانوثانیه است. این توصیف با میانگین ۱۰۰ نانوثانیه‌ای قابل ادغام نیست.")
        st.caption("این موارد نقل نتیجه‌اند. فایل مسیر و پوز مقاله‌ها در این بخش بازتحلیل نشده است.")
    with view:
        uploads=st.file_uploader("افزودن سری‌های CSV",type=["csv"],accept_multiple_files=True)
        for i,file in enumerate(uploads):
            try:
                raw=file.getvalue()
                if raw.decode("utf-8-sig").splitlines()[:1]==["time_ps,rmsd_nm,replica_id,metric,reference,atom_selection,data_status"]:
                    from .study import convert_profile
                    from io import BytesIO
                    raw=convert_profile(BytesIO(raw)).to_csv(index=False).encode()
                    st.caption("نمونهٔ آموزشی از پیکوثانیه به نانوثانیه و از نانومتر به آنگستروم تبدیل شد.")
                parse(raw)
                files[f"{i+1} · {file.name}"]=raw
            except (ValueError,csv.Error) as err:
                st.error(f"{file.name} · {err}")
        if not files:
            st.info("یک فایل CSV وارد کنید.")
            return
        names=list(files)
        primary=st.selectbox("سری اصلی",names,index=names.index("Legacy MD 1") if "Legacy MD 1" in names else 0,
                             format_func=lambda k:LABELS.get(k,k),key="ev_main")
        second=st.selectbox("مقایسه با",[""]+[n for n in names if n!=primary],
                            format_func=lambda k:LABELS.get(k,k or "بدون مقایسه"),key="ev_other")
        selected=[primary]+([second] if second else [])
        parsed=[parse(files[n]) for n in selected]
        if second:
            a,b=[item[1] for item in parsed]
            differences=[{"مشخصه":k,"اول":v,"دوم":b[k]} for k,v in a.items() if v!=b[k]]
            if differences:
                st.dataframe(differences,hide_index=True)
            st.info("شکل‌ها محورهای مستقل دارند. برابری برچسب‌ها هم‌ارزی دو پروتکل را ثابت نمی‌کند.")
        for i,(name,col) in enumerate(zip(selected,st.columns(len(selected)))):
            with col:
                rows,meta=parsed[i]
                st.subheader(LABELS.get(name,name))
                if meta["status"]=="historical summary":
                    st.warning("خلاصهٔ پیش‌نویس قبلی، بدون بررسی مسیر خام. به مولکول‌های جدید تعمیم ندهید.")
                    if meta["metric"]=="Docking":
                        st.caption("جدول ۲ با احتساب کنترل ۱۶ ردیف دارد. تعداد با عنوان جدول ناسازگار است. معیار مرکز جرم جایگزین RMSD اتم‌های سنگین نیست.")
                elif meta["status"]=="exploratory":
                    st.warning("بازداکینگ ناموفق بود. این خروجی اکتشافی است و پوز تأییدشده برای MD نیست.")
                elif meta["status"]=="synthetic":
                    st.warning("مثال ساختگی برای آزمون رابط")
                else:
                    st.caption(meta["status"])
                st.text(meta["atoms"]+" · "+meta["window"]+" · "+meta["method"])
                image,archive=package(files[name])
                st.image(image)
                with st.expander("داده، منبع و پروتکل"):
                    st.json(meta)
                    st.dataframe([{k:r[k] for k in ("x","value")} for r in rows],hide_index=True)
                st.download_button("شکل، داده، کد و تنظیمات",archive,f"plot_{i+1}.zip",key=f"ev_zip{i}")
                if project and st.button("ثبت شکل در پروژه",key=f"ev_save{i}"):
                    st.success("ثبت شد · "+record(project,files[name]))
