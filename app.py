from __future__ import annotations

from html import escape
import io
import json
from pathlib import Path
import tempfile

import networkx as nx
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from tyrosar.analysis import run_analysis
from tyrosar.chemistry import molecule_svg, similarity, standardize
from tyrosar.pairs import summarize_transformations
from tyrosar.decision_ui import decision_substrate_selector, render_decision_tabs
from tyrosar.workbench_ui import apply_styles, render_sidebar, render_page, analyze_uploaded_file, active_project
from tyrosar.project_store import ProjectError

ROOT = Path(__file__).resolve().parent
STAGE2 = ROOT / "results/stage2"
source_audit_path = STAGE2 / "source_audit/source_table_checks.json"
source_audit = json.loads(source_audit_path.read_text()) if source_audit_path.exists() else {"cases": []}
source_cases = {r["evidence_id"]: r for r in source_audit["cases"]}
st.set_page_config(page_title="TyroSAR · فضای پژوهش", page_icon="🧪", layout="wide")
apply_styles()
workspace_view = render_sidebar(ROOT)
if workspace_view != "explorer":
    render_page(ROOT, workspace_view)
    st.stop()



@st.cache_data(show_spinner=False)
def load_tables(directory: str, manifest_stamp: int):
    path = Path(directory)
    names = ["records", "activities", "compounds", "pair_evidence", "structural_pairs", "sensitivity"]
    tables = {name: pd.read_csv(path/(name+".csv")).fillna("") for name in names}
    tables["summary"] = json.loads((path/"summary.json").read_text())
    return tables


def molecule_card(smiles: str, label: str, constant: str = ""):
    st.markdown(f'<div class="mol-panel"><b>{escape(label)}</b>{molecule_svg(smiles,constant)}</div>', unsafe_allow_html=True)


def csv_download(label: str, frame: pd.DataFrame, name: str, key: str):
    st.download_button(label, frame.to_csv(index=False).encode("utf-8-sig"), file_name=name, mime="text/csv", key=key)


def draw_pair(e):
    a, b = st.columns(2)
    with a:
        molecule_card(e.smiles_a, "مولکول A", e.constant_smiles)
        st.caption(e.source_compounds_a or e.structure_id_a)
        st.metric("IC₅₀ مولکول A ـ نانومولار", f"{e.IC50_nM_a:,.4g}")
    with b:
        molecule_card(e.smiles_b, "مولکول B", e.constant_smiles)
        st.caption(e.source_compounds_b or e.structure_id_b)
        st.metric("IC₅₀ مولکول B ـ نانومولار", f"{e.IC50_nM_b:,.4g}")
    if e.fold_b_over_a >= 1:
        text = f"مولکول B در این آزمون {e.fold_b_over_a:,.2f} برابر قوی‌تر از A ثبت شده است."
    else:
        text = f"مولکول B در این آزمون {1/e.fold_b_over_a:,.2f} برابر ضعیف‌تر از A ثبت شده است."
    st.info(text)
    st.code(e.transformation, language=None)
    st.caption("تبدیل بالا از A به B است؛ اتم‌های خارج از بخش ثابت، در ساختارها برجسته شده‌اند.")
    if e.reference_url:
        st.link_button(e.publication_title or e.publication_doi or "مقالهٔ منبع", e.reference_url)
    with st.expander("شرایط و شواهد این مقایسه"):
        st.write("بافت آزمون:", e.assay_context_id)
        st.write("سوبسترای استخراج‌شده از شرح:", e.substrate)
        st.write(e.assay_description)
        checked = source_cases.get(e.name) if output.resolve() == (ROOT/"results/pilot_v1").resolve() else None
        if checked and checked["verification_status"] == "verified_table_and_structure_mapping":
            st.caption("مقدار IC₅₀ و نگاشت ساختار با جدول مقالهٔ اصلی تطبیق داده شد؛ این بررسی تأیید آزمایشگاهی تازه نیست.")
            st.write("محل در منبع:", checked["table_location"])
            st.write("سوبسترای بررسی‌شده در مقاله:", checked["verified_substrate"])
            if checked.get("threshold_status") == "threshold_sensitive":
                st.info("این جفت بر پایهٔ میانگین‌ها ۱۱۴ برابر اختلاف دارد. با تغییر مقادیر به اندازهٔ یک SE گزارش‌شده، دامنهٔ حساسیت حدود ۶۴٫۷ تا ۱۶۵٫۳ برابر است؛ پس برچسب صدبرابری حساس است. این دامنه، فاصلهٔ اطمینان نیست.")
        else:
            st.caption("تطبیق با جدول مقالهٔ اصلی: در انتظار بازبینی")
        st.code("A: " + e.smiles_a + "\nB: " + e.smiles_b, language=None)


with st.sidebar:
    st.caption("فیلترهای کاوشگر ساختار–فعالیت")
    with st.expander("تحلیل فایل جدید"):
        st.caption("CSV استاندارد با ستون‌های SMILES، IC50_nM، target_id، target_species، assay_context_id و assay_format وارد کنید. شناسهٔ آزمون باید بافت واقعی یک سنجش را مشخص کند.")
        uploaded = st.file_uploader("جدول سنجش‌ها", type=["csv"], key="uploaded_assays")
        uploaded_provenance = st.file_uploader("جدول ردیابی منابع ـ اختیاری", type=["csv"], key="uploaded_provenance")
        template = ROOT/"data/examples/assay_input_template.csv"
        if template.exists():
            st.download_button("دریافت الگوی ورودی ساختگی",template.read_bytes(),"assay_input_template.csv","text/csv")
        if st.button("اجرای تحلیل فایل", key="run_upload", disabled=uploaded is None):
            try:
                with st.spinner("ثبت فایل‌ها در پروژه و استخراج شواهد…"):
                    project_output = analyze_uploaded_file(ROOT, uploaded, uploaded_provenance)
                st.session_state["active_output"]=str(project_output)
                for key in ["species","target","assay","chosen_pair","neighbor"]:
                    st.session_state.pop(key,None)
                st.success("تحلیل فایل آماده شد.")
            except (ValueError,RuntimeError,KeyError,pd.errors.ParserError) as error:
                st.error(str(error))
    if (ROOT/"results/pilot_v1/summary.json").exists() and st.button("بازگشت به دادهٔ تیروزیناز",key="reset_dataset"):
        st.session_state.pop("active_output",None)
        for key in ["species","target","assay","chosen_pair","neighbor"]:
            st.session_state.pop(key,None)

default_output = ROOT/"results/pilot_v1"
if not (default_output/"summary.json").exists():
    default_output = ROOT/"data/examples/synthetic_preview"
output = Path(st.session_state.get("active_output", default_output))
if output == ROOT/"data/examples/synthetic_preview":
    st.warning("نمای آزمایشی با سه ردیف ساختگی برای آشنایی با رابط. از بانک داده، فایل خود را وارد کنید.")

try:
    current_project = active_project()
    if current_project and output.resolve().is_relative_to(current_project.root):
        current_project.verified_output()
except ProjectError as error:
    st.error(str(error))
    st.stop()
if not (output/"summary.json").exists():
    st.info("یک پروژه بسازید، دادهٔ خود را در بانک داده بررسی کنید و از بخش پروژه‌ها تحلیل را اجرا کنید.")
    st.stop()
bundle=load_tables(str(output),(output/"manifest.json").stat().st_mtime_ns)
records,activities,compounds,evidence=(bundle[n] for n in ["records","activities","compounds","pair_evidence"])
summary=bundle["summary"]
species_options=sorted(set(activities.target_species)) if len(activities) else sorted(set(records.target_species))
default_species=summary["primary_species"] if summary["primary_species"] in species_options else species_options[0]
with st.sidebar:
    if st.session_state.get("species") not in species_options:
        st.session_state.pop("species",None)
    species=st.selectbox("گونهٔ آنزیم",species_options,index=species_options.index(default_species),key="species")
    species_evidence=evidence[evidence.target_species.eq(species)]
    target_options=sorted(set(activities[activities.target_species.eq(species)].target_id)) if len(activities) else sorted(set(records[records.target_species.eq(species)].target_id))
    if st.session_state.get("target") not in target_options:
        st.session_state.pop("target",None)
    target=st.selectbox("تارگت",target_options,key="target")
    species_evidence=species_evidence[species_evidence.target_id.eq(target)]
    assay_options=["همهٔ آزمون‌ها"]+sorted(set(species_evidence.assay_context_id))
    if st.session_state.get("assay") not in assay_options:
        st.session_state.pop("assay",None)
    assay=st.selectbox("بافت آزمون",assay_options,key="assay")
    if st.session_state.get("threshold") not in [2.0,1.5,1.0]:
        st.session_state.pop("threshold",None)
    threshold=st.selectbox("حد اختلاف برای پرتگاه",[2.0,1.5,1.0],
                           format_func=lambda t:{2.0:"۱۰۰ برابر",1.5:"حدود ۳۲ برابر",1.0:"۱۰ برابر"}[t],key="threshold")
    st.caption("فعالیت‌ها درون هر آزمون مقایسه می‌شوند. بازبینی جدول‌های مقاله‌های اصلی هنوز کامل نشده است.")
    decision_substrate = decision_substrate_selector(activities[activities.target_species.eq(species) & activities.target_id.eq(target)])

selected=species_evidence if assay=="همهٔ آزمون‌ها" else species_evidence[species_evidence.assay_context_id.eq(assay)]
cliffs=selected[selected.abs_delta_pIC50.ge(threshold-1e-12)]
st.title("کاوشگر روابط ساختار–فعالیت")
st.markdown('<p class="app-subtitle">تغییر ساختار را با فعالیت آزمایشگاهی، شرایط آزمون و منبع آن بررسی کنید.</p>',unsafe_allow_html=True)
m1,m2,m3,m4=st.columns(4)
m1.metric("شاهد جفت در آزمون",f"{len(selected):,}")
m2.metric("جفت ساختاری یکتا",f"{selected.pair_id.nunique():,}")
m3.metric("شاهد دارای اختلاف بالا",f"{len(cliffs):,}")
m4.metric("مقالهٔ منبع",f"{len(set(selected.publication_id)-{''}):,}")
quality_tab,query_tab,design_tab,panel_tab,pair_tab,network_tab,transform_tab,research_tab,export_tab=st.tabs(
    ["داده و کیفیت","جست‌وجوی مولکول","پیشنهاد تغییر","انتخاب مولکول‌ها","مقایسهٔ دو مولکول","نقشهٔ فعالیت","تبدیل‌ها و شواهد","اعتبارسنجی پژوهشی","خروجی پژوهشی"])

render_decision_tabs(design_tab, panel_tab, root=ROOT, output=output, evidence=evidence, activities=activities,
                     species=species, target=target, assay=assay, substrate=decision_substrate, source_audit=source_audit)

with quality_tab:
    st.subheader("پوشش داده و کیفیت شواهد")
    st.dataframe(pd.DataFrame(summary["species"]),hide_index=True,width="stretch")
    st.caption("تعداد ردیف، تعداد مولکول و تعداد آزمایش مستقل یکسان نیستند. ستون pair_observations تعداد شواهد جفت در بافت‌های آزمون است.")
    reasons=records[records.exclusion_reason.ne("")].exclusion_reason.value_counts().rename_axis("علت کنارگذاشتن").reset_index(name="تعداد ردیف")
    st.dataframe(reasons,hide_index=True,width="stretch")
    with st.expander("رکوردهای نیازمند بررسی"):
        columns=[c for c in ["assay_row_id","target_species","source_assay_id","assay_description","exclusion_reason","reference_url"] if c in records]
        st.dataframe(records[records.exclusion_reason.ne("")][columns],hide_index=True,width="stretch")
    st.caption("سوبسترا از شرح منبع استخراج شده و هنوز برای همهٔ سری‌ها با روش مقاله تطبیق داده نشده است.")

with query_tab:
    st.subheader("مولکول خود را وارد کنید")
    query=st.text_input("SMILES",value="O=c1cc(CO)occ1O",key="query_smiles")
    example_path=ROOT/"data/examples/rl10_reference.json"
    if example_path.exists():
        def select_rl10():
            ref=json.loads(example_path.read_text())
            st.session_state["query_smiles"]=ref["canonical_smiles"]
            st.session_state["query_standardized"]=standardize(ref["canonical_smiles"])["smiles_standardized"]
        st.button("نمایش نمونهٔ RL10 از پروژه",key="load_rl10",on_click=select_rl10)
        st.caption("ساختار مرجع CHEMBL2333271 مطابق شناسهٔ ذکرشده برای RL10 در مقالهٔ دوم؛ این نمونه فقط جست‌وجوی شواهد را نشان می‌دهد.")
    if st.button("جست‌وجوی ساختار",key="search_molecule"):
        result=standardize(query)
        if result["structure_status"]!="ok":
            st.session_state.pop("query_standardized",None)
            st.warning("ساختار نامعتبر یا خارج از دامنهٔ این نسخه است؛ یک مولکول آلی با SMILES معتبر وارد کنید.")
        else:
            st.session_state["query_standardized"]=result["smiles_standardized"]
    if "query_standardized" in st.session_state:
        qs=st.session_state["query_standardized"]
        molecule_card(qs,"ساختار جست‌وجوشده")
        act=activities[activities.target_species.eq(species)&activities.target_id.eq(target)]
        available=compounds[compounds.structure_id.isin(act.structure_id)].copy() if len(act) else compounds.iloc[:0].copy()
        available["similarity"]=available.smiles_standardized.map(lambda s:similarity(qs,s))
        neighbors=available.sort_values(["similarity","structure_id"],ascending=[False,True]).head(15)
        if neighbors.empty:
            st.info("در انتخاب فعلی، شاهد فعالیت قابل استفاده‌ای وجود ندارد.")
        else:
            st.dataframe(neighbors[["structure_id","smiles_standardized","similarity"]],hide_index=True,width="stretch")
            candidate=st.selectbox("انتخاب همسایه برای مشاهدهٔ فعالیت‌های ثبت‌شده",list(neighbors.structure_id),key="neighbor")
            mol=neighbors[neighbors.structure_id.eq(candidate)].iloc[0]
            molecule_card(mol.smiles_standardized,"مولکول ثبت‌شده در داده")
            seen=act[act.structure_id.eq(candidate)]
            st.dataframe(seen[["IC50_nM","pIC50","assay_context_id","substrate","publication_doi","reference_url"]],hide_index=True,width="stretch")
            related=selected[selected.structure_id_a.eq(candidate)|selected.structure_id_b.eq(candidate)]
            st.caption(f"این همسایه در انتخاب فعلی {len(related)} شاهد جفت دارد. فعالیت اندازه‌گیری‌شدهٔ همسایه، فعالیت مولکول ورودی شما محسوب نمی‌شود.")

with pair_tab:
    st.subheader("تغییر ساختار و اختلاف فعالیت")
    only_cliffs=st.checkbox("فقط جفت‌های دارای اختلاف بالای انتخابی",value=True,key="only_cliffs")
    candidates=cliffs if only_cliffs else selected
    if candidates.empty:
        st.info("با این انتخاب، شاهدی پیدا نشد. نمایش همهٔ جفت‌ها یا انتخاب آزمون دیگر را امتحان کنید.")
    else:
        ordered=candidates.sort_values(["abs_delta_pIC50","evidence_id"],ascending=[False,True])
        lookup=ordered.set_index("evidence_id")
        def label_pair(key):
            e=lookup.loc[key]
            return f"{e.source_compounds_a or e.structure_id_a[-6:]} ↔ {e.source_compounds_b or e.structure_id_b[-6:]} · {e.fold_difference:,.1f} برابر · {e.publication_year}"
        chosen=st.selectbox("انتخاب شاهد جفت",list(ordered.evidence_id),format_func=label_pair,key="chosen_pair")
        draw_pair(lookup.loc[chosen])

with network_tab:
    st.subheader("نقشهٔ ساختار–فعالیت در یک آزمون")
    if assay=="همهٔ آزمون‌ها":
        st.info("از نوار کناری یک آزمون انتخاب کنید تا رنگ هر مولکول فعالیت همان آزمون را نشان دهد.")
    elif selected.empty:
        st.info("برای این آزمون، یال MMP موجود نیست.")
    else:
        graph=nx.Graph()
        for e in selected.itertuples():graph.add_edge(e.structure_id_a,e.structure_id_b,delta=e.abs_delta_pIC50)
        positions=nx.spring_layout(graph,seed=20261125)
        observations=activities[activities.target_species.eq(species)&activities.target_id.eq(target)&activities.assay_context_id.eq(assay)].set_index("structure_id")
        figure=go.Figure()
        for high,color,width in [(False,"#c9d9df",1),(True,"#db873f",2.4)]:
            x,y=[],[]
            for a,b,d in graph.edges(data=True):
                if (d["delta"]>=threshold-1e-12)!=high:continue
                x.extend([positions[a][0],positions[b][0],None]);y.extend([positions[a][1],positions[b][1],None])
            figure.add_trace(go.Scatter(x=x,y=y,mode="lines",line=dict(color=color,width=width),hoverinfo="skip",showlegend=False))
        nodes=list(graph)
        figure.add_trace(go.Scatter(x=[positions[n][0] for n in nodes],y=[positions[n][1] for n in nodes],mode="markers",
                                   marker=dict(size=14,color=[observations.loc[n,"pIC50"] for n in nodes],colorscale="Viridis",showscale=True,colorbar=dict(title="pIC50")),
                                   text=[f"{n}<br>IC50={observations.loc[n,'IC50_nM']:.4g} nM" for n in nodes],hoverinfo="text",showlegend=False))
        figure.update_layout(height=540,margin=dict(l=0,r=0,t=10,b=0),xaxis=dict(visible=False),yaxis=dict(visible=False),plot_bgcolor="white")
        st.plotly_chart(figure,width="stretch")
        st.caption("هر گره یک ساختار و هر یال یک جفت MMP است. یال نارنجی اختلاف بالای انتخابی را مشخص می‌کند.")

with transform_tab:
    st.subheader("تبدیل‌های ساختاری و پشتوانهٔ آن‌ها")
    transforms=summarize_transformations(selected)
    st.dataframe(transforms,hide_index=True,width="stretch")
    st.caption("تبدیل‌ها با محیط اطراف محل اتصال تفکیک شده‌اند. میانهٔ اختلاف در این جدول، تخمین تضمین‌شده برای یک مولکول تازه نیست. تعداد مقاله و سری در کنار تعداد جفت‌ها اهمیت دارد.")
    st.subheader("حساسیت به تعریف پرتگاه")
    st.dataframe(bundle["sensitivity"][bundle["sensitivity"].target_species.eq(species)],hide_index=True,width="stretch")

with research_tab:
    with st.expander("آخرین پایلوت بیرونی؛ نسخهٔ ۰.۳.۰"):
        pilot_path=ROOT/"results/stage4/evaluation_summary.json"
        if pilot_path.exists():
            pilot=json.loads(pilot_path.read_text())
            main=next(r for r in pilot["summaries"] if r["cohort"]=="strict_species" and r["evaluation_tier"]=="shortlist_primary" and r["method"]=="v030_support")
            st.write("در %s پرسش اصلی از %s مقاله، %s انتخاب واجد شروط حمایت صادر شد. دقتِ مشروطِ بدون انتخاب، قابل محاسبه نیست." % (main["queries"],main["publications"],main["selected"]))
            st.caption("این پایلوت مربوط به نسخهٔ ۰.۳.۰ و مستقل از فیلترهای جاری است. نسخهٔ ۰.۴.۰ شرح دامنه و علت نتیجه را اضافه می‌کند؛ دادهٔ فعالیت یا روش توصیهٔ تازه‌ای اضافه نشده است. بازاجرای همان ورودی‌های دیده‌شده، ارزیابی بیرونیِ جدید محسوب نمی‌شود.")
            path=ROOT/"docs/stage4/External_Validation_Report_FA.html"
            st.download_button("دریافت گزارش کامل پایلوت بیرونی",path.read_bytes(),file_name="external_validation_v030_fa.html",mime="text/html",key="download_stage4_report")
    st.subheader("تطبیق نمونه‌های منتخب با مقالهٔ اصلی")
    st.caption("نتایج این بخش مربوط به مجموعهٔ مرجع همراه برنامه است و با فیلتر گونه، آزمون یا فایل بارگذاری‌شده تغییر نمی‌کند.")
    if source_audit.get("cases"):
        s1,s2=st.columns(2)
        s1.metric("شاهد پرتگاه تطبیق‌داده‌شده",str(source_audit["verified_cases"]))
        s2.metric("شاهد در انتظار جدول اصلی",str(source_audit["pending_cases"]))
        source_frame=pd.DataFrame(source_audit["cases"])
        st.dataframe(source_frame[["publication_doi","compound_id_a","compound_id_b","snapshot_fold_difference","verification_status","verified_substrate"]],hide_index=True,width="stretch")
        st.caption("این بررسی شش نمونهٔ منتخب را پوشش می‌دهد؛ تمام داده‌های مدل یا تمام مقادیر کل مجموعه با مقالهٔ اصلی تطبیق داده نشده‌اند. بازبینی انسانی مستقل هم هنوز انجام نشده است.")
        csv_download("دریافت جزئیات تطبیق منابع",source_frame,"source_table_checks.csv","download_source_checks")
    assessment_path=STAGE2/"prediction/prediction_assessment.json"
    st.subheader("آزمون اکتشافی پیش‌بینی تغییر فعالیت")
    if assessment_path.exists():
        assessment=json.loads(assessment_path.read_text())
        st.write("دامنهٔ آزمون: تغییر pIC₅₀ بین دو عضو یک جفت ساختاری در یک آزمون؛ فقط تیروزیناز قارچی با L-DOPA طبق شرح منبع.")
        p1,p2,p3=st.columns(3)
        p1.metric("MAE مدل با وزن برابر مقاله‌ها",f"{assessment['selected_metrics']['publication_balanced_mae']:.3f}")
        p2.metric("MAE فرض تغییر صفر",f"{assessment['zero_change_metrics']['publication_balanced_mae']:.3f}")
        p3.metric("تعداد مقاله در آزمون نهایی",str(assessment["final_test_publications"]))
        ci=assessment["publication_bootstrap_model_minus_zero"]
        st.write(f"اختلاف خطای مدل منهای روش پایه: {ci['mean_difference']:.4f}؛ فاصلهٔ بوت‌استرپ ۹۵٪ بر اساس مقاله: [{ci['ci_low']:.4f}, {ci['ci_high']:.4f}].")
        st.info("بهبود کوچک است و فاصلهٔ اختلاف خطا صفر را در بر می‌گیرد. این ارزیابی از ادعای پیش‌بینی معتبر فعالیت پشتیبانی نمی‌کند. IC₅₀ مطلق مولکول تازه ارزیابی نشده است.")
        st.caption(f"آزمون نهایی: {assessment['final_test_pairs']} شاهد جفت از {assessment['final_test_publications']} مقاله؛ هم‌پوشانی دقیق ساختار و مقاله با آموزش صفر. پوشش معیار شباهت برای هر دو عضو جفت: {assessment['similarity_support_coverage']:.1%}؛ این معیار، اطمینان کالیبره‌شده نیست.")
        for name,label,mime in [("final_test_predictions.csv","دریافت خروجی آزمون نهایی","text/csv"),
                                 ("protocol_used.yaml","دریافت پروتکل ارزیابی","text/yaml"),
                                 ("prediction_assessment.json","دریافت گزارش عددی ارزیابی","application/json")]:
            path=STAGE2/"prediction"/name
            st.download_button(label,path.read_bytes(),file_name=name,mime=mime,key="research_"+name)
    else:
        st.info("فایل ارزیابی همراه این نصب موجود نیست.")

with export_tab:
    st.subheader("خروجی قابل استفاده در پژوهش")
    csv_download("دریافت شواهد جفت‌های انتخابی",selected,"tyrosar_selected_evidence.csv","download_evidence")
    csv_download("دریافت خلاصهٔ تبدیل‌های انتخابی",summarize_transformations(selected),"tyrosar_selected_transformations.csv","download_transforms")
    csv_download("دریافت رکوردهای نیازمند بررسی",records[records.exclusion_reason.ne("")],"tyrosar_records_to_review.csv","download_review")
    for name,label,mime in [("pilot_report_fa.html","دریافت گزارش تعاملی کامل تحلیل","text/html"),
                            ("manifest.json","دریافت مشخصات نسخه و ورودی‌ها","application/json"),
                            ("analysis.sqlite","دریافت پایگاه کامل نتایج","application/vnd.sqlite3")]:
        path=output/name
        if path.exists():st.download_button(label,path.read_bytes(),file_name=name,mime=mime,key="download_"+name)
    st.caption("گزارش کامل و پایگاه نتایج شامل تمام گونه‌ها و آزمون‌های همان اجرای تحلیل‌اند. CSVهای انتخابی از فیلترهای فعلی پیروی می‌کنند.")
