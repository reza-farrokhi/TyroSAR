"""Persian interface for the experimental design-support module."""
from __future__ import annotations

from dataclasses import asdict
import json
from pathlib import Path

import pandas as pd
import streamlit as st
import yaml

from .chemistry import molecule_svg, standardize
from . import __version__
from .decision_diagnostics import CATEGORY_LABELS, checks_frame, all_checks
from .decisions import (
    DecisionPolicy, EvidenceDesigner, STATUS_FA, assess_panel, choose_shortlist,
    decision_html, safe_csv,
)

DEFAULT_PARENT = "COc1ccc(/C=C/C(=O)O)cc1O"
SUBSTRATES = {"همه؛ نتایج جداگانه": None, "L-DOPA": "L-DOPA", "L-tyrosine": "L-tyrosine",
              "نامشخص": "unknown", "چندگانه یا مبهم": "ambiguous_or_multiple"}


def decision_substrate_selector(activities):
    options = SUBSTRATES.copy()
    for substrate in sorted(set(activities.substrate) - {"", "unknown", "ambiguous_or_multiple", "L-DOPA", "L-tyrosine"}):
        options[str(substrate)] = str(substrate)
    if st.session_state.get("decision_substrate") not in options:
        st.session_state.pop("decision_substrate", None)
    return options[st.selectbox("سوبسترای بخش پیشنهاد و انتخاب", list(options), key="decision_substrate")]


def _scope(output: Path, species: str, target: str, assay: str, substrate, policy: DecisionPolicy):
    return (str(output.resolve()), (output / "manifest.json").stat().st_mtime_ns,
            species, target, assay, substrate, json.dumps(asdict(policy), sort_keys=True), __version__)


def _designer(evidence, activities, species, target, assay, substrate, policy, audit):
    return EvidenceDesigner(evidence, activities, target, species, substrate=substrate,
                            assay_context=None if assay == "همهٔ آزمون‌ها" else assay,
                            policy=policy, source_audit=audit)


def _csv(label, frame, filename, key):
    st.download_button(label, safe_csv(frame), file_name=filename, mime="text/csv", key=key)


def _exports(result, prefix, shortlist=None):
    if "panel" in result:
        _csv("دریافت ارزیابی تمام ردیف‌ها", result["panel"], "candidate_assessment.csv", prefix + "_panel")
    if shortlist is not None:
        _csv("دریافت فهرست کوتاه", shortlist, "candidate_shortlist.csv", prefix + "_shortlist")
    _csv("دریافت پیشنهادها و پشتوانه", result["suggestions"], "design_suggestions.csv", prefix + "_suggestions")
    _csv("دریافت شواهد و منابع هر پیشنهاد", result["evidence"], "design_evidence.csv", prefix + "_evidence")
    _csv("دریافت شروط بررسی‌شده برای هر نامزد", all_checks(result), "candidate_decision_checks.csv", prefix + "_checks")
    st.download_button("دریافت خلاصهٔ پوشش و علت‌ها",
                       json.dumps(dict(software_version=__version__, **result["manifest"]["diagnostics"]), ensure_ascii=False, indent=2).encode(),
                       file_name="coverage_summary.json", mime="application/json", key=prefix + "_coverage")
    st.download_button("دریافت تنظیمات و ردیابی اجرا",
                       json.dumps(result["manifest"], ensure_ascii=False, indent=2).encode(),
                       file_name="decision_manifest.json", mime="application/json", key=prefix + "_manifest")
    cache_key = "_report_" + (json.dumps(shortlist.candidate_id.tolist()) if shortlist is not None else "suggestions")
    if cache_key not in result:
        result[cache_key] = decision_html(result, shortlist)
    st.download_button("دریافت گزارش فارسی مستقل", result[cache_key],
                       file_name="design_report_fa.html", mime="text/html", key=prefix + "_html")


def _coverage(result):
    summary = result["manifest"]["diagnostics"]
    if summary["population"] == "input_panel":
        valid = summary["valid_unique_changed_rows"]
        within = summary["structurally_compatible_rows"]
        matched = summary["matched_rows"]
        a, b, c, d = st.columns(4)
        a.metric("ورودی معتبر و غیرتکراری", "%s از %s" % (valid, summary["rows"]))
        b.metric("در دامنهٔ تغییر کوچک", "%s از %s" % (within, valid) if valid else "—")
        c.metric("دارای قاعده درون دامنه", "%s از %s" % (matched, within) if within else "—")
        d.metric("واجد شروط پشتوانهٔ مطلوب", "%s از %s" % (summary["supported_rows"], valid) if valid else "—")
        st.caption("مخرج هر شمارش کنار آن آمده است. " + summary["note_fa"])
    else:
        st.caption(summary["note_fa"])
    if summary["category_counts"]["diagnostic_unavailable"]:
        st.warning("برای بعضی ردیف‌ها شرح دامنه کامل نشد؛ نتیجهٔ علمی اصلی حفظ شده و علت‌ها نیاز به بازبینی دارند.")


def _diagnostic_filter(frame, prefix):
    present = [k for k in CATEGORY_LABELS if frame.diagnosis.eq(k).any()]
    options = ["all"] + present
    key = prefix + "_diagnosis_filter"
    if st.session_state.get(key) not in options:
        st.session_state.pop(key, None)
    selected = st.selectbox("نمایش بر اساس علت نتیجه", options,
                            format_func=lambda k: "همهٔ ردیف‌ها" if k == "all" else CATEGORY_LABELS[k] + " · " + str(int(frame.diagnosis.eq(k).sum())),
                            key=key)
    st.caption("فیلتر بالا فقط نمایش جدول را تغییر می‌دهد؛ شمارش‌های کل و فایل‌های خروجی همچنان تمام ردیف‌ها را شامل می‌شوند.")
    return frame if selected == "all" else frame[frame.diagnosis.eq(selected)]


def _check_details(row):
    st.write(row.diagnosis_detail_fa)
    st.write("اقدام بعدی: " + row.next_action_fa)
    if row.warning_fa:
        st.caption("نکتهٔ جدا از شروط انتخاب: " + row.warning_fa)
    with st.expander("کدام شروط برقرارند؟", expanded=True):
        st.dataframe(checks_frame(row)[["label_fa", "state_fa", "detail_fa"]].rename(columns={
            "label_fa": "شرط", "state_fa": "نتیجه", "detail_fa": "توضیح"}), hide_index=True, width="stretch")


def render_decision_tabs(design_tab, panel_tab, *, root, output, evidence, activities,
                         species, target, assay, substrate, source_audit):
    policy = DecisionPolicy(**yaml.safe_load((root / "configs/decision_support_v0_3.yaml").read_text()))
    scope = _scope(output, species, target, assay, substrate, policy)
    # Source checks belong to the frozen reference corpus, never to an uploaded file.
    audit = source_audit if output.resolve() == (root / "results/pilot_v1").resolve() else None
    with design_tab:
        st.subheader("پیشنهاد تغییر ساختاری همراه با شواهد")
        st.caption("فیلترهای تارگت، گونه، آزمون و سوبسترای نوار کناری اعمال می‌شوند. در حالت «همه»، نتیجهٔ سوبستراهای متفاوت جدا گزارش می‌شود.")
        st.info("این بخش فرضیهٔ طراحی می‌سازد. عددهای تغییر فعالیت مربوط به جفت‌های اندازه‌گیری‌شدهٔ منبع هستند؛ فعالیت مولکول پیشنهادی را پیش‌بینی نمی‌کنند.")
        parent = st.text_input("SMILES مولکول مرجع برای طراحی", value=DEFAULT_PARENT, key="design_parent")

        def load_rl10():
            ref = json.loads((root / "data/examples/rl10_reference.json").read_text())
            st.session_state["design_parent"] = ref["canonical_smiles"]
            st.session_state.pop("design_result", None)

        if (root/"data/examples/rl10_reference.json").exists():
            st.button("بررسی پوشش RL10", key="design_rl10", on_click=load_rl10)
        if st.button("ساخت پیشنهادهای مستند", key="generate_design"):
            st.session_state.pop("design_result", None)
            try:
                with st.spinner("تطبیق تغییرها با محیط اتصال و شواهد منبع…"):
                    result = _designer(evidence, activities, species, target, assay, substrate, policy, audit).generate(parent)
                st.session_state["design_result"] = dict(scope=scope, parent_input=parent, result=result)
            except (ValueError, RuntimeError, KeyError) as error:
                st.error(str(error))
        stored = st.session_state.get("design_result")
        if stored and stored["scope"] == scope and stored["parent_input"] == parent:
            result = stored["result"]
            frame, manifest = result["suggestions"], result["manifest"]
            a, b, c = st.columns(3)
            a.metric("ساختار پیشنهادی یکتا", manifest["generated_unique_structures"])
            b.metric("پیشنهاد × مسیر × سوبسترا", len(frame))
            c.metric("ردیف واجد شروط پشتوانه", manifest["decision_eligible_rows"])
            _coverage(result)
            if not manifest["decision_eligible_rows"]:
                st.warning("پیشنهادی واجد همهٔ شروطِ پشتوانهٔ مطلوب تکرارشده نیست. موارد زیر برای بررسی فرضیه و کمبود شواهد نمایش داده می‌شوند.")
            if manifest["output_truncated"]:
                st.caption("نمایش به %s ردیف محدود شده است؛ تعداد پیش از محدودیت: %s." % (policy.max_candidates, manifest["generated_suggestion_rows_before_cap"]))
            if frame.empty:
                st.info("در داده و فیلتر فعلی، تغییر دارای شاهد محلی منطبق پیدا نشد. نبود پیشنهاد به معنی خارج از دامنه یا بی‌اثر بودن مولکول مرجع نیست؛ اگر نامزد مشخص دارید، آن را در تب انتخاب مولکول‌ها بررسی کنید.")
            else:
                display = _diagnostic_filter(frame, "design")
                view = display[["candidate_smiles", "transformation", "substrate", "diagnosis_fa", "status_fa", "n_publications",
                              "n_local_publications", "max_source_similarity", "decision_eligible"]].rename(columns={
                    "candidate_smiles": "ساختار پیشنهادی", "transformation": "تغییر", "substrate": "سوبسترا",
                    "status_fa": "وضعیت شواهد", "n_publications": "مقاله‌های مستقل",
                    "n_local_publications": "مقاله‌های دارای همسایهٔ محلی", "max_source_similarity": "بیشترین شباهت به مبدأ شواهد",
                    "decision_eligible": "واجد شروط پشتوانه", "diagnosis_fa": "نتیجهٔ بررسی"})
                st.dataframe(view, hide_index=True, width="stretch")
                lookup = display.set_index("suggestion_id")
                # Dataset/parent/filter changes can invalidate a previous selector value.
                if st.session_state.get("design_chosen") not in lookup.index:
                    st.session_state.pop("design_chosen", None)
                chosen = st.selectbox("بررسی جزئیات پیشنهاد", list(lookup.index),
                    format_func=lambda k: lookup.loc[k, "transformation"] + " · " + lookup.loc[k, "substrate"] + " · " + k[-6:],
                    key="design_chosen")
                row = lookup.loc[chosen]
                left, right = st.columns(2)
                with left:
                    st.caption("مولکول مرجع")
                    st.markdown(molecule_svg(manifest["parent_smiles"], row.query_constant), unsafe_allow_html=True)
                with right:
                    st.caption("ساختار پیشنهادی؛ اتم‌های تغییرکرده برجسته‌اند")
                    st.markdown(molecule_svg(row.candidate_smiles, row.query_constant), unsafe_allow_html=True)
                _check_details(row)
                st.write("تغییر مشاهده‌شده در منابع: میانهٔ مقاله‌ها %.3f؛ کمینه %.3f؛ بیشینه %.3f واحد pIC50." % (
                    row.observed_publication_median_delta, row.observed_min_delta, row.observed_max_delta))
                st.caption("ابتدا میانهٔ شواهد هر مقاله و سپس میانهٔ مقاله‌ها محاسبه می‌شود. مقایسهٔ اولیهٔ هر جفت درون آزمون است؛ یکسان‌بودن سوبسترا به معنی یکسان‌بودن همهٔ شرایط نیست.")
                st.caption("تطبیق جدول اصلی: %s شاهد؛ SE گزارش‌شده: %s شاهد؛ خطای گزارش‌نشده: %s شاهد. دامنهٔ SE، فاصلهٔ اطمینان نیست." % (
                    row.n_primary_checked_pairs, row.n_pairs_with_reported_SE, row.n_pairs_missing_uncertainty))
                if row.n_direct_pair_observations:
                    st.caption("این تغییر دقیق برای همین دو مولکول در دادهٔ منبع اندازه‌گیری شده است؛ مشاهدهٔ قبلی، اعتبارسنجی پیش‌بینی تازه محسوب نمی‌شود.")
                sources = result["evidence"][result["evidence"].suggestion_id.eq(chosen)]
                columns = ["publication_doi", "assay_context_id", "substrate", "oriented_delta_pIC50",
                           "smiles_a", "smiles_b", "IC50_nM_a", "IC50_nM_b", "orientation",
                           "primary_table_checked", "reported_SE_available", "reference_url"]
                st.dataframe(sources[[c for c in columns if c in sources]], hide_index=True, width="stretch")
                if st.button("انتقال این پیشنهادها به بخش انتخاب مولکول", key="design_to_panel"):
                    pool = frame.drop_duplicates("candidate_structure_id").copy()
                    pool["candidate_id"] = ["design_%03d" % (i + 1) for i in range(len(pool))]
                    pool = pool.head(policy.max_panel_rows)
                    st.session_state["panel_parent"] = parent
                    st.session_state["panel_csv"] = pool.rename(columns={"candidate_smiles": "SMILES"})[["candidate_id", "SMILES"]].to_csv(index=False)
                    st.session_state["panel_upload_revision"] = st.session_state.get("panel_upload_revision", 0) + 1
                    st.session_state.pop("panel_result", None)
                    st.success("فهرست به تب «انتخاب مولکول‌ها» منتقل شد؛ ارزیابی فهرست را اجرا کنید.")
            with st.expander("دریافت گزارش و دادهٔ طراحی"):
                _exports(result, "design_export")
        elif stored:
            st.caption("ورودی یا فیلترها تغییر کرده‌اند؛ برای نمایش نتیجهٔ مرتبط، دوباره اجرا کنید.")
        st.caption("ساختار تولیدشده از نظر اتصال و بازسازی دقیق کنترل می‌شود؛ قابلیت سنتز، پایداری، سمیت یا امکان تهیهٔ آن در این بخش تأیید نمی‌شود.")

    with panel_tab:
        st.subheader("انتخاب فهرست کوتاه از مولکول‌های شما")
        st.write("مولکول مرجع و CSV مشتق‌های طراحی‌شده را وارد کنید. ستون SMILES لازم است؛ candidate_id اختیاری و در صورت وجود باید یکتا باشد.")
        example_path = root / "data/examples/design_panel_example.csv"

        def load_example():
            st.session_state["panel_parent"] = DEFAULT_PARENT
            st.session_state["panel_csv"] = example_path.read_text()
            st.session_state["panel_upload_revision"] = st.session_state.get("panel_upload_revision", 0) + 1
            st.session_state.pop("panel_result", None)

        st.button("بارگذاری نمونهٔ ساختارهای طراحی‌شده", key="panel_example", on_click=load_example)
        st.caption("نمونه صرفاً نمایش ورودی ساختاری است؛ برای این مشتق‌ها مقدار فعالیت تازه‌ای ساخته نشده است.")
        def load_coverage_example():
            reference = json.loads((root / "data/examples/coverage_panel_reference.json").read_text())
            st.session_state.pop("active_output", None)
            for key in ["chosen_pair", "neighbor"]:
                st.session_state.pop(key, None)
            st.session_state.update(species=reference["target_species"], target=reference["target_id"],
                                    assay="همهٔ آزمون‌ها", decision_substrate=reference["substrate"],
                                    panel_parent=reference["parent_smiles"],
                                    panel_csv=(root / "data/examples/coverage_panel_example.csv").read_text())
            st.session_state["panel_upload_revision"] = st.session_state.get("panel_upload_revision", 0) + 1
            st.session_state.pop("panel_result", None)
            st.session_state.pop("design_result", None)

        if (root/"results/pilot_v1/summary.json").exists():
            with st.expander("نمونهٔ آماده برای شناخت علت ندادن توصیه"):
                st.caption("این دکمه دادهٔ مرجع تیروزیناز قارچی و فیلتر L-DOPA را بارگذاری می‌کند. نمونه برای نمایش تفاوت علت‌ها انتخاب شده است؛ ارزیابی تازهٔ عملکرد نیست و مقدار فعالیت در فایل ورودی ندارد.")
                st.button("بارگذاری نمونهٔ تفکیک علت‌ها", key="panel_coverage_example", on_click=load_coverage_example)
                _csv("دریافت CSV این نمونه", pd.read_csv(root / "data/examples/coverage_panel_example.csv"),
                     "coverage_panel_example.csv", "coverage_example_csv")
        parent = st.text_input("SMILES مولکول مرجع فهرست", value=DEFAULT_PARENT, key="panel_parent")
        upload_revision = st.session_state.get("panel_upload_revision", 0)
        upload_key = "candidate_panel_upload" if not upload_revision else "candidate_panel_upload_%s" % upload_revision
        uploaded = st.file_uploader("CSV مولکول‌های پیشنهادی ـ حداکثر ۱۰۰ ردیف", type=["csv"], key=upload_key)
        csv_text = st.text_area("یا CSV را اینجا بچسبانید", value=example_path.read_text(), height=180, key="panel_csv")
        if uploaded is not None:
            try:
                effective_text = uploaded.getvalue().decode("utf-8-sig")
            except UnicodeDecodeError:
                effective_text = ""
                st.error("فایل باید با کدگذاری UTF-8 ذخیره شده باشد.")
            st.caption("فایل بارگذاری‌شده بر متن کادر اولویت دارد.")
        else:
            effective_text = csv_text
        mode_label = st.radio("هدف انتخاب", ["پشتوانهٔ مطلوب تکرارشده", "بررسی تناقض و کمبود شواهد"], key="panel_mode")
        mode = "support" if mode_label == "پشتوانهٔ مطلوب تکرارشده" else "explore"
        budget = int(st.number_input("حداکثر تعداد مولکول برای فهرست کوتاه", min_value=1, max_value=20, value=5, step=1, key="panel_budget"))
        if mode == "explore":
            st.caption("انتخاب اکتشافی ابتدا تناقض و سپس کمبود شواهد را بررسی می‌کند؛ این روش ارزش اطلاعاتی آزمایش یا افزایش فعالیت را تضمین نمی‌کند.")
        if st.button("ارزیابی و انتخاب فهرست", key="assess_candidate_panel"):
            st.session_state.pop("panel_result", None)
            try:
                with st.spinner("بررسی تغییرها، پشتوانه و تنوع ساختاری…"):
                    designer = _designer(evidence, activities, species, target, assay, substrate, policy, audit)
                    result = assess_panel(designer, parent, effective_text)
                    shortlist = choose_shortlist(result["panel"], budget, mode)
                    result["manifest"]["shortlist"] = dict(mode=mode, budget=budget, selected=len(shortlist),
                        selection_method="prespecified_evidence_tiers_then_greedy_sparse_count_Morgan_diversity",
                        selected_candidate_ids=shortlist.candidate_id.tolist() if len(shortlist) else [])
                st.session_state["panel_result"] = dict(scope=scope, parent=parent, text=effective_text,
                                                        mode=mode, budget=budget, result=result, shortlist=shortlist)
            except (ValueError, RuntimeError, KeyError) as error:
                st.error(str(error))
        stored = st.session_state.get("panel_result")
        if stored and all([stored["scope"] == scope, stored["parent"] == parent, stored["text"] == effective_text,
                           stored["mode"] == mode, stored["budget"] == budget]):
            result, shortlist = stored["result"], stored["shortlist"]
            _coverage(result)
            display = _diagnostic_filter(result["panel"], "panel")
            st.dataframe(display[["candidate_id", "candidate_smiles", "diagnosis_fa", "status_fa", "substrate",
                "n_publications", "decision_eligible", "next_action_fa", "duplicate_of"]].rename(columns={
                    "candidate_id": "نام مولکول", "candidate_smiles": "ساختار", "diagnosis_fa": "نتیجهٔ بررسی",
                    "status_fa": "وضعیت شواهد", "substrate": "سوبسترا", "n_publications": "مقاله‌های مستقل",
                    "decision_eligible": "واجد شروط پشتوانه", "next_action_fa": "اقدام بعدی", "duplicate_of": "تکرار ردیف"}), hide_index=True, width="stretch")
            lookup = display.set_index("candidate_id")
            if st.session_state.get("panel_diagnostic_candidate") not in lookup.index:
                st.session_state.pop("panel_diagnostic_candidate", None)
            chosen = st.selectbox("بررسی علت نتیجهٔ یک نامزد", list(lookup.index), key="panel_diagnostic_candidate")
            row = lookup.loc[chosen]
            _check_details(row)
            if mode == "support" and row.decision_eligible and chosen not in set(shortlist.candidate_id):
                st.info("این نامزد واجد شروط پشتوانه است؛ با ظرفیت فعلی و انتخاب بر اساس تنوع، در فهرست کوتاه قرار نگرفت.")
            if len(shortlist):
                st.success("%s مولکول از حداکثر %s مورد انتخاب شد." % (len(shortlist), budget))
                st.dataframe(shortlist[["selection_order", "candidate_id", "candidate_smiles", "status_fa", "selection_reason_fa"]],
                             hide_index=True, width="stretch")
            else:
                st.warning("با این هدف و فیلترها، مورد واجد شرایطی برای فهرست کوتاه پیدا نشد. برنامه جای خالی را با موارد بدون پشتوانه پُر نمی‌کند.")
            if substrate is None:
                st.caption("در موارد دارای چند سوبسترا، یک سوبسترا از نوار کناری انتخاب کنید؛ جدول عددی زیرگروه‌ها در گزارش و فایل شواهد حفظ می‌شود.")
            with st.expander("دریافت گزارش ارزیابی و انتخاب"):
                _exports(result, "panel_export", shortlist)
        elif stored:
            st.caption("ورودی، هدف انتخاب یا فیلترها تغییر کرده‌اند؛ دوباره ارزیابی کنید.")
        st.caption("ساختارهای تکراری، نامعتبر و مولکول بدون تغییر وارد فهرست کوتاه نمی‌شوند. تنوع با اثرانگشت شمارشی سنجیده می‌شود؛ شباهت برابر یک معیار هویت ساختاری نیست.")
