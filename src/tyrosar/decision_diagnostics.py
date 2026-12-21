"""Descriptive coverage and decision explanations; never changes scientific decisions.

These annotations use the frozen policy and already computed source summaries.
They are not probabilities, potency estimates, or a new selection procedure.
"""
from __future__ import annotations

from dataclasses import asdict
from html import escape
import json
import math

import pandas as pd

CATEGORY_LABELS = {
    "outside_scope": "خارج از دامنهٔ تغییر کوچک",
    "no_rule": "در دامنه؛ قاعدهٔ منطبق موجود نیست",
    "not_supported": "قاعده دارد؛ واجد شروط توصیه نیست",
    "supported": "واجد شروط پشتوانهٔ مطلوب",
    "input_issue": "ورودی نیاز به اصلاح دارد",
    "diagnostic_unavailable": "شرح دامنه نیاز به بررسی دارد",
}
STATE_LABELS = {"pass": "برقرار", "fail": "برقرار نیست", "not_assessed": "ارزیابی نشده", "unknown": "نامشخص"}
GATE_LABELS = {
    "usable_input": "ورودی معتبر، غیرتکراری و متفاوت از مرجع",
    "structural_scope": "تغییر ساختاری در دامنهٔ یک برش و اندازهٔ مجاز",
    "matching_rule": "قاعدهٔ منطبق در شواهد انتخاب‌شده",
    "independent_publications": "تعداد کافی مقالهٔ مستقل",
    "favorable_repetition": "تکرار جهت مطلوب در مقاله‌ها",
    "no_conflict": "نبود شواهد متعارض در مسیرهای منطبق",
    "local_similarity": "شباهت کافی به مولکول‌های مبدأ منبع",
    "local_repetition": "حمایت مطلوب تکرارشده در همسایه‌های محلی",
    "known_substrate": "سوبسترای مشخص برای شواهد",
    "substrate_selection": "رفع ابهام سوبسترا برای انتخاب",
}
DIAGNOSTIC_COLUMNS = ["diagnosis", "diagnosis_fa", "diagnosis_detail_fa", "next_action_fa",
                      "structurally_compatible", "has_matching_rule", "blocker_codes", "warning_fa", "checks_json"]


def _number(row, key):
    try:
        value = float(row.get(key))
        return value if math.isfinite(value) else None
    except (ValueError, TypeError):
        return None


def _flag(value):
    return value is True or str(value).lower() == "true"


def _text(value):
    return "" if value is None or str(value) == "nan" else str(value)


def _check(code, state, detail):
    return dict(code=code, label_fa=GATE_LABELS[code], state=state,
                state_fa=STATE_LABELS[state], detail_fa=detail)


def _comparison(code, value, minimum, detail):
    return _check(code, "unknown" if value is None else "pass" if value >= minimum else "fail", detail)


def _repeat(code, positive, total, policy):
    if positive is None or total is None:
        return _check(code, "unknown", "شمارش مقاله‌های این شرط در نتیجه موجود نیست.")
    fraction = positive / total if total else 0
    passed = positive >= policy.min_publications and fraction >= policy.min_direction_fraction
    return _check(code, "pass" if passed else "fail",
                  "%s از %s مقاله دارای اثر مطلوب بیش از %.2f واحد؛ حداقل %s مقاله و سهم %.0f٪ لازم است." %
                  (int(positive), int(total), policy.effect_threshold, policy.min_publications, 100 * policy.min_direction_fraction))


def describe_row(row: dict, manifest: dict, policy) -> dict:
    # Local import avoids a cycle: decisions imports enrich_result only on return.
    from .decisions import query_fragments

    status = _text(row.get("status"))
    excluded = status in {"invalid_smiles", "duplicate_structure", "unchanged_parent"}
    checks = [_check("usable_input", "fail" if excluded else "pass",
                     _text(row.get("reason_fa")) if excluded else "ورودی از کنترل اولیه عبور کرده است.")]
    compatible = None
    matched = bool(_text(row.get("suggestion_id"))) and (_number(row, "n_pair_observations") or 0) > 0
    detail = ""
    if excluded:
        category = "input_issue"
        detail = _text(row.get("reason_fa"))
        action = {"invalid_smiles": "SMILES، تعداد اجزا، عناصر و سقف اندازه را بررسی و ورودی را اصلاح کنید.",
                  "duplicate_structure": "از ردیف اصلی این ساختار استفاده کنید؛ ردیف تکراری شاهد تازه نیست.",
                  "unchanged_parent": "ساختار متفاوتی از مولکول مرجع وارد کنید."}[status]
        checks.append(_check("structural_scope", "not_assessed", "ابتدا ورودی اصلاح شود."))
    else:
        try:
            parent_constants = {f[0] for f in query_fragments(manifest["parent_smiles"], policy)}
            candidate_constants = {f[0] for f in query_fragments(row["candidate_smiles"], policy)}
            compatible = bool(parent_constants & candidate_constants)
        except (ValueError, RuntimeError):
            compatible = None
        if compatible is None or (matched and not compatible):
            category = "diagnostic_unavailable"
            detail = "شرح ساختاری این ردیف با اطمینان محاسبه نشد؛ نتیجهٔ علمی اصلی تغییر نکرده است."
            action = "ساختار و ردیابی تطبیق را بررسی کنید؛ این برچسب را نبودِ شاهد یا اثر نامطلوب تلقی نکنید."
            checks.append(_check("structural_scope", "unknown", detail))
        elif not compatible:
            category = "outside_scope"
            detail = "این دو ساختار با یک تغییر کوچک در تعریف فعلی تطبیق ندارند؛ این نتیجه دربارهٔ قدرت مهاری آن‌ها نیست."
            action = "یک تغییر موضعی‌تر پیشنهاد کنید یا این مقایسه را با روشی مناسبِ تغییر داربست بررسی کنید."
            checks.append(_check("structural_scope", "fail",
                                 "یک برش، حداکثر %s اتم سنگین در بخش متغیر و سهم حداکثر %.1f٪ در هر مولکول؛ استریوشیمی بخش ثابت حفظ می‌شود." %
                                 (policy.max_variable_heavies, 100 * policy.max_variable_ratio)))
        else:
            category = "supported" if _flag(row.get("decision_eligible")) else "not_supported" if matched else "no_rule"
            checks.append(_check("structural_scope", "pass", "بخش ثابت مشترک با قواعد اندازه و استریوشیمی فعلی یافت شد."))
            if not matched:
                detail = "تغییر در دامنه است، اما در داده و فیلتر فعلی قاعدهٔ منطبق برای آن موجود نیست. نبودِ قاعده به معنی بی‌اثر بودن نیست."
                action = "فیلترهای تارگت، گونه، آزمون و سوبسترا را بررسی کنید؛ برای همین خانواده، شواهد قابل ردیابی اضافه کنید."
            elif category == "supported":
                detail = "همهٔ شروط سیاست فعلی برای حمایت از جهت مطلوب برقرارند؛ فعالیت این نامزد از این برچسب پیش‌بینی نمی‌شود."
                action = "شواهد و امکان تهیهٔ ترکیب را بررسی کنید؛ تأیید اثرِ نامزدِ تازه به آزمایش مناسب نیاز دارد."
            else:
                detail = {"repeated_unfavorable": "اثر تکرارشده در منابع در جهت نامطلوب است؛ این حالت کمبود داده محسوب نمی‌شود.",
                          "conflicting": "در شواهد منطبق، جهت‌های اثر متعارض وجود دارد.",
                          "limited": "قاعده موجود است، اما تعداد مقالهٔ مستقل برای حمایت تکرارشده کافی نیست.",
                          "no_consistent_large_shift": "اثر مطلوبِ بزرگ با تکرار لازم در مقاله‌ها دیده نشده است.",
                          "repeated_favorable": "جهت مطلوب تکرار شده، اما شرط محلی یا شرط سوبسترا برای توصیه برقرار نیست."}.get(status, "یک یا چند شرط توصیه برقرار نیست؛ جزئیات شروط را بررسی کنید.")
                action = "شروط زیر را بررسی و کمبود مشخص را با منبع مرتبط برطرف کنید؛ این ردیف توصیهٔ بهبود فعالیت نیست."

    rule_assessable = compatible is True and not excluded and category != "diagnostic_unavailable"
    checks.append(_check("matching_rule", "pass" if matched and rule_assessable else "fail" if rule_assessable else "not_assessed",
                         "قاعده با داده و فیلترهای فعلی تطبیق یافت." if matched and rule_assessable else
                         "در دامنهٔ ساختاری هست، اما شاهد تغییر منطبق یافت نشد." if rule_assessable else
                         "برای این ردیف، نبود یا وجود قاعده به‌عنوان معیار توصیه ارزیابی نمی‌شود."))
    if matched and rule_assessable:
        n = _number(row, "n_publications")
        checks.extend([
            _comparison("independent_publications", n, policy.min_publications,
                        "%s مقالهٔ مستقل؛ حداقل %s لازم است." % (int(n) if n is not None else "نامشخص", policy.min_publications)),
            _repeat("favorable_repetition", _number(row, "n_favorable_publications"), n, policy),
            _check("no_conflict", "fail" if status == "conflicting" or _flag(row.get("alternative_path_conflict")) else "pass",
                   "وضعیت تعارض از همان نتیجهٔ علمی و همهٔ مسیرهای منطبق خوانده شده است."),
            _comparison("local_similarity", _number(row, "max_source_similarity"), policy.min_source_similarity,
                        "بیشترین شباهت مبدأ: %s؛ حداقل %.2f. شباهت، احتمال درستی توصیه نیست." %
                        ("%.3f" % _number(row, "max_source_similarity") if _number(row, "max_source_similarity") is not None else "نامشخص", policy.min_source_similarity)),
            _repeat("local_repetition", _number(row, "n_local_favorable_publications"), _number(row, "n_local_publications"), policy),
        ])
        known = _text(row.get("substrate")) not in {"", "unknown", "ambiguous_or_multiple"}
        multiple = (_number(row, "n_matching_strata") or 0) > 1 and manifest.get("substrate") is None
        checks.append(_check("known_substrate", "pass" if known else "fail", "سوبسترای این ردیف: " + (_text(row.get("substrate")) or "نامشخص")))
        checks.append(_check("substrate_selection", "fail" if multiple else "pass",
                             "چند سوبسترای منطبق وجود دارد؛ پیش از انتخاب، یک سوبسترا مشخص کنید." if multiple else "ابهام انتخاب بین چند سوبسترا برای این ردیف وجود ندارد."))
        if multiple:
            action = "در نوار کناری یک سوبسترا انتخاب کنید و ارزیابی را دوباره اجرا کنید."
        elif status == "repeated_unfavorable":
            action = "برای هدف افزایش فعالیت، تغییر دیگری بررسی کنید؛ اثرِ نامطلوب منبع را با فقدان شاهد اشتباه نگیرید."
        elif status == "conflicting":
            action = "تفاوت شرایط آزمایش و جهت اثر مقاله‌های منطبق را بررسی کنید؛ شواهد متعارض را با هم یک اثر قطعی تلقی نکنید."
    else:
        checks.extend(_check(code, "not_assessed", "بدون ورودیِ در دامنه و قاعدهٔ منطبق، این شرط ارزیابی نشده است.")
                      for code in GATE_LABELS if code not in {"usable_input", "structural_scope", "matching_rule"})

    warnings = []
    if (_number(row, "n_pairs_missing_uncertainty") or 0) > 0:
        warnings.append("برای همهٔ جفت‌های منبع خطای اندازه‌گیری موجود نیست؛ این هشدار در سیاست فعلی به‌تنهایی مانع انتخاب نیست.")
    if (_number(row, "n_threshold_sensitive_pairs") or 0) > 0:
        warnings.append("برخی شواهد نسبت به خطای اندازه‌گیری و حد اثر حساس‌اند؛ دامنهٔ SE فاصلهٔ اطمینان نیست.")
    if (_number(row, "n_direct_pair_observations") or 0) > 0:
        warnings.append("همین دو ساختار در منبع اندازه‌گیری شده‌اند؛ این مشاهده، اعتبارسنجی پیش‌بینی تازه نیست.")
    return dict(diagnosis=category, diagnosis_fa=CATEGORY_LABELS[category], diagnosis_detail_fa=detail,
                next_action_fa=action, structurally_compatible=compatible, has_matching_rule=matched,
                blocker_codes="|".join(g["code"] for g in checks if g["state"] == "fail"),
                warning_fa="؛ ".join(warnings), checks_json=json.dumps(checks, ensure_ascii=False))


def _annotate(frame, manifest, policy):
    out = frame.copy()
    if out.empty:
        for column in DIAGNOSTIC_COLUMNS:
            out[column] = pd.Series(dtype=object)
        return out
    descriptions = [describe_row(row, manifest, policy) for row in out.to_dict("records")]
    for column in DIAGNOSTIC_COLUMNS:
        out[column] = [row[column] for row in descriptions]
    return out


def enrich_result(result: dict, policy) -> dict:
    """Append descriptions only. Existing fields, rows, order and decisions are preserved."""
    result["suggestions"] = _annotate(result["suggestions"], result["manifest"], policy)
    is_panel = "panel" in result
    if is_panel:
        result["panel"] = _annotate(result["panel"], result["manifest"], policy)
    frame = result["panel"] if is_panel else result["suggestions"]
    counts = {name: int(frame.diagnosis.eq(name).sum()) for name in CATEGORY_LABELS}
    valid = len(frame) - counts["input_issue"]
    within = counts["no_rule"] + counts["not_supported"] + counts["supported"]
    matched = counts["not_supported"] + counts["supported"]
    counted = frame[~frame.diagnosis.eq("input_issue")] if is_panel else frame
    structure_ids = counted.candidate_structure_id.map(_text) if len(counted) else pd.Series(dtype=str)
    result["manifest"]["diagnostics"] = dict(
        schema_version="coverage-explanations-1.0", population="input_panel" if is_panel else "generated_matching_suggestions_only",
        row_unit="input_row" if is_panel else "suggestion_path_substrate", rows=len(frame),
        unique_candidate_structures=int(structure_ids[structure_ids.ne("")].nunique()),
        category_counts=counts, valid_unique_changed_rows=valid if is_panel else None,
        structurally_compatible_rows=within, matched_rows=matched, supported_rows=counts["supported"],
        within_scope_fraction=within / valid if is_panel and valid and not counts["diagnostic_unavailable"] else None,
        rule_coverage_within_scope=matched / within if is_panel and within else None,
        support_coverage_among_valid=counts["supported"] / valid if is_panel and valid else None,
        coverage_is_prediction_accuracy=False, source_policy=asdict(policy), selection_logic_changed=False,
        note_fa="پوشش، دقت پیش‌بینی نیست. نامزدهای نامعتبر، تکراری و بدون تغییر در مخرج پوششِ ورودی معتبر نیستند."
        if is_panel else "این خروجی فقط پیشنهادهای دارای تطبیق را نشان می‌دهد؛ از آن نمی‌توان پوشش کل فضای شیمیایی را محاسبه کرد.")
    return result


def checks_frame(row) -> pd.DataFrame:
    return pd.DataFrame(json.loads(row["checks_json"]))


def all_checks(result) -> pd.DataFrame:
    frame = result["panel"] if "panel" in result else result["suggestions"]
    rows = []
    for row in frame.to_dict("records"):
        identity = row.get("candidate_id") or row.get("suggestion_id")
        rows.extend(dict(candidate_id=identity, diagnosis=row["diagnosis"], **check)
                    for check in json.loads(row["checks_json"]))
    return pd.DataFrame(rows, columns=["candidate_id", "diagnosis", "code", "label_fa", "state", "state_fa", "detail_fa"])


def coverage_html(result) -> str:
    summary = result["manifest"].get("diagnostics")
    if not summary:
        return ""
    rows = [[CATEGORY_LABELS[key], value] for key, value in summary["category_counts"].items() if value]
    table = pd.DataFrame(rows, columns=["نتیجهٔ بررسی", "تعداد ردیف"]).to_html(index=False, escape=True)
    denominator = ""
    if summary["population"] == "input_panel":
        denominator = '<p>تمام ورودی‌ها: %s؛ ورودی معتبر و غیرتکراری: %s؛ در دامنه: %s از %s؛ قاعدهٔ منطبق: %s از %s موردِ درون دامنه؛ واجد شروط پشتوانه: %s از %s ورودی معتبر.</p>' % (
            summary["rows"], summary["valid_unique_changed_rows"], summary["structurally_compatible_rows"], summary["valid_unique_changed_rows"],
            summary["matched_rows"], summary["structurally_compatible_rows"], summary["supported_rows"], summary["valid_unique_changed_rows"])
    return '<div class="card"><h2>پوشش و علت نتیجه</h2>' + denominator + '<p>' + escape(summary["note_fa"]) + '</p>' + table + '</div>'


def checks_html(row) -> str:
    if "checks_json" not in row:
        return ""
    table = checks_frame(row)[["label_fa", "state_fa", "detail_fa"]].rename(columns={
        "label_fa": "شرط", "state_fa": "نتیجه", "detail_fa": "توضیح"}).to_html(index=False, escape=True)
    warning = '<p>نکتهٔ جدا از شروط انتخاب: ' + escape(row["warning_fa"]) + '</p>' if row.get("warning_fa") else ""
    return '<p>' + escape(row["diagnosis_detail_fa"]) + '</p><p>اقدام پیشنهادی: ' + escape(row["next_action_fa"]) + '</p>' + warning + '<details><summary>شروط این نتیجه</summary>' + table + '</details>'
