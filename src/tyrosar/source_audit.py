"""Traceable primary-table checks, kept separate from frozen analysis inputs."""
from __future__ import annotations

import json
import math
from hashlib import sha256
from pathlib import Path

import pandas as pd


def activity_gap_envelope(mean_a, mean_b, se_a=None, se_b=None, threshold=100.0):
    """Sensitivity to mean +/- one reported SE, explicitly NOT a confidence interval.

    Missing SE is not interpreted as zero. An SE-based sensitivity range cannot
    establish a probability or a confidence level for the true activity ratio.
    """
    values = [float(mean_a), float(mean_b), float(threshold)]
    if any(not math.isfinite(v) or v <= 0 for v in values) or threshold < 1:
        raise ValueError("Means must be finite and positive; threshold must be >= 1")
    if se_a is None or se_b is None:
        return None
    errors = [float(se_a), float(se_b)]
    if any(not math.isfinite(v) or v < 0 for v in errors):
        raise ValueError("Reported SE must be finite and nonnegative")
    a_lo, a_hi = mean_a - se_a, mean_a + se_a
    b_lo, b_hi = mean_b - se_b, mean_b + se_b
    if min(a_lo, b_lo) <= 0:
        raise ValueError("A mean +/- SE endpoint is nonpositive; ratio is undefined")
    lower = max(a_lo / b_hi, b_lo / a_hi, 1.0)
    upper = max(a_hi / b_lo, b_hi / a_lo)
    status = "stable_high" if lower >= threshold else (
        "below_threshold" if upper < threshold else "threshold_sensitive")
    return {"mean_fold_difference": max(mean_a / mean_b, mean_b / mean_a),
            "fold_lower_sensitivity": lower, "fold_upper_sensitivity": upper,
            "threshold_fold": threshold, "threshold_status": status,
            "basis": "mean_plus_minus_one_reported_SE", "is_confidence_interval": False}


def build_source_audit(evidence_path: Path, curation_path: Path, output: Path):
    evidence = pd.read_csv(evidence_path).set_index("evidence_id")
    curation = json.loads(curation_path.read_text())
    if sha256(evidence_path.read_bytes()).hexdigest() != curation["frozen_evidence_sha256"]:
        raise ValueError("Curation applies only to the recorded frozen evidence snapshot")
    rows = []
    for entry in curation["cases"]:
        record = dict(entry)
        source = evidence.loc[entry["evidence_id"]]
        if source.publication_doi != entry["publication_doi"]:
            raise ValueError("Curation DOI does not match the frozen evidence")
        for partner in ("a", "b"):
            if source[f"source_compounds_{partner}"] != entry[f"compound_id_{partner}"]:
                raise ValueError("Curation compound mapping does not match")
            if entry["verification_status"] == "verified_table_and_structure_mapping":
                nm = float(entry[f"original_IC50_uM_{partner}"]) * 1000
                if not math.isclose(nm, source[f"IC50_nM_{partner}"], rel_tol=1e-10):
                    raise ValueError("Primary-table IC50 differs from the frozen evidence")
        record["snapshot_fold_difference"] = float(source.fold_difference)
        record["snapshot_substrate"] = source.substrate
        record["assay_context_id"] = source.assay_context_id
        sensitivity = None
        if entry["verification_status"] == "verified_table_and_structure_mapping":
            sensitivity = activity_gap_envelope(
                entry["original_IC50_uM_a"], entry["original_IC50_uM_b"],
                entry.get("reported_SE_uM_a"), entry.get("reported_SE_uM_b"))
        record["uncertainty_evidence"] = "reported_SE_both_partners" if sensitivity else "not_available_both_partners"
        if sensitivity:
            record.update(sensitivity)
        rows.append(record)
    output.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(output / "source_table_checks.csv", index=False)
    result = {"curation_version": curation["curation_version"], "cases": rows,
              "verified_cases": sum(r["verification_status"] == "verified_table_and_structure_mapping" for r in rows),
              "pending_cases": sum(r["verification_status"] != "verified_table_and_structure_mapping" for r in rows),
              "whole_dataset_verified": False, "frozen_model_inputs_modified": False,
              "sensitivity_range_is_confidence_interval": False}
    (output / "source_table_checks.json").write_text(json.dumps(result, ensure_ascii=False, indent=2))
    return result
