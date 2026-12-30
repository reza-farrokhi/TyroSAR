"""Reproduce reference-corpus functional checks; NOT a predictive efficacy benchmark."""
from dataclasses import asdict
from hashlib import sha256
import json
from pathlib import Path

import pandas as pd
import yaml

from tyrosar.decisions import (
    DecisionPolicy, EvidenceDesigner, assess_panel, choose_shortlist, decision_html, safe_csv,
)

ROOT = Path(__file__).resolve().parents[1]


def main():
    output = ROOT / "results/decision_support_v0_3"
    output.mkdir(parents=True, exist_ok=True)
    epath, apath = [ROOT / "results/pilot_v1" / name for name in ("pair_evidence.csv", "activities.csv")]
    evidence = pd.read_csv(epath).fillna("")
    activities = pd.read_csv(apath).fillna("")
    source_path = ROOT / "results/stage2/source_audit/source_table_checks.json"
    audit = json.loads(source_path.read_text())
    policy = DecisionPolicy(**yaml.safe_load((ROOT / "configs/decision_support_v0_3.yaml").read_text()))
    designer = EvidenceDesigner(evidence, activities, "ChEMBL:CHEMBL3318", "Agaricus bisporus",
                                policy=policy, source_audit=audit)
    parent = "COc1ccc(/C=C/C(=O)O)cc1O"
    result = designer.generate(parent)
    result["suggestions"].to_csv(output / "example_suggestions.csv", index=False)
    result["evidence"].to_csv(output / "example_evidence.csv", index=False)
    (output / "example_design_manifest.json").write_text(json.dumps(result["manifest"], ensure_ascii=False, indent=2))
    (output / "example_design_report_fa.html").write_bytes(decision_html(result))
    panel = assess_panel(designer, parent, (ROOT / "data/examples/design_panel_example.csv").read_text())
    panel["panel"].to_csv(output / "example_panel_assessment.csv", index=False)
    support, explore = [choose_shortlist(panel["panel"], 5, mode) for mode in ("support", "explore")]
    (output / "example_shortlist_support.csv").write_bytes(safe_csv(support))
    (output / "example_shortlist_explore.csv").write_bytes(safe_csv(explore))
    (output / "example_panel_report_fa.html").write_bytes(decision_html(panel, explore))
    rl10 = json.loads((ROOT / "data/examples/rl10_reference.json").read_text())["canonical_smiles"]
    rl_result = designer.generate(rl10)
    (output / "rl10_design_manifest.json").write_text(json.dumps(rl_result["manifest"], ensure_ascii=False, indent=2))
    report = dict(
        scope="Functional checks on the existing corpus; not an untouched external test.",
        policy=asdict(policy),
        frozen_input_sha256={str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest() for p in (epath, apath, source_path)},
        example_unique_suggestions=result["manifest"]["generated_unique_structures"],
        example_suggestion_rows=len(result["suggestions"]),
        example_eligible_rows=result["manifest"]["decision_eligible_rows"],
        panel_rows=len(panel["panel"]), support_shortlist_size=len(support), exploration_shortlist_size=len(explore),
        rl10_suggestion_rows=len(rl_result["suggestions"]),
        rl10_eligible_rows=rl_result["manifest"]["decision_eligible_rows"],
        no_potency_prediction_claimed=True, efficacy_demonstrated=False,
        legacy_model_refitted=False, prospective_experiment_performed=False,
    )
    assert report["rl10_eligible_rows"] == 0, "RL10 must not gain an unsupported favorable claim"
    assert len(support) <= 5 and len(explore) <= 5
    assert all(set(frame.suggestion_id) <= set(panel["suggestions"].suggestion_id)
               for frame in (support, explore) if len(frame))
    (ROOT / "validation/decision_support_v0_3_checks.json").write_text(json.dumps(report, ensure_ascii=False, indent=2))
    print(json.dumps(report, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
