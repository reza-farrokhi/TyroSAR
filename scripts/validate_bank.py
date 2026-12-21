"""Reproduce the Stage 5 comparison using only files bundled with this release."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from tyrosar.data_bank import assess_reference, verified, compare, read_csv
from tyrosar.project_store import ProjectStore

ROOT = Path(__file__).resolve().parents[1]


def main():
    report = ROOT / "validation" / "workbench_stage5"
    report.mkdir(exist_ok=True)
    summary = {}
    with TemporaryDirectory() as tmp:
        project = ProjectStore.create(tmp, "کنترل بانک")
        ids = {}
        for src in ["all", "ChEMBL", "BindingDB"]:
            ids[src] = assess_reference(project, ROOT, src)
            output = verified(project, ids[src])
            qc = json.loads((output/"quality.json").read_text(encoding="utf-8"))
            summary[src] = {k: qc[k] for k in ["input_sha256", "input_rows", "structures",
                           "eligible_structures", "observations", "duplicates", "excluded", "unknown_source"]}
            if src == "all":
                audit = read_csv(output/"row_audit.csv")
                baseline = read_csv(ROOT/"results/pilot_v1/records.csv")
                assert audit.original_record_id.tolist() == baseline.assay_row_id.tolist()
                assert audit.exclusion_reason.tolist() == baseline.exclusion_reason.tolist()
                acts = read_csv(output/"observations.csv")
                prior = read_csv(ROOT/"results/pilot_v1/activities.csv")
                assert set(acts.activity_id) == set(prior.activity_id)
                assert all(abs(float(a)-float(b))<1e-10 for a,b in zip(
                    acts.sort_values("activity_id").pIC50, prior.sort_values("activity_id").pIC50))
                summary[src]["prior_record_decisions_match"] = True
                summary[src]["prior_activity_ids_and_values_match"] = True
                audit.groupby(["status","reason"]).size().rename("rows").to_csv(report/"reasons.csv")
                (report/"domains.csv").write_bytes((output/"domains.csv").read_bytes())
        assert summary["all"]["input_rows"] == sum(summary[x]["input_rows"] for x in ["ChEMBL","BindingDB"])
        rid = compare(project, ids["ChEMBL"], ids["BindingDB"])
        output = verified(project, rid, "dataset_overlap")
        comp = json.loads((output/"overlap.json").read_text(encoding="utf-8"))
        summary["ChEMBL_vs_BindingDB"] = comp["counts"]
        summary["policy"] = comp["policy"]
        summary["external_validation"] = False
        for filename in ["matches.csv", "domains.csv"]:
            (report/("source_"+filename)).write_bytes((output/filename).read_bytes())
        (report/"reference_check.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
        print(json.dumps(summary,indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()

