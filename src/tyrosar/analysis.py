from __future__ import annotations

from datetime import datetime, timezone
from hashlib import sha256
from itertools import combinations
import importlib.metadata
import json
from pathlib import Path
import shutil
import sqlite3

import numpy as np
import pandas as pd
import yaml

from . import __version__
from .chemistry import similarity, stable_id
from .pairs import (STRUCTURAL_COLUMNS, attach_evidence, extract_mmp,
                    summarize_transformations)
from .records import prepare_records, read_csv


def fingerprint_candidates(activities: pd.DataFrame, config: dict) -> pd.DataFrame:
    rows = {}
    fp = config["fingerprint"]
    if activities.empty:
        return pd.DataFrame(columns=STRUCTURAL_COLUMNS)
    for _, group in activities.groupby(["target_id", "target_species", "assay_context_id", "assay_format"], sort=True):
        group = group.sort_values("structure_id")
        for a, b in combinations(group.to_dict("records"), 2):
            ida, idb = a["structure_id"], b["structure_id"]
            pair_id = stable_id("|".join(sorted([ida, idb])), "pair_")
            if pair_id in rows:
                continue
            rows[pair_id] = {"pair_id": pair_id, "structure_id_a": ida, "structure_id_b": idb,
                            "smiles_a": a["smiles_standardized"], "smiles_b": b["smiles_standardized"],
                            "tanimoto": similarity(a["smiles_standardized"], b["smiles_standardized"],
                                                   fp["radius"], fp["bits"], fp["include_chirality"])}
    return pd.DataFrame(list(rows.values())).reindex(columns=STRUCTURAL_COLUMNS)


def sensitivity_table(mmp_evidence: pd.DataFrame, fp_evidence: pd.DataFrame, config: dict) -> pd.DataFrame:
    rows = []
    species_list = sorted(set(mmp_evidence.target_species) | set(fp_evidence.target_species))
    for species in species_list:
        for threshold in config["cliff"]["sensitivity_delta_pic50"]:
            mmp = mmp_evidence[mmp_evidence.target_species.eq(species)]
            rows.append({"target_species": species, "method": "MMP", "tanimoto_min": "not_required",
                         "delta_pic50_min": threshold, "eligible_pair_observations": len(mmp),
                         "cliff_observations": int(mmp.abs_delta_pIC50.ge(threshold - 1e-12).sum()),
                         "unique_cliff_pairs": mmp[mmp.abs_delta_pIC50.ge(threshold - 1e-12)].pair_id.nunique()})
            for sim in config["cliff"]["sensitivity_tanimoto"]:
                for method, evidence in [("Morgan", fp_evidence), ("MMP_and_Morgan", mmp_evidence)]:
                    group = evidence[evidence.target_species.eq(species) & evidence.tanimoto.ge(sim)]
                    cliffs = group[group.abs_delta_pIC50.ge(threshold - 1e-12)]
                    rows.append({"target_species": species, "method": method, "tanimoto_min": sim,
                                 "delta_pic50_min": threshold, "eligible_pair_observations": len(group),
                                 "cliff_observations": len(cliffs), "unique_cliff_pairs": cliffs.pair_id.nunique()})
    result = pd.DataFrame(rows, columns=["target_species", "method", "tanimoto_min", "delta_pic50_min",
                                        "eligible_pair_observations", "cliff_observations", "unique_cliff_pairs"])
    result["cliff_fraction"] = result.cliff_observations / result.eligible_pair_observations.replace(0, np.nan)
    return result


def pooling_audit(pairs: pd.DataFrame, activities: pd.DataFrame, evidence: pd.DataFrame, threshold: float) -> pd.DataFrame:
    columns = ["pair_id", "target_id", "target_species", "n_assays_a", "n_assays_b", "n_shared_assays",
               "naive_pooled_delta", "naive_pooled_cliff", "strict_min_delta", "strict_max_delta",
               "strict_any_cliff", "interpretation"]
    rows = []
    if activities.empty:
        return pd.DataFrame(columns=columns)
    for (target, species), subset in activities.groupby(["target_id", "target_species"], sort=True):
        by_id = {k: group for k, group in subset.groupby("structure_id", sort=True)}
        observed = evidence[evidence.target_id.eq(target) & evidence.target_species.eq(species)]
        observed = {key: g for key, g in observed.groupby("pair_id", sort=True)}
        for pair in pairs.to_dict("records"):
            a, b = by_id.get(pair["structure_id_a"]), by_id.get(pair["structure_id_b"])
            if a is None or b is None:
                continue
            naive = float(b.pIC50.median() - a.pIC50.median())
            strict = observed.get(pair["pair_id"])
            shared = len(set(a.assay_context_id) & set(b.assay_context_id))
            rows.append({"pair_id": pair["pair_id"], "target_id": target, "target_species": species,
                         "n_assays_a": len(a), "n_assays_b": len(b), "n_shared_assays": shared,
                         "naive_pooled_delta": naive, "naive_pooled_cliff": abs(naive) >= threshold - 1e-12,
                         "strict_min_delta": float(strict.delta_pIC50.min()) if strict is not None else np.nan,
                         "strict_max_delta": float(strict.delta_pIC50.max()) if strict is not None else np.nan,
                         "strict_any_cliff": bool(strict.is_cliff.any()) if strict is not None else False,
                         "interpretation": "shared_assay_evidence_available" if shared else "not_comparable_no_shared_assay"})
    return pd.DataFrame(rows, columns=columns)


def external_publication_check(evidence: pd.DataFrame, activities: pd.DataFrame | None = None) -> pd.DataFrame:
    """Exploratory rule replication; exclude all test-paper molecules from training."""
    columns = ["evidence_id", "publication_id", "target_species", "transformation", "environment_r2", "substrate",
               "n_training_publications", "n_training_pair_observations", "true_delta_pIC50", "predicted_delta_pIC50",
               "absolute_error", "zero_change_error", "direction_correct"]
    rows = []
    if evidence.empty:
        return pd.DataFrame(columns=columns)
    eligible = evidence[evidence.publication_id.ne("") & evidence.substrate.isin(["L-DOPA", "L-tyrosine"])].copy()
    group_columns = ["target_id", "target_species", "transformation", "environment_r2", "substrate"]
    for publication, test in eligible.groupby("publication_id", sort=True):
        paper_rows = evidence[evidence.publication_id.eq(publication)]
        test_molecules = set(paper_rows.structure_id_a) | set(paper_rows.structure_id_b)
        if activities is not None:
            test_molecules.update(activities[activities.publication_id.eq(publication)].structure_id)
        train = eligible[eligible.publication_id.ne(publication) &
                         ~eligible.structure_id_a.isin(test_molecules) & ~eligible.structure_id_b.isin(test_molecules)]
        lookup = {key: group for key, group in train.groupby(group_columns, sort=True)}
        for item in test.to_dict("records"):
            group = lookup.get(tuple(item[c] for c in group_columns))
            if group is None or group.publication_id.nunique() < 2:
                continue
            # Equal weight per source publication, rather than per combinatorial pair.
            prediction = float(group.groupby("publication_id").delta_pIC50.median().median())
            actual = float(item["delta_pIC50"])
            rows.append({**{c: item[c] for c in columns if c in item},
                         "n_training_publications": group.publication_id.nunique(),
                         "n_training_pair_observations": len(group), "true_delta_pIC50": actual,
                         "predicted_delta_pIC50": prediction, "absolute_error": abs(actual-prediction),
                         "zero_change_error": abs(actual), "direction_correct": bool(np.sign(actual) == np.sign(prediction))})
    return pd.DataFrame(rows, columns=columns)


def manual_review_sample(evidence: pd.DataFrame, n: int, seed: int) -> pd.DataFrame:
    if evidence.empty:
        return evidence.assign(structure_review_status="", original_paper_table_status="", reviewer_note="")
    top = evidence.sort_values(["abs_delta_pIC50", "evidence_id"], ascending=[False, True]).drop_duplicates("publication_id").head(min(10, n))
    rest = evidence[~evidence.evidence_id.isin(top.evidence_id)]
    sample = pd.concat([top, rest.sample(min(n-len(top), len(rest)), random_state=seed)]).drop_duplicates("evidence_id")
    return sample.assign(structure_review_status="automated_fragment_reconstruction_passed",
                         original_paper_table_status="pending", reviewer_note="")


def _sha(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def run_analysis(input_csv: Path, provenance_csv: Path | None, reference_json: Path | None,
                 config_path: Path, output: Path) -> dict:
    output.mkdir(parents=True, exist_ok=True)
    config = yaml.safe_load(config_path.read_text())
    print("Preparing source-resolved assay records", flush=True)
    assays = read_csv(input_csv)
    provenance = read_csv(provenance_csv) if provenance_csv else None
    references = json.loads(reference_json.read_text()) if reference_json and reference_json.exists() else {}
    prepared = prepare_records(assays, provenance, references)
    records, activities = prepared["records"], prepared["activities"]
    primary_species = config["primary_species"]
    available_species = sorted(set(activities.target_species)) if len(activities) else sorted(set(records.target_species))
    if primary_species not in available_species:
        primary_species = available_species[0]
    available_compounds = prepared["compounds"]
    if activities.empty:
        compounds = available_compounds.iloc[:0].copy()
    else:
        compounds = available_compounds[available_compounds.structure_id.isin(activities.structure_id)].copy()
    print(f"Eligible observations: {len(activities)}; structures to fragment: {len(compounds)}", flush=True)
    pairs = extract_mmp(compounds, output / "mmpdb", config) if len(compounds) >= 2 else pd.DataFrame(columns=STRUCTURAL_COLUMNS)
    print(f"Structural pairs: {len(pairs)}; attaching same-assay activities", flush=True)
    evidence = attach_evidence(pairs, activities, config)
    fp_evidence = attach_evidence(fingerprint_candidates(activities, config), activities, config)
    transformations = summarize_transformations(evidence)
    sensitivity = sensitivity_table(evidence, fp_evidence, config)
    pooling = pooling_audit(pairs, activities, evidence, config["cliff"]["primary_delta_pic50"])
    holdout = external_publication_check(evidence, activities)
    review = manual_review_sample(evidence[evidence.target_species.eq(primary_species)], 30, config["random_seed"])
    tables = {**prepared, "excluded_records": records[~records.analysis_eligible],
              "structural_pairs": pairs, "pair_evidence": evidence,
              "activity_cliffs": evidence[evidence.is_cliff.astype(bool)] if len(evidence) else evidence,
              "fingerprint_pair_evidence": fp_evidence, "transformation_summary": transformations,
              "sensitivity": sensitivity, "cross_assay_pooling_audit": pooling,
              "rule_publication_holdout": holdout, "manual_review": review}
    for name, table in tables.items():
        table.to_csv(output / (name + ".csv"), index=False)
    species_summary = []
    for species in sorted(set(records.target_species)):
        input_part = records[records.target_species.eq(species)]
        act = activities[activities.target_species.eq(species)] if not activities.empty else activities
        ev = evidence[evidence.target_species.eq(species)]
        cliffs = ev[ev.is_cliff.astype(bool)]
        species_summary.append({"species": species, "input_rows": len(input_part), "eligible_rows": int(input_part.analysis_eligible.sum()),
                                "eligible_observations": len(act), "eligible_structures": act.structure_id.nunique() if len(act) else 0,
                                "contexts_with_pairs": ev.assay_context_id.nunique(), "pair_observations": len(ev),
                                "unique_pairs": ev.pair_id.nunique(), "cliff_observations": len(cliffs),
                                "unique_cliff_pairs": cliffs.pair_id.nunique(),
                                "publications_with_pairs": len(set(ev.publication_id)-{""}),
                                "publications_with_cliffs": len(set(cliffs.publication_id)-{""})})
    validation = {
        "no_self_pairs": bool(pairs.empty or pairs.structure_id_a.ne(pairs.structure_id_b).all()),
        "unique_unordered_pairs": bool(pairs.pair_id.is_unique),
        "fragment_reconstruction_all_selected_pairs": bool(pairs.empty or pairs.reconstruction_valid.all()),
        "unique_evidence_ids": bool(evidence.evidence_id.is_unique),
        "delta_matches_pic50_difference": bool(evidence.empty or np.allclose(evidence.delta_pIC50, evidence.pIC50_b-evidence.pIC50_a)),
        "fold_matches_ic50_ratio": bool(evidence.empty or np.allclose(evidence.fold_b_over_a, evidence.IC50_nM_a/evidence.IC50_nM_b)),
        "original_paper_table_verification": "pending",
        "unit_and_integration_tests": "run pytest separately; see validation/test_results.txt",
    }
    if len(evidence):
        lookup = activities.set_index("activity_id")
        a = lookup.loc[list(evidence.activity_id_a)].reset_index(drop=True)
        b = lookup.loc[list(evidence.activity_id_b)].reset_index(drop=True)
        validation["target_species_context_format_match"] = all(
            bool(a[col].eq(b[col]).all()) for col in ["target_id","target_species","assay_context_id","assay_format"])
        source_ids = set(records.assay_row_id)
        validation["source_rows_traceable"] = all(
            set(json.loads(value)) <= source_ids and len(json.loads(value)) > 0
            for col in ["source_records_a","source_records_b"] for value in evidence[col])
    if not all(v for v in validation.values() if isinstance(v, bool)):
        raise RuntimeError("Scientific integrity invariant failed: " + repr(validation))
    summary = {"software_version": __version__, "protocol_version": config["protocol_version"],
               "primary_species": primary_species, "input_rows": len(records),
               "input_filename": input_csv.name,
               "target_ids": sorted(set(records.target_id)),
               "distinct_input_smiles": records.SMILES.nunique(),
               "standardized_structures_in_scope": len(available_compounds), "eligible_observations": len(activities),
               "eligible_structures": len(compounds), "structural_pairs": len(pairs), "species": species_summary,
               "exclusion_counts": records.loc[~records.analysis_eligible, "exclusion_reason"].value_counts().to_dict(),
               "species_description_conflict_rows": int(records.species_description_conflict.sum()),
               "collapsed_identical_rows": int(activities.n_raw_records.sum()-len(activities)) if len(activities) else 0,
               "fragmentation_error_records": len(pd.read_csv(output/"mmpdb/fragmentation_errors.csv"))
                   if (output/"mmpdb/fragmentation_errors.csv").exists() else 0,
               "reconstruction_rejected_representations": int((~pd.read_csv(output/"mmpdb/mmp_representations.csv").reconstruction_valid).sum())
                   if (output/"mmpdb/mmp_representations.csv").exists() else 0,
               "external_rule_test_observations": len(holdout),
               "external_rule_test_publications": holdout.publication_id.nunique() if len(holdout) else 0,
               "external_rule_mae": float(holdout.absolute_error.mean()) if len(holdout) else None,
               "external_zero_change_mae": float(holdout.zero_change_error.mean()) if len(holdout) else None,
               "known_limitations": ["Source assay identifiers and descriptions support provisional within-assay comparability; full original-paper verification is pending.",
                                     "Substrates are parsed from source descriptions and not manually confirmed.",
                                     "No measured activity is claimed for a new query molecule.",
                                     "Pair counts are dependent within publications and chemical series.",
                                     "Changing assay filters changes eligibility and does not establish false cliffs."]}
    (output / "summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2))
    (output / "validation.json").write_text(json.dumps(validation, ensure_ascii=False, indent=2))
    (output / "protocol_used.yaml").write_text(yaml.safe_dump(config, allow_unicode=True, sort_keys=True))
    versions = {n: importlib.metadata.version(n) for n in ["rdkit", "mmpdb", "pandas", "numpy", "scipy", "streamlit", "plotly", "networkx", "PyYAML", "matplotlib"]}
    inputs = [p for p in [input_csv, provenance_csv, reference_json, config_path] if p is not None and p.exists()]
    code_root = Path(__file__).parent
    manifest = {"created_utc": datetime.now(timezone.utc).isoformat(), "software_version": __version__,
                "python": sys_version(), "package_versions": versions,
                "input_files": [{"name": p.name, "sha256": _sha(p), "bytes": p.stat().st_size} for p in inputs],
                "source_files": [{"name": p.name, "sha256": _sha(p)} for p in sorted(code_root.glob("*.py"))],
                "table_hashes": {name + ".csv": _sha(output/(name+".csv")) for name in sorted(tables)}}
    (output / "manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2))
    with sqlite3.connect(output / "analysis.sqlite") as connection:
        for name, table in tables.items():
            if len(table.columns):
                table.to_sql(name, connection, if_exists="replace", index=False)
        connection.execute("CREATE INDEX IF NOT EXISTS evidence_pair_idx ON pair_evidence(pair_id)")
        connection.execute("CREATE INDEX IF NOT EXISTS evidence_context_idx ON pair_evidence(target_species,assay_context_id)")
    from .report import build_report
    build_report(output)
    print(json.dumps({"species": species_summary, "validation": validation}, ensure_ascii=False), flush=True)
    return summary


def sys_version():
    import sys
    return sys.version
