from __future__ import annotations

from collections import defaultdict
from itertools import combinations
from hashlib import sha256
import importlib.metadata
import json
from pathlib import Path
import subprocess
import sqlite3
import sys

import pandas as pd

from .chemistry import (attachment_environment, heavy_atoms, potency_effect, reconstruct,
                        similarity, stable_id, fragment_matches_source)

STRUCTURAL_COLUMNS = ["pair_id", "structure_id_a", "structure_id_b", "smiles_a", "smiles_b",
                      "variable_a", "variable_b", "transformation", "constant_smiles",
                      "constant_heavies", "variable_heavies_a", "variable_heavies_b", "environment_r2",
                      "tanimoto", "alternative_representations", "reconstruction_valid",
                      "reconstruction_method_a", "reconstruction_method_b"]
EVIDENCE_COLUMNS = ["evidence_id", "pair_id", "target_id", "target_species", "assay_context_id",
                    "structure_id_a", "structure_id_b", "smiles_a", "smiles_b", "activity_id_a", "activity_id_b",
                    "IC50_nM_a", "IC50_nM_b", "pIC50_a", "pIC50_b", "delta_pIC50", "abs_delta_pIC50",
                    "fold_b_over_a", "fold_difference", "transformation", "constant_smiles", "environment_r2",
                    "tanimoto", "is_cliff", "publication_id", "publication_doi", "publication_title",
                    "publication_year", "reference_url", "assay_description", "substrate",
                    "source_records_a", "source_records_b", "source_compounds_a", "source_compounds_b",
                    "scaffold_pair"]


def extract_mmp(compounds: pd.DataFrame, output: Path, config: dict) -> pd.DataFrame:
    output.mkdir(parents=True, exist_ok=True)
    smi = output / "structures.smi"
    smi.write_text("".join(f"{r.smiles_standardized}\t{r.structure_id}\n" for r in compounds.sort_values("structure_id").itertuples()), encoding="utf-8")
    fragment_file = output / "structures.fragdb"
    pair_file = output / "mmpdb_pairs.tsv"
    m = config["mmp"]
    jobs = str(m.get("jobs", 1))
    commands = [
        [sys.executable, "-m", "mmpdblib", "fragment", str(smi), "--delimiter", "tab", "--num-cuts", str(m["num_cuts"]),
         "--cut-smarts", m["cut_smarts"], "--salt-remover", "<none>", "--max-rotatable-bonds", str(m["max_rotatable_bonds"]),
         "--max-heavies", str(m.get("max_heavies", "none")), "-j", jobs, "-o", str(fragment_file)],
        [sys.executable, "-m", "mmpdblib", "index", str(fragment_file), "--max-variable-heavies", str(m["max_variable_heavies"]),
         "--max-variable-ratio", str(m["max_variable_ratio"]), "--smallest-transformation-only", "--out", "csv", "-o", str(pair_file)],
    ]
    logs = []
    cache_key = sha256(smi.read_bytes() + json.dumps(m, sort_keys=True).encode() +
                       importlib.metadata.version("mmpdb").encode() + importlib.metadata.version("rdkit").encode()).hexdigest()
    marker = output / "cache_key.txt"
    cached = marker.exists() and marker.read_text() == cache_key and pair_file.exists() and fragment_file.exists()
    if not cached:
        for command in commands:
            run = subprocess.run(command, capture_output=True, text=True)
            logs.append({"command": command, "returncode": run.returncode, "stdout": run.stdout, "stderr": run.stderr})
            (output / "mmpdb_execution.json").write_text(json.dumps(logs, ensure_ascii=False, indent=2))
            if run.returncode:
                raise RuntimeError("mmpdb failed: " + run.stderr[-2000:])
        marker.write_text(cache_key)
    with sqlite3.connect(fragment_file) as connection:
        errors = pd.read_sql_query("SELECT * FROM error_record", connection)
    errors.to_csv(output / "fragmentation_errors.csv", index=False)
    if pair_file.stat().st_size == 0:
        return pd.DataFrame(columns=STRUCTURAL_COLUMNS)
    raw = pd.read_csv(pair_file, sep="\t", header=None, names=["sa", "sb", "ida", "idb", "rule", "constant"], dtype=str)
    fp = config["fingerprint"]
    rows = []
    for r in raw.itertuples(index=False):
        va, vb = r.rule.split(">>")
        sa, sb, ida, idb = r.sa, r.sb, r.ida, r.idb
        # Stable orientation independent of potency, frequency or experimental results.
        if (va, ida) > (vb, idb):
            va, vb, sa, sb, ida, idb = vb, va, sb, sa, idb, ida
        if ida == idb:
            continue
        valid_a, method_a = fragment_matches_source(r.constant, va, sa)
        valid_b, method_b = fragment_matches_source(r.constant, vb, sb)
        valid = valid_a and valid_b
        rows.append({"pair_id": stable_id("|".join(sorted([ida, idb])), "pair_"),
                     "structure_id_a": ida, "structure_id_b": idb, "smiles_a": sa, "smiles_b": sb,
                     "variable_a": va, "variable_b": vb, "transformation": va + ">>" + vb,
                     "constant_smiles": r.constant, "constant_heavies": heavy_atoms(r.constant),
                     "variable_heavies_a": heavy_atoms(va), "variable_heavies_b": heavy_atoms(vb),
                     "environment_r2": attachment_environment(r.constant),
                     "tanimoto": similarity(sa, sb, fp["radius"], fp["bits"], fp["include_chirality"]),
                     "reconstruction_valid": valid, "reconstruction_method_a": method_a,
                     "reconstruction_method_b": method_b})
    if not rows:
        return pd.DataFrame(columns=STRUCTURAL_COLUMNS)
    candidates = pd.DataFrame(rows)
    candidates.to_csv(output / "mmp_representations.csv", index=False)
    # No representations with a changed stereochemical identity can enter evidence.
    valid = candidates[candidates.reconstruction_valid].copy()
    valid["variable_total"] = valid.variable_heavies_a + valid.variable_heavies_b
    valid["alternative_representations"] = valid.groupby("pair_id").pair_id.transform("size")
    selected = valid.sort_values(["pair_id", "constant_heavies", "variable_total", "transformation", "constant_smiles"],
                                 ascending=[True, False, True, True, True]).drop_duplicates("pair_id")
    return selected.reindex(columns=STRUCTURAL_COLUMNS).reset_index(drop=True)


def attach_evidence(pairs: pd.DataFrame, activities: pd.DataFrame, config: dict) -> pd.DataFrame:
    if pairs.empty or activities.empty:
        return pd.DataFrame(columns=EVIDENCE_COLUMNS)
    pair_lookup = {frozenset([r["structure_id_a"], r["structure_id_b"]]): r for r in pairs.to_dict("records")}
    rows = []
    keys = ["target_id", "target_species", "assay_context_id", "assay_format"]
    for _, group in activities.groupby(keys, sort=True):
        by_id = {r["structure_id"]: r for r in group.to_dict("records")}
        for ida, idb in combinations(sorted(by_id), 2):
            pair = pair_lookup.get(frozenset([ida, idb]))
            if pair is None:
                continue
            a = by_id[pair["structure_id_a"]]
            b = by_id[pair["structure_id_b"]]
            known_pubs = {a.get("publication_id", ""), b.get("publication_id", "")} - {""}
            if len(known_pubs) > 1:
                continue
            delta, fold = potency_effect(a["IC50_nM"], b["IC50_nM"])
            item = {c: pair.get(c, "") for c in EVIDENCE_COLUMNS}
            item.update({k: a.get(k, "") for k in ["target_id", "target_species", "assay_context_id", "publication_id",
                        "publication_doi", "publication_title", "publication_year", "reference_url", "assay_description", "substrate"]})
            item.update(activity_id_a=a["activity_id"], activity_id_b=b["activity_id"],
                        IC50_nM_a=float(a["IC50_nM"]), IC50_nM_b=float(b["IC50_nM"]),
                        pIC50_a=float(a["pIC50"]), pIC50_b=float(b["pIC50"]),
                        delta_pIC50=delta, abs_delta_pIC50=abs(delta), fold_b_over_a=fold,
                        fold_difference=10.0 ** abs(delta), is_cliff=abs(delta) >= config["cliff"]["primary_delta_pic50"] - 1e-12,
                        source_records_a=a["source_record_ids"], source_records_b=b["source_record_ids"],
                        source_compounds_a=a.get("source_compound_id", ""), source_compounds_b=b.get("source_compound_id", ""),
                        scaffold_pair="|".join(sorted({a.get("scaffold_smiles", ""), b.get("scaffold_smiles", "")})))
            item["evidence_id"] = stable_id(pair["pair_id"] + "|" + a["activity_id"] + "|" + b["activity_id"], "ev_")
            rows.append(item)
    return pd.DataFrame(rows, columns=EVIDENCE_COLUMNS).sort_values("evidence_id").reset_index(drop=True) if rows else pd.DataFrame(columns=EVIDENCE_COLUMNS)


def summarize_transformations(evidence: pd.DataFrame) -> pd.DataFrame:
    columns = ["target_species", "transformation", "environment_r2", "n_pair_observations", "n_unique_pairs",
               "n_contexts", "n_publications", "n_scaffold_pairs", "median_delta_pIC50", "min_delta_pIC50",
               "max_delta_pIC50", "n_cliff_observations", "positive_fraction", "publication_ids"]
    if evidence.empty:
        return pd.DataFrame(columns=columns)
    rows = []
    for keys, group in evidence.groupby(["target_species", "transformation", "environment_r2"], sort=True):
        species, transformation, environment = keys
        pubs = sorted(set(group.publication_id) - {""})
        rows.append(dict(target_species=species, transformation=transformation, environment_r2=environment,
                         n_pair_observations=len(group), n_unique_pairs=group.pair_id.nunique(),
                         n_contexts=group.assay_context_id.nunique(), n_publications=len(pubs),
                         n_scaffold_pairs=group.scaffold_pair.nunique(), median_delta_pIC50=float(group.delta_pIC50.median()),
                         min_delta_pIC50=float(group.delta_pIC50.min()), max_delta_pIC50=float(group.delta_pIC50.max()),
                         n_cliff_observations=int(group.is_cliff.sum()), positive_fraction=float(group.delta_pIC50.gt(0).mean()),
                         publication_ids="|".join(pubs)))
    return pd.DataFrame(rows, columns=columns).sort_values(["n_publications", "n_unique_pairs", "target_species", "transformation"],
                                                          ascending=[False, False, True, True]).reset_index(drop=True)
