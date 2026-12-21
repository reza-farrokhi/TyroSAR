from __future__ import annotations

import json
import math
import re
from pathlib import Path

import pandas as pd

from .chemistry import pic50_from_nm, stable_id, standardize

REQUIRED_COLUMNS = {"SMILES", "IC50_nM", "target_id", "target_species", "assay_context_id", "assay_format"}
PROVENANCE_FIELDS = ["assay_description", "source_assay_id", "source_compound_id", "document_chembl_id",
                     "source_article_doi", "source_article_pmid", "ph", "temperature_c", "raw_relation",
                     "raw_measurement_type", "source_organism", "raw_file", "raw_record_number"]


def read_csv(path_or_buffer) -> pd.DataFrame:
    return pd.read_csv(path_or_buffer, dtype=str, keep_default_na=False)


def truth(value) -> bool:
    return str(value).strip().lower() in {"true", "1", "yes"}


def normalize_doi(value: str) -> str:
    value = str(value).strip().lower()
    return re.sub(r"^(?:https?://(?:dx\.)?doi\.org/|doi:\s*)", "", value)


def substrate_from_description(description: str) -> str:
    dopa = bool(re.search(r"\b(?:l[ -]?)?dopa\b|3\s*,\s*4[ -]?(?:di)?hydroxyphenylalanine", description, re.I))
    tyrosine = bool(re.search(r"\bl[ -]?tyrosine\b", description, re.I))
    if dopa and tyrosine:
        return "ambiguous_or_multiple"
    return "L-DOPA" if dopa else "L-tyrosine" if tyrosine else "unknown"


def species_description_conflict(species: str, description: str) -> bool:
    if species == "Homo sapiens" and re.search(r"mushroom|agaricus|fungal", description, re.I):
        return True
    if species == "Agaricus bisporus" and re.search(r"\bhuman\b|homo sapiens", description, re.I):
        return True
    return False


def prepare_records(assays: pd.DataFrame, provenance: pd.DataFrame | None = None,
                    references: dict | None = None) -> dict[str, pd.DataFrame]:
    missing = REQUIRED_COLUMNS - set(assays.columns)
    if missing:
        raise ValueError("Missing required columns: " + ", ".join(sorted(missing)))
    if assays.empty:
        raise ValueError("The input contains no assay records")
    data = assays.fillna("").astype(str).copy()
    references = references or {}
    by_measurement = {}
    if provenance is not None and not provenance.empty:
        if "measurement_id" not in provenance:
            raise ValueError("Provenance requires measurement_id")
        for key, group in provenance.fillna("").astype(str).groupby("measurement_id", sort=True):
            by_measurement[key] = group.to_dict("records")
    normalized = []
    mappings = []
    for i, original in enumerate(data.to_dict("records")):
        row = dict(original)
        row_id = row.get("assay_row_id") or stable_id(json.dumps(original, sort_keys=True) + f":{i}", "row_")
        row["assay_row_id"] = row_id
        linked = []
        for key in re.split(r"[|;]", row.get("measurement_ids", "")):
            linked.extend(by_measurement.get(key, []))
        reasons = []
        for field in PROVENANCE_FIELDS:
            values = sorted({str(p.get(field, "")) for p in linked} - {""})
            row[field] = "|".join(values) if values else str(row.get(field, ""))
            if field in {"source_assay_id", "raw_relation", "raw_measurement_type"} and len(values) > 1:
                reasons.append("multiple_provenance_contexts")
        if by_measurement and not linked:
            reasons.append("provenance_link_missing")
        structure = standardize(row["SMILES"])
        row.update(structure)
        mappings.append({"assay_row_id": row_id, **structure})
        if structure["structure_status"] != "ok":
            reasons.append(structure["structure_status"])
        if row.get("curation_flag", "").lower() == "inorganic":
            reasons.append("curated_inorganic")
        try:
            activity = float(row["IC50_nM"])
            row["pIC50_calculated"] = pic50_from_nm(activity)
            supplied_pic50 = str(row.get("pIC50", "")).strip()
            if supplied_pic50 and (not math.isfinite(float(supplied_pic50)) or
                                   abs(float(supplied_pic50) - row["pIC50_calculated"]) > 1e-6):
                reasons.append("pic50_mismatch")
            row["IC50_nM"] = activity
        except (ValueError, TypeError, OverflowError):
            row["pIC50_calculated"] = float("nan")
            reasons.append("invalid_activity")
        relation = row.get("raw_relation", "").strip(" '\"")
        if relation not in {"", "="}:
            reasons.append("nonexact_activity")
        endpoint = row.get("raw_measurement_type", "") or row.get("endpoint", "IC50")
        if re.sub(r"[^a-z0-9]", "", endpoint.lower()) != "ic50":
            reasons.append("unsupported_endpoint")
        context = row.get("assay_context_id", "").strip()
        if not context or re.search(r"unresolved|unknown|unspecified", context, re.I):
            reasons.append("unresolved_assay_context")
        if not row.get("target_id", "").strip() or not row.get("target_species", "").strip():
            reasons.append("missing_target_or_species")
        if row.get("assay_format", "").strip().lower() != "single protein format":
            reasons.append("not_direct_single_protein_format")
        row["species_description_conflict"] = species_description_conflict(row["target_species"], row["assay_description"])
        if row["species_description_conflict"]:
            reasons.append("species_description_conflict")
        ref = references.get(row.get("document_chembl_id", ""), {})
        doi = normalize_doi(row.get("source_article_doi", "") or ref.get("doi") or "")
        pmid = row.get("source_article_pmid", "") or str(ref.get("pubmed_id") or "")
        row["publication_doi"] = doi
        row["publication_title"] = ref.get("title") or ""
        row["publication_year"] = ref.get("year") or ""
        doc = row.get("document_chembl_id", "")
        row["publication_id"] = "doi:" + doi if doi else "pmid:" + pmid if pmid else "chembl:" + doc if doc else ""
        row["reference_url"] = ("https://doi.org/" + doi if doi else "https://pubmed.ncbi.nlm.nih.gov/" + pmid + "/"
                                if pmid else "https://www.ebi.ac.uk/chembl/explore/document/" + doc if doc else "")
        row["review_source_flag"] = bool(re.search(r"\breview\b", row["publication_title"], re.I))
        if row["review_source_flag"]:
            reasons.append("review_source_pending_primary_verification")
        parsed_substrate = substrate_from_description(row["assay_description"])
        declared_substrate = row.get("substrate", "").strip()
        normalized_declared = substrate_from_description(declared_substrate)
        if normalized_declared != "unknown":
            declared_substrate = normalized_declared
        if declared_substrate.lower() in {"unknown", "n/a", "not reported", "نامشخص"}:
            declared_substrate = ""
        if declared_substrate and parsed_substrate not in {"unknown", declared_substrate}:
            reasons.append("substrate_description_conflict")
        row["substrate"] = declared_substrate or parsed_substrate
        row["substrate_evidence"] = ("user_declared_unverified" if declared_substrate else
                                    "parsed_assay_description_unverified" if row["substrate"] != "unknown" else "not_available")
        row["metadata_status"] = "source_assay_identifier_only" if not row["assay_description"] else "source_description_available"
        row["exclusion_reason"] = "|".join(sorted(set(reasons)))
        row["analysis_eligible"] = not reasons
        normalized.append(row)
    records = pd.DataFrame(normalized)
    keys = ["target_id", "target_species", "assay_context_id", "assay_format"]
    # Different known publications under a purported assay context require review.
    for _, group in records[records.analysis_eligible].groupby(keys, sort=True):
        if len(set(group.publication_id) - {""}) > 1:
            records.loc[group.index, "analysis_eligible"] = False
            records.loc[group.index, "exclusion_reason"] = "assay_publication_ambiguity"
        known_substrates = set(group.substrate) - {"", "unknown"}
        if len(known_substrates) > 1:
            records.loc[group.index, "analysis_eligible"] = False
            records.loc[group.index, "exclusion_reason"] = "assay_substrate_ambiguity"
    observations = []
    conflicts = []
    eligible = records[records.analysis_eligible].copy()
    for _, group in eligible.groupby(keys + ["structure_id"], sort=True):
        values = {round(float(x), 8) for x in group.pIC50_calculated}
        if len(values) != 1:
            records.loc[group.index, "analysis_eligible"] = False
            records.loc[group.index, "exclusion_reason"] = "conflicting_activity_within_context"
            conflicts.extend(group.assign(conflict_range=float(group.pIC50_calculated.max()-group.pIC50_calculated.min())).to_dict("records"))
            continue
        ordered = group.sort_values(["Source", "assay_row_id"]) if "Source" in group else group.sort_values("assay_row_id")
        # User imports retain the first identical measurement in file order.
        # Keep the frozen reference pipeline untouched.
        if provenance is None and "input_record" in group and "input_sha256" in group:
            ordered = group.sort_values("input_record")
        observation = ordered.iloc[0].to_dict()
        observation["pIC50"] = float(observation["pIC50_calculated"])
        observation["n_raw_records"] = len(group)
        observation["source_record_ids"] = json.dumps(sorted(set(group.assay_row_id)))
        observation["source_measurement_ids"] = "|".join(sorted(set(group.get("measurement_ids", pd.Series(dtype=str))) - {""}))
        observation["activity_id"] = stable_id("|".join(str(observation[k]) for k in keys + ["structure_id"]), "act_")
        observations.append(observation)
    activities = pd.DataFrame(observations, columns=list(records.columns) +
                              [c for c in ["pIC50", "n_raw_records", "source_record_ids", "source_measurement_ids", "activity_id"] if c not in records.columns])
    columns = ["structure_id", "smiles_standardized", "heavy_atoms", "scaffold_smiles"]
    compounds = records[records.structure_status.eq("ok")][columns].drop_duplicates("structure_id").sort_values("structure_id")
    coverage = records.groupby(keys, sort=True, dropna=False).agg(
        input_rows=("assay_row_id", "size"), structures=("structure_id", "nunique"),
        eligible_rows=("analysis_eligible", "sum"),
        publications=("publication_id", lambda x: len(set(x) - {""})),
    ).reset_index()
    return {"records": records, "activities": activities, "compounds": compounds,
            "structure_mapping": pd.DataFrame(mappings), "coverage": coverage,
            "conflicts": pd.DataFrame(conflicts, columns=list(records.columns) + ["conflict_range"])}
