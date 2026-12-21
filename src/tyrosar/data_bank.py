"""Traceable CSV intake and cross-source diagnostics for the local workbench."""
from __future__ import annotations

import csv
from functools import lru_cache
import hashlib
import io
import json
import math
import re

import pandas as pd
from rdkit import Chem, rdBase
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Scaffolds import MurckoScaffold

from .chemistry import fingerprint, stable_id
from .records import prepare_records, read_csv, substrate_from_description, normalize_doi
from .project_store import ProjectError, sha256_file, register_reference_inputs

FIELDS = {
    "SMILES": ("smiles", "canonical_smiles", "isomeric_smiles"),
    "value": ("ic50_nm", "ic50", "value", "standard_value", "activity_value"),
    "unit": ("unit", "units", "standard_units", "ic50_unit"),
    "target_id": ("target_id", "target", "target_chembl_id"),
    "target_species": ("target_species", "species", "organism"),
    "assay_context_id": ("assay_context_id", "assay_id", "assay_chembl_id"),
    "assay_format": ("assay_format", "format"),
    "raw_relation": ("raw_relation", "relation", "standard_relation", "operator"),
    "raw_measurement_type": ("raw_measurement_type", "endpoint", "standard_type", "measurement_type"),
    "substrate": ("substrate",), "pIC50": ("pic50",),
    "Source": ("source", "database"), "source_article_doi": ("source_article_doi", "doi", "publication_doi"),
    "source_article_pmid": ("source_article_pmid", "pmid", "pubmed_id"),
    "document_chembl_id": ("document_chembl_id",), "assay_description": ("assay_description", "description"),
    "assay_row_id": ("assay_row_id", "record_id"), "measurement_ids": ("measurement_ids",),
    "curation_flag": ("curation_flag",), "source_assay_id": ("source_assay_id",),
    "ph": ("ph",), "temperature_c": ("temperature_c",),
}
REQUIRED = ("SMILES", "value", "target_id", "target_species", "assay_context_id", "assay_format")
FACTORS = {"nM": 1., "µM": 1e3, "μM": 1e3, "uM": 1e3, "M": 1e9}
DOMAIN = ["target_id", "target_species", "assay_format", "substrate", "endpoint"]
POLICY = dict(version="bank-1", units_to_nM=FACTORS, pIC50_tolerance=1e-6,
              duplicate_rule="same context and structure, pIC50 rounded to 8 decimals",
              overlap="all valid structures and known source IDs, including excluded rows",
              integration="separate domains; no automatic pooling or test-set assignment",
              rdkit=rdBase.rdkitVersion, pandas=pd.__version__)


def parse_csv(content: bytes, delimiter=","):
    if delimiter not in {",", ";", "\t"} or len(content) > 25*1024**2:
        raise ValueError("جداکننده یا حجم فایل معتبر نیست. سقف فایل ۲۵ مگابایت است.")
    try:
        text = content.decode("utf-8-sig")
        if "\0" in text:
            raise ValueError("فایل حاوی نویسهٔ نامعتبر است.")
        reader = csv.reader(io.StringIO(text, newline=""), delimiter=delimiter, strict=True)
        headers = [x.strip() for x in next(reader, [])]
        if len(headers) < 2 or not all(headers) or len(set(h.casefold() for h in headers)) != len(headers):
            raise ValueError("ستون‌ها باید نام یکتا داشته باشند. جداکننده را بررسی کنید.")
        rows = []
        for row in reader:
            if len(row) != len(headers):
                raise ValueError(f"تعداد ستون‌ها در سطر {reader.line_num} با سرستون یکسان نیست.")
            rows.append(row)
            if len(rows) > 20000:
                raise ValueError("هر فایل حداکثر ۲۰ هزار ردیف دارد.")
    except (UnicodeError, csv.Error) as exc:
        raise ValueError("قالب CSV معتبر نیست. فایل را با UTF-8 ذخیره کنید.") from exc
    if not rows:
        raise ValueError("فایل ردیف داده ندارد.")
    return pd.DataFrame(rows, columns=headers)


def suggest(headers):
    lookup = {h.casefold(): h for h in headers}
    return {f: next((lookup[x] for x in names if x in lookup), "") for f, names in FIELDS.items()}


def _convert(value, unit):
    value = value.strip()
    prefix = re.match(r"^(<=|>=|[<>≤≥~=])", value)
    if prefix:
        value = value[prefix.end():].strip()
    try:
        nm = float(value) * FACTORS[unit]
        if not math.isfinite(nm) or nm <= 0:
            raise ValueError
        reason = ""
    except (KeyError, ValueError, OverflowError):
        nm = ""
        reason = "unknown_or_missing_unit" if unit not in FACTORS else "invalid_activity"
    return nm, reason, prefix[0] if prefix else ""


def _mapped(frame, mapping, fixed_unit, digest):
    used = [v for v in mapping.values() if v]
    if set(mapping) - FIELDS.keys() or set(used) - set(frame) or len(used) != len(set(used)):
        raise ValueError("ستون نامعتبر یا چند بار انتخاب شده است.")
    missing = [k for k in REQUIRED if not mapping.get(k)]
    if missing:
        raise ValueError("ستون‌های الزامی را تعیین کنید — " + ", ".join(missing))
    if mapping.get("unit") and fixed_unit:
        raise ValueError("واحد را فقط از یک محل انتخاب کنید.")
    if not mapping.get("unit") and fixed_unit not in FACTORS:
        raise ValueError("ستون واحد یا یک واحد ثابت مشخص کنید.")
    if mapping["value"].casefold() == "ic50_nm" and fixed_unit and fixed_unit != "nM":
        raise ValueError("ستون IC50_nM فقط با واحد nM سازگار است.")
    if frame[mapping["SMILES"]].nunique() > 5000:
        raise ValueError("حداکثر ۵۰۰۰ ساختار ورودی در هر فایل مجاز است.")
    rows = []
    for i, original in enumerate(frame.to_dict("records"), 1):
        row = {k:original.get(mapping.get(k), "").strip() for k in FIELDS}
        unit = row.pop("unit") or fixed_unit or ""
        value = row.pop("value")
        nm, reason, prefix = _convert(value, unit)
        if mapping["value"].casefold() == "ic50_nm" and unit != "nM":
            reason = "header_unit_conflict"
        if prefix and prefix != "=":
            row["raw_relation"] = prefix
        if not row["raw_measurement_type"] and mapping.get("raw_measurement_type"):
            reason = reason or "missing_endpoint"
        if mapping.get("raw_relation") and not row["raw_relation"] and not prefix:
            reason = reason or "missing_relation"
        if re.search(r"\s", row["SMILES"]) and not re.fullmatch(r"\S+\s+\|[^|]*\|", row["SMILES"]):
            reason = reason or "unexpected_smiles_whitespace"
        if any(row[k].casefold() in {"unknown", "n/a", "na", "نامشخص", "unspecified"} for k in REQUIRED[2:4]):
            reason = reason or "missing_target_or_species"
        row.update(input_record=i, input_sha256=digest, original_record_id=row["assay_row_id"],
                   assay_row_id=stable_id(f"{digest}:{i}", "row_"), original_value=value,
                   original_unit=unit, IC50_nM=nm, intake_issue=reason)
        row["assay_format"] = row["assay_format"].lower()
        rows.append(row)
    return pd.DataFrame(rows)


@lru_cache(maxsize=6000)
def chemical_keys(smiles):
    if not smiles:
        return "", "", ""
    mol = Chem.MolFromSmiles(smiles)
    scaffold = MurckoScaffold.MurckoScaffoldSmiles(
        mol=rdMolStandardize.Uncharger().uncharge(mol), includeChirality=False) or "ACYCLIC"
    graph = Chem.RWMol()
    indices = {a.GetIdx():graph.AddAtom(Chem.Atom(a.GetAtomicNum()))
               for a in mol.GetAtoms() if a.GetAtomicNum() > 1}
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i in indices and j in indices:
            graph.AddBond(indices[i], indices[j], Chem.BondType.SINGLE)
    return (Chem.MolToSmiles(graph, isomericSmiles=False),
            hashlib.sha256(fingerprint(smiles).ToBitString().encode()).hexdigest(), scaffold)


def paper_keys(row, references):
    keys = set()
    ref = references.get(row["document_chembl_id"], {})
    for kind, field, fallback in [("doi", "publication_doi", "doi"), ("pmid", "source_article_pmid", "pubmed_id"),
                                  ("chembl", "document_chembl_id", "document_chembl_id")]:
        for raw in [row.get(field, ""), ref.get(fallback)]:
            for value in str(raw or "").split("|"):
                value = normalize_doi(value) if kind == "doi" else value.strip().upper()
                if value and value.lower() not in {"unknown", "none", "n/a", "nan", "-"}:
                    keys.add(kind + ":" + value)
    return "|".join(sorted(keys))


def review(frame, mapping, fixed_unit, digest, provenance=None, references=None):
    mapped = _mapped(frame, mapping, fixed_unit, digest)
    # Quarantine malformed inputs before grouping so they cannot suppress valid measurements.
    rejected = mapped.intake_issue.ne("")
    mapped["IC50_nM"] = mapped.IC50_nM.astype(str).mask(rejected, "")
    if provenance is None:
        # Keep different substrate strata separate even if an assay ID is recycled.
        def context(row):
            sub = row["substrate"] or row["assay_description"]
            name = substrate_from_description(sub)
            sub = name if name != "unknown" else row["substrate"].lower() or "unknown"
            ctx = row["assay_context_id"]
            if not ctx or re.search("unknown|unresolved|unspecified", ctx, re.I):
                return ctx
            return stable_id(json.dumps([ctx, sub, row["ph"], row["temperature_c"]]), "ctx_")
        mapped["original_context_id"] = mapped.assay_context_id
        mapped["assay_context_id"] = mapped.apply(context, axis=1)
    else:
        mapped["original_context_id"] = mapped.assay_context_id
    tables = prepare_records(mapped, provenance, references)
    records = tables["records"]
    for i in records.index[rejected]:
        reasons = set(records.at[i, "exclusion_reason"].split("|")) - {"invalid_activity", ""}
        records.at[i, "exclusion_reason"] = "|".join(sorted(reasons | {mapped.at[i, "intake_issue"]}))
    records["endpoint"] = records.raw_measurement_type.replace("", "IC50")
    records.loc[records.analysis_eligible, "endpoint"] = "IC50"
    records["paper_keys"] = [paper_keys(row, references or {}) for row in records.to_dict("records")]
    records[["connectivity", "morgan2048_sha256", "scaffold_group"]] = [
        chemical_keys(smiles) for smiles in records.smiles_standardized]
    activities = tables["activities"].copy()
    membership = {rid:row.activity_id for row in activities.itertuples() for rid in json.loads(row.source_record_ids)}
    records["observation_id"] = records.assay_row_id.map(membership).fillna("")
    records["status"] = "excluded"
    records.loc[records.analysis_eligible, "status"] = "duplicate"
    records.loc[records.assay_row_id.isin(activities.assay_row_id), "status"] = "retained"
    records["domain_id"] = [stable_id(json.dumps(list(parts)), "group_") for parts in records[DOMAIN].itertuples(index=False, name=None)]
    activities["domain_id"] = activities.assay_row_id.map(records.set_index("assay_row_id").domain_id)
    activities["endpoint"] = "IC50"
    activities["SMILES"] = activities.smiles_standardized
    activities["source_article_doi"] = activities.publication_doi
    records["reason"] = records.exclusion_reason
    records.loc[records.status.eq("duplicate"), "reason"] = "repeat_same_context"
    groups = records.groupby(["domain_id"] + DOMAIN, dropna=False).agg(
        rows=("input_record", "size"), structures=("structure_id", lambda s: len(set(s)-{""})),
        observations=("status", lambda s: int((s == "retained").sum())),
        excluded=("status", lambda s: int((s == "excluded").sum())),
        duplicates=("status", lambda s: int((s == "duplicate").sum()))).reset_index()
    return records, activities, groups


def assess_reference(project, root, selection="all"):
    """Register either the full source or a reproducible subset by export route."""
    if selection not in {"all", "ChEMBL", "BindingDB"}:
        raise ValueError("منبع مرجع نامعتبر است.")
    assets = register_reference_inputs(project, root)
    parent = assets["dataset"]
    dataset = parent
    if selection != "all":
        df = read_csv(project.asset_path(parent["asset_id"]))
        part = df.loc[df.Source.eq(selection)]
        dataset = project.add_asset(f"revised_v3_{selection}.csv", part.to_csv(index=False, lineterminator="\n").encode("utf-8-sig"),
                                    "dataset", source_label="revised_v3_source_" + selection)
    return assess(project, dataset["asset_id"], provenance_id=assets["provenance"]["asset_id"],
                  references_id=assets["references"]["asset_id"], source="ChEMBL / BindingDB" if selection=="all" else selection,
                  version="revised_v3", parent_id=parent["asset_id"], selection=selection)


def assess(project, asset_id, *, mapping=None, fixed_unit=None, delimiter=",",
           provenance_id=None, references_id=None, source="", version="", parent_id=None, selection=None):
    asset = next(a for a in project.read()["assets"] if a["asset_id"] == asset_id)
    ids = list(dict.fromkeys(i for i in (asset_id, provenance_id, references_id, parent_id) if i))
    params = dict(policy=POLICY, dataset=asset_id, parent_id=parent_id, selection=selection, provenance=provenance_id, references=references_id,
                  mapping=mapping, delimiter=delimiter, fixed_unit=fixed_unit,
                  source=source or asset["source_label"], version=version or asset["sha256"][:12],
                  review_status="automated_qc_only")
    run = project.begin_run("dataset_qc", asset_ids=ids, parameters=params)
    try:
        frame = parse_csv(project.asset_path(asset_id).read_bytes(), delimiter)
        mapping = suggest(frame.columns) if mapping is None else mapping
        if fixed_unit is None and not mapping.get("unit") and mapping.get("value", "").casefold() == "ic50_nm":
            fixed_unit = "nM"
        provenance = read_csv(project.asset_path(provenance_id)) if provenance_id else None
        refs = json.loads(project.asset_path(references_id).read_text(encoding="utf-8-sig")) if references_id else {}
        records, activities, groups = review(frame, mapping, fixed_unit, asset["sha256"], provenance, refs)
        out = project.output_directory(run)
        summary = dict(input_rows=len(frame), structures=len(set(records.structure_id)-{""}),
                       eligible_structures=activities.structure_id.nunique(), observations=len(activities),
                       excluded=int(records.status.eq("excluded").sum()), duplicates=int(records.status.eq("duplicate").sum()),
                       unknown_source=int(records.paper_keys.eq("").sum()), **params)
        summary.update(mapping=mapping, fixed_unit=fixed_unit, input_sha256=asset["sha256"], run_id=run)
        assert summary["input_rows"] == summary["observations"] + summary["excluded"] + summary["duplicates"]
        for name, table in [("row_audit", records), ("observations", activities), ("domains", groups),
                            ("issues", records[records.status.ne("retained")])]:
            table.to_csv(out / f"{name}.csv", encoding="utf-8-sig", index=False)
        (out/"quality.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
        project.finish_run(run)
    except Exception as exc:
        project.finish_run(run, status="failed", error=str(exc))
        raise
    return run


def verified(project, run_id, kind="dataset_qc"):
    run = next((r for r in project.read()["runs"] if r["run_id"] == run_id and r["kind"] == kind
                and r["status"] == "completed"), None)
    if not run:
        raise ProjectError("گزارش کامل پیدا نشد.")
    project._verify_run_files(run)
    return project.relative_path(run["directory"] + "/outputs")


def overlaps(left, right):
    rows = []
    summary = {}
    for key in ["structure_id", "paper_keys", "connectivity", "morgan2048_sha256", "scaffold_group",
                "target_species", "target_id", "assay_format", "substrate", "endpoint", "original_unit", "Source"]:
        def index(df):
            result = {}
            for n, val in zip(df.input_record, df[key]):
                for token in val.split("|") if key == "paper_keys" else [val]:
                    if token:
                        result.setdefault(token, []).append(str(n))
            return result
        a, b = index(left), index(right)
        common = set(a) & set(b)
        summary[key] = dict(left=len(a), right=len(b), shared=len(common), left_only=len(a)-len(common),
                            right_only=len(b)-len(common))
        for value in sorted(common):
            rows.append([key, value, "|".join(a[value]), "|".join(b[value])])
    return pd.DataFrame(rows, columns=["key", "value", "left_records", "right_records"]), summary


def compare(project, left_id, right_id):
    dirs = [verified(project, rid) for rid in (left_id, right_id)]
    reports = [json.loads((d/"quality.json").read_text(encoding="utf-8")) for d in dirs]
    if reports[0]["input_sha256"] == reports[1]["input_sha256"]:
        raise ValueError("دو نسخه از یک فایل، منبع مستقل محسوب نمی‌شوند. دو ورودی متفاوت انتخاب کنید.")
    ids = list(dict.fromkeys(i for report in reports for i in
                             [report["dataset"], report["provenance"], report["references"], report["parent_id"]] if i))
    params = dict(left=left_id, right=right_id, policy=POLICY,
                  table_hashes=[sha256_file(d/"row_audit.csv") for d in dirs])
    run = project.begin_run("dataset_overlap", asset_ids=ids, parameters=params)
    try:
        out = project.output_directory(run)
        tables = [read_csv(d/"row_audit.csv") for d in dirs]
        details, summary = overlaps(*tables)
        details.to_csv(out/"matches.csv", index=False, encoding="utf-8-sig")
        domains = pd.concat([read_csv(d/"domains.csv").assign(side=side)
                             for d, side in zip(dirs, ["A", "B"])], ignore_index=True)
        domains.to_csv(out/"domains.csv", index=False, encoding="utf-8-sig")
        params = dict(params, counts=summary, unknown_source_rows=[r["unknown_source"] for r in reports],
                      shared_domains=sorted(set(domains[domains.side.eq("A") & domains.observations.ne("0")].domain_id)
                                            & set(domains[domains.side.eq("B") & domains.observations.ne("0")].domain_id)))
        (out/"overlap.json").write_text(json.dumps(params, indent=2, ensure_ascii=False), encoding="utf-8")
        project.finish_run(run)
    except Exception as exc:
        project.finish_run(run, status="failed", error=str(exc))
        raise
    return run

