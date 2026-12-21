"""Local, evidence-linked design support. No new-molecule potency estimator."""
from __future__ import annotations

from dataclasses import asdict, dataclass, replace
from functools import lru_cache
from hashlib import sha256
from html import escape
import io
import json
import math
from urllib.parse import urlsplit

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator

from . import __version__
from .chemistry import (
    attachment_environment, canonical, fragment_matches_source, heavy_atoms,
    molecule_svg, reconstruct, similarity, stable_id, standardize,
)


@dataclass(frozen=True)
class DecisionPolicy:
    protocol_version: str = "decision-support-0.3.0"
    max_query_heavies: int = 80
    max_variable_heavies: int = 8
    max_variable_ratio: float = 0.333333333334
    max_candidates: int = 250
    max_panel_rows: int = 100
    effect_threshold: float = 0.5
    min_publications: int = 2
    min_source_similarity: float = 0.6
    min_direction_fraction: float = 0.75

    def __post_init__(self):
        for name in ("max_query_heavies", "max_variable_heavies", "max_candidates", "max_panel_rows", "min_publications"):
            if isinstance(getattr(self, name), bool) or int(getattr(self, name)) != getattr(self, name) or getattr(self, name) < 1:
                raise ValueError("Invalid decision policy: " + name)
        if not 0 < self.max_variable_ratio <= 0.5:
            raise ValueError("Invalid variable-size ratio")
        if not 0 <= self.min_source_similarity <= 1 or not math.isfinite(self.effect_threshold) or self.effect_threshold <= 0:
            raise ValueError("Invalid similarity/effect threshold")
        if not 0.5 < self.min_direction_fraction <= 1:
            raise ValueError("Invalid direction fraction")


STATUS_FA = {
    "repeated_favorable": "اثر مطلوب تکرارشده در مقاله‌های مستقل",
    "repeated_unfavorable": "اثر نامطلوب تکرارشده در مقاله‌های مستقل",
    "conflicting": "شواهد متناقض",
    "limited": "پشتوانهٔ محدود",
    "no_consistent_large_shift": "بدون جهت اثر بزرگ و تکرارشده",
    "no_matching_evidence": "شاهد تغییر منطبق یافت نشد",
    "invalid_smiles": "ساختار نامعتبر یا خارج از دامنه",
    "duplicate_structure": "ساختار تکراری در فهرست",
    "unchanged_parent": "همان مولکول مرجع",
}
SUGGESTION_COLUMNS = [
    "suggestion_id", "candidate_structure_id", "candidate_smiles", "parent_smiles",
    "transformation", "query_constant", "environment_r2", "substrate",
    "substrate_basis", "status", "status_fa", "decision_eligible", "reason_fa",
    "n_pair_observations", "n_unique_pairs", "n_contexts", "n_publications",
    "n_unresolved_publication_observations", "n_scaffold_pairs",
    "observed_publication_median_delta", "observed_min_delta", "observed_max_delta",
    "n_favorable_publications", "n_unfavorable_publications",
    "n_favorable_observations", "n_unfavorable_observations",
    "max_source_similarity", "locality_supported", "n_local_publications", "n_local_favorable_publications",
    "alternative_path_conflict", "n_direct_pair_observations",
    "candidate_recorded_assays", "n_primary_checked_pairs", "n_pairs_with_reported_SE",
    "n_pairs_missing_uncertainty", "n_threshold_sensitive_pairs", "evidence_ids", "publication_ids",
]


def _plain(value) -> str:
    return "" if value is None or (isinstance(value, float) and math.isnan(value)) else str(value).strip()


def mapped_fragment(smiles: str) -> str:
    params = Chem.SmilesParserParams()
    params.removeHs = False
    mol = Chem.MolFromSmiles(smiles, params)
    if mol is None:
        raise ValueError("Invalid fragment")
    dummy = [a for a in mol.GetAtoms() if a.GetAtomicNum() == 0]
    if len(dummy) != 1:
        raise ValueError("Exactly one attachment point is required")
    dummy[0].SetAtomMapNum(1)
    dummy[0].SetIsotope(0)
    return Chem.MolToSmiles(mol, isomericSmiles=True)


@lru_cache(maxsize=1000)
def query_fragments(smiles: str, policy: DecisionPolicy = DecisionPolicy()) -> tuple:
    """mmpdb single cuts + its H cuts; require exact source reconstruction."""
    from mmpdblib.config import DEFAULT_FRAGMENT_OPTIONS
    from mmpdblib.fragment_algorithm import get_hydrogen_fragmentations
    from mmpdblib.fragment_records import make_fragment_record_from_smiles

    if not isinstance(smiles, str) or len(smiles) > 8192:
        raise ValueError("طول ورودی ساختاری خارج از دامنهٔ این نسخه است.")
    record = standardize(smiles)
    if record["structure_status"] != "ok" or record["heavy_atoms"] > policy.max_query_heavies:
        raise ValueError("ساختار معتبر و آلی با حداکثر %s اتم سنگین لازم است." % policy.max_query_heavies)
    normalized = record["smiles_standardized"]
    options = replace(DEFAULT_FRAGMENT_OPTIONS, num_cuts=1, cut_smarts="cut_all",
                      max_heavies=policy.max_query_heavies, max_rotatable_bonds=100,
                      salt_remover="<none>")
    fragmented = make_fragment_record_from_smiles(normalized, options.get_fragment_filter())
    if fragmented.errmsg:
        raise ValueError("Fragmentation failed: " + fragmented.errmsg)
    fragments = list(fragmented.fragmentations) + get_hydrogen_fragmentations(normalized, record["heavy_atoms"])
    out = set()
    for f in fragments:
        # Do not introduce mmpdb stereo up-enumerations as concrete designs.
        if f.enumeration_label != "N" or f.num_cuts != 1 or f.constant_num_heavies < 2:
            continue
        if f.variable_num_heavies > policy.max_variable_heavies or f.variable_num_heavies / record["heavy_atoms"] > policy.max_variable_ratio:
            continue
        try:
            constant, variable = mapped_fragment(f.constant_smiles), mapped_fragment(f.variable_smiles)
            if not fragment_matches_source(constant, variable, normalized)[0]:
                continue
            out.add((constant, variable, attachment_environment(constant)))
        except (ValueError, RuntimeError):
            continue
    return tuple(sorted(out))


def weld(constant: str, variable: str) -> str:
    try:
        return reconstruct(constant, variable)
    except (ValueError, RuntimeError):
        from mmpdblib.analysis_algorithms import weld_fragments
        result, _ = weld_fragments(constant.replace("[*:1]", "*"), variable)
        return canonical(result)


def prepare_decision_evidence(evidence: pd.DataFrame, source_audit: dict | None = None) -> pd.DataFrame:
    """Make a derived view; never change the frozen evidence or benchmark."""
    required = {"evidence_id", "pair_id", "target_id", "target_species", "assay_context_id",
                "smiles_a", "smiles_b", "transformation", "environment_r2", "delta_pIC50", "substrate"}
    if not required <= set(evidence):
        raise ValueError("Missing evidence columns: " + ", ".join(sorted(required - set(evidence))))
    frame = evidence.copy().fillna("")
    for column in ("publication_id", "publication_doi", "publication_title", "reference_url",
                   "scaffold_pair", "assay_description"):
        if column not in frame:
            frame[column] = ""
    frame = frame.drop_duplicates()
    if frame.evidence_id.duplicated().any():
        raise ValueError("Conflicting duplicate evidence IDs")
    frame["delta_pIC50"] = pd.to_numeric(frame.delta_pIC50, errors="raise")
    if not np.isfinite(frame.delta_pIC50).all():
        raise ValueError("Non-finite activity differences")
    frame["substrate_basis"] = "input_metadata_unverified"
    frame["primary_table_checked"] = False
    frame["reported_SE_available"] = False
    frame["threshold_sensitive"] = False
    frame["SE_delta_low"] = np.nan
    frame["SE_delta_high"] = np.nan
    # Only caller-supplied, reference-corpus audits are used. Confirm row/context/value identity.
    contexts = {}
    for case in (source_audit or {}).get("cases", []):
        if case.get("verification_status") != "verified_table_and_structure_mapping":
            continue
        found = frame[frame.evidence_id.eq(case["evidence_id"])]
        if len(found) != 1:
            continue
        idx, row = found.index[0], found.iloc[0]
        doi = _plain(row.publication_doi).lower()
        if doi != _plain(case.get("publication_doi")).lower() or row.assay_context_id != case.get("assay_context_id"):
            continue
        if any(not math.isclose(float(row.get("IC50_nM_" + side, -1)), 1000 * float(case["original_IC50_uM_" + side]), rel_tol=1e-8) for side in ("a", "b")):
            continue
        frame.loc[idx, "primary_table_checked"] = True
        substrate = case.get("verified_substrate", "unknown")
        if substrate not in ("", "unknown", "ambiguous_or_multiple"):
            key = (row.target_id, row.target_species, row.assay_context_id, doi)
            if key in contexts and contexts[key] != substrate:
                raise ValueError("Conflicting curated assay substrates")
            contexts[key] = substrate
        if case.get("reported_error_type") == "SE" and all("reported_SE_uM_" + s in case for s in ("a", "b")):
            a, b = [float(case["original_IC50_uM_" + s]) for s in ("a", "b")]
            ea, eb = [float(case["reported_SE_uM_" + s]) for s in ("a", "b")]
            if ea >= 0 and eb >= 0 and a > ea and b > eb:
                frame.loc[idx, ["reported_SE_available", "SE_delta_low", "SE_delta_high"]] = [
                    True, math.log10((a - ea) / (b + eb)), math.log10((a + ea) / (b - eb))]
        frame.loc[idx, "threshold_sensitive"] = case.get("threshold_status") == "threshold_sensitive"
    for (target, species, context, doi), substrate in contexts.items():
        mask = (frame.target_id.eq(target) & frame.target_species.eq(species)
                & frame.assay_context_id.eq(context) & frame.publication_doi.str.lower().eq(doi))
        frame.loc[mask, "substrate"] = substrate
        frame.loc[mask, "substrate_basis"] = "selected_source_assay_methods_checked"
    frame.loc[frame.substrate.eq(""), "substrate"] = "unknown"
    return frame


class EvidenceDesigner:
    def __init__(self, evidence: pd.DataFrame, activities: pd.DataFrame, target: str, species: str,
                 substrate: str | None = None, assay_context: str | None = None,
                 policy: DecisionPolicy = DecisionPolicy(), source_audit: dict | None = None):
        self.policy, self.target, self.species = policy, str(target), str(species)
        self.substrate, self.assay_context = substrate, assay_context
        prepared = prepare_decision_evidence(evidence, source_audit)
        mask = prepared.target_id.eq(target) & prepared.target_species.eq(species)
        if substrate is not None:
            mask &= prepared.substrate.eq(substrate)
        if assay_context is not None:
            mask &= prepared.assay_context_id.eq(assay_context)
        self.evidence = prepared[mask].sort_values("evidence_id").reset_index(drop=True)
        active_mask = activities.target_id.eq(target) & activities.target_species.eq(species)
        if assay_context is not None:
            active_mask &= activities.assay_context_id.eq(assay_context)
        self.activities = activities[active_mask].copy()
        # Keep the derived activity view in sync with checked assay-method metadata.
        # Otherwise a source-verified L-tyrosine assay could be incorrectly counted
        # as unrecorded because its frozen activity row still says "unknown".
        checked_contexts = prepared[
            prepared.target_id.eq(target) & prepared.target_species.eq(species)
            & prepared.substrate_basis.eq("selected_source_assay_methods_checked")
        ][["assay_context_id", "substrate"]].drop_duplicates()
        for row in checked_contexts.itertuples(index=False):
            self.activities.loc[self.activities.assay_context_id.eq(row.assay_context_id), "substrate"] = row.substrate
        oriented = []
        for row in self.evidence.to_dict("records"):
            a, b = row["transformation"].split(">>")
            for direction, start, end in [(1, a, b), (-1, b, a)]:
                r = row.copy()
                r.update(variable_from=mapped_fragment(start), variable_to=mapped_fragment(end),
                         orientation=direction, oriented_delta=direction * row["delta_pIC50"],
                         source_smiles=row["smiles_a" if direction == 1 else "smiles_b"],
                         product_smiles=row["smiles_b" if direction == 1 else "smiles_a"])
                if bool(row["reported_SE_available"]):
                    r["oriented_SE_delta_low"] = row["SE_delta_low"] if direction == 1 else -row["SE_delta_high"]
                    r["oriented_SE_delta_high"] = row["SE_delta_high"] if direction == 1 else -row["SE_delta_low"]
                else:
                    r["oriented_SE_delta_low"] = r["oriented_SE_delta_high"] = np.nan
                oriented.append(r)
        self.oriented = pd.DataFrame(oriented)
        self.rules = {}
        if len(self.oriented):
            for key, group in self.oriented.groupby(["variable_from", "environment_r2", "variable_to", "substrate"], sort=True):
                self.rules[key] = group.reset_index(drop=True)
        material = self.evidence.to_json(orient="records", double_precision=15)
        self.corpus_sha256 = sha256(material.encode()).hexdigest()

    def _summarize(self, group: pd.DataFrame, parent: str, candidate: str) -> dict:
        p = self.policy
        g = group.copy()
        # A missing publication is never counted as an independent paper.
        g["known_publication"] = g.publication_id.map(_plain)
        g["publication_unit"] = [
            pub if pub else "unresolved_assay:" + str(context)
            for pub, context in zip(g.known_publication, g.assay_context_id)
        ]
        paper = g.groupby("publication_unit", sort=True).oriented_delta.median()
        known_paper = g[g.known_publication.ne("")].groupby("known_publication", sort=True).oriented_delta.median()
        n_positive = int(g.oriented_delta.gt(p.effect_threshold).sum())
        n_negative = int(g.oriented_delta.lt(-p.effect_threshold).sum())
        positive_papers = int(known_paper.gt(p.effect_threshold).sum())
        negative_papers = int(known_paper.lt(-p.effect_threshold).sum())
        n_pubs = len(known_paper)
        conflict = bool(n_positive and n_negative)
        if conflict:
            status = "conflicting"
        elif n_pubs < p.min_publications:
            status = "limited"
        elif positive_papers >= p.min_publications and positive_papers / n_pubs >= p.min_direction_fraction:
            status = "repeated_favorable"
        elif negative_papers >= p.min_publications and negative_papers / n_pubs >= p.min_direction_fraction:
            status = "repeated_unfavorable"
        else:
            status = "no_consistent_large_shift"
        g["query_source_similarity"] = g.source_smiles.map(lambda x: similarity(parent, x))
        source_sim = float(g.query_source_similarity.max())
        locality = source_sim >= p.min_source_similarity
        local = g[g.query_source_similarity.ge(p.min_source_similarity) & g.known_publication.ne("")]
        local_papers = local.groupby("known_publication", sort=True).oriented_delta.median()
        n_local_positive = int(local_papers.gt(p.effect_threshold).sum())
        local_repeated = (n_local_positive >= p.min_publications
                          and n_local_positive / max(1, len(local_papers)) >= p.min_direction_fraction)
        substrate = str(g.iloc[0].substrate)
        known_substrate = substrate not in ("unknown", "ambiguous_or_multiple", "")
        eligible = status == "repeated_favorable" and local_repeated and known_substrate
        reasons = [STATUS_FA[status]]
        if not locality:
            reasons.append("شباهت به مولکول مبدأ شواهد کمتر از حد اکتشافی %.2f است" % p.min_source_similarity)
        if not known_substrate:
            reasons.append("سوبسترا حل‌نشده است")
        if n_pubs < p.min_publications:
            reasons.append("حداقل %s مقالهٔ مستقل موجود نیست" % p.min_publications)
        if locality and not local_repeated:
            reasons.append("پشتوانهٔ مطلوب تکرارشده در همسایه‌های محلی کافی نیست")
        missing_error = int((~g.reported_SE_available.astype(bool)).sum())
        if missing_error:
            reasons.append("خطای اندازه‌گیری برای همهٔ جفت‌ها گزارش نشده است")
        candidate_acts = self.activities[self.activities.smiles_standardized.eq(candidate)]
        candidate_acts = candidate_acts[candidate_acts.substrate.eq(substrate)]
        return dict(
            substrate=substrate, substrate_basis="|".join(sorted(set(g.substrate_basis))),
            status=status, status_fa=STATUS_FA[status], decision_eligible=bool(eligible), reason_fa="؛ ".join(reasons),
            n_pair_observations=len(g), n_unique_pairs=g.pair_id.nunique(), n_contexts=g.assay_context_id.nunique(),
            n_publications=n_pubs, n_unresolved_publication_observations=int(g.known_publication.eq("").sum()),
            n_scaffold_pairs=len(set(g.scaffold_pair) - {""}),
            observed_publication_median_delta=float(paper.median()),
            observed_min_delta=float(g.oriented_delta.min()), observed_max_delta=float(g.oriented_delta.max()),
            n_favorable_publications=positive_papers, n_unfavorable_publications=negative_papers,
            n_favorable_observations=n_positive, n_unfavorable_observations=n_negative,
            max_source_similarity=float(source_sim), locality_supported=bool(locality),
            n_local_publications=len(local_papers), n_local_favorable_publications=n_local_positive,
            alternative_path_conflict=False,
            n_direct_pair_observations=int((g.source_smiles.eq(parent) & g.product_smiles.eq(candidate)).sum()),
            candidate_recorded_assays=candidate_acts.assay_context_id.nunique(),
            n_primary_checked_pairs=int(g.primary_table_checked.astype(bool).sum()),
            n_pairs_with_reported_SE=int(g.reported_SE_available.astype(bool).sum()),
            n_pairs_missing_uncertainty=missing_error,
            n_threshold_sensitive_pairs=int(g.threshold_sensitive.astype(bool).sum()),
            evidence_ids="|".join(sorted(set(g.evidence_id))),
            publication_ids="|".join(sorted(set(g.known_publication) - {""})),
        )

    def generate(self, parent_smiles: str, requested_candidates: set[str] | None = None) -> dict:
        parent_record = standardize(parent_smiles)
        fragments = query_fragments(parent_smiles, self.policy)  # validates before returning anything
        parent = parent_record["smiles_standardized"]
        by_start = {}
        for key, group in self.rules.items():
            start, environment, end, substrate = key
            by_start.setdefault((start, environment), []).append((end, substrate, group))
        rows, links, seen = [], [], set()
        attempted = 0
        for constant, variable, environment in fragments:
            for end, substrate, group in by_start.get((variable, environment), []):
                attempted += 1
                try:
                    candidate = weld(constant, end)
                    result = standardize(candidate)
                    if result["structure_status"] != "ok":
                        continue
                    candidate = result["smiles_standardized"]
                    if candidate == parent or result["heavy_atoms"] > self.policy.max_query_heavies:
                        continue
                    if heavy_atoms(end) > self.policy.max_variable_heavies or heavy_atoms(end) / result["heavy_atoms"] > self.policy.max_variable_ratio:
                        continue
                    if not fragment_matches_source(constant, end, candidate)[0]:
                        continue
                except (ValueError, RuntimeError):
                    continue
                transformation = variable + ">>" + end
                key = (candidate, transformation, constant, substrate)
                if key in seen:
                    continue
                seen.add(key)
                suggestion = stable_id("|".join([parent, candidate, transformation, constant, substrate]), "design_")
                stats = self._summarize(group, parent, candidate)
                rows.append(dict(suggestion_id=suggestion, candidate_structure_id=result["structure_id"],
                                 candidate_smiles=candidate, parent_smiles=parent, transformation=transformation,
                                 query_constant=constant, environment_r2=environment, **stats))
                for r in group.to_dict("records"):
                    item = r.copy()
                    item.update(suggestion_id=suggestion, candidate_smiles=candidate,
                                oriented_delta_pIC50=item.pop("oriented_delta"))
                    links.append(item)
        suggestions = pd.DataFrame(rows, columns=SUGGESTION_COLUMNS)
        # Do not let an alternative fragmentation hide contradictory evidence for the same design.
        if len(suggestions):
            for _, group in suggestions.groupby(["candidate_structure_id", "substrate"], sort=True):
                if group.n_favorable_observations.sum() and group.n_unfavorable_observations.sum():
                    suggestions.loc[group.index, "decision_eligible"] = False
                    if len(group) > 1:
                        suggestions.loc[group.index, "alternative_path_conflict"] = True
                        suggestions.loc[group.index, "status"] = "conflicting"
                        suggestions.loc[group.index, "status_fa"] = STATUS_FA["conflicting"]
                        suggestions.loc[group.index, "reason_fa"] += "؛ مسیرهای منطبق این ساختار شواهد با جهت اثر متفاوت دارند"
        if len(suggestions):
            suggestions = suggestions.sort_values(
                ["decision_eligible", "n_publications", "max_source_similarity", "suggestion_id"],
                ascending=[False, False, False, True], kind="stable").reset_index(drop=True)
        total = len(suggestions)
        if requested_candidates is None:
            suggestions = suggestions.head(self.policy.max_candidates).copy()
        else:
            # Panel assessment must not silently miss a candidate because a general display cap was reached.
            suggestions = suggestions[suggestions.candidate_smiles.isin(requested_candidates)].copy()
        link_frame = pd.DataFrame(links, columns=list(dict.fromkeys(
            list(self.evidence.columns) + ["variable_from", "variable_to", "orientation", "source_smiles", "product_smiles",
            "oriented_SE_delta_low", "oriented_SE_delta_high", "suggestion_id", "candidate_smiles", "oriented_delta_pIC50"])))
        if len(link_frame):
            link_frame = link_frame[link_frame.suggestion_id.isin(suggestions.suggestion_id)].reset_index(drop=True)
        manifest = dict(
            software_version=__version__, policy=asdict(self.policy), target_id=self.target, target_species=self.species,
            substrate=self.substrate, assay_context=self.assay_context, corpus_sha256=self.corpus_sha256,
            evidence_observations_in_scope=len(self.evidence), parent_smiles=parent,
            generated_suggestion_rows_before_cap=total, displayed_suggestion_rows=len(suggestions),
            generated_unique_structures=int(suggestions.candidate_structure_id.nunique()),
            output_truncated=(requested_candidates is None and total > len(suggestions)),
            panel_candidate_filter_applied=requested_candidates is not None,
            matched_rule_attempts=attempted,
            decision_eligible_rows=int(suggestions.decision_eligible.sum()) if len(suggestions) else 0,
            potency_prediction_claimed=False, probability_calibrated=False,
            synthetic_accessibility_evaluated=False, prospective_validation=False,
            note="Observed effects describe source pairs, not the potency of generated molecules.",
        )
        from .decision_diagnostics import enrich_result
        return enrich_result({"suggestions": suggestions, "evidence": link_frame, "manifest": manifest}, self.policy)


def parse_panel(text_or_frame, policy: DecisionPolicy = DecisionPolicy()) -> pd.DataFrame:
    if isinstance(text_or_frame, pd.DataFrame):
        frame = text_or_frame.copy().fillna("")
    else:
        if len(str(text_or_frame)) > 2_000_000:
            raise ValueError("اندازهٔ CSV خارج از دامنهٔ این نسخه است.")
        try:
            frame = pd.read_csv(io.StringIO(str(text_or_frame)), dtype=str, keep_default_na=False)
        except (pd.errors.ParserError, pd.errors.EmptyDataError) as error:
            raise ValueError("CSV معتبر با ستون SMILES لازم است.") from error
    if "SMILES" not in frame:
        raise ValueError("ستون SMILES در فایل وجود ندارد.")
    if not 1 <= len(frame) <= policy.max_panel_rows:
        raise ValueError("فهرست باید بین ۱ و %s ردیف داشته باشد." % policy.max_panel_rows)
    if frame.SMILES.astype(str).str.len().gt(8192).any():
        raise ValueError("طول یک ساختار خارج از دامنهٔ این نسخه است.")
    if "candidate_id" not in frame:
        frame["candidate_id"] = ["candidate_%03d" % (i + 1) for i in range(len(frame))]
    frame["candidate_id"] = frame.candidate_id.map(_plain)
    if frame.candidate_id.eq("").any() or frame.candidate_id.duplicated().any():
        raise ValueError("شناسهٔ candidate_id باید پُر و در هر ردیف یکتا باشد.")
    return frame[["candidate_id", "SMILES"]].reset_index(drop=True)


def assess_panel(designer: EvidenceDesigner, parent_smiles: str, panel) -> dict:
    frame = parse_panel(panel, designer.policy)
    requested = {standardize(s)["smiles_standardized"] for s in frame.SMILES}
    result = designer.generate(parent_smiles, requested_candidates=requested)
    suggestions = result["suggestions"]
    parent = result["manifest"]["parent_smiles"]
    seen, rows = {}, []
    for row in frame.itertuples(index=False):
        rec = standardize(row.SMILES)
        item = dict(candidate_id=row.candidate_id, input_smiles=row.SMILES, candidate_smiles=rec["smiles_standardized"],
                    candidate_structure_id=rec["structure_id"], duplicate_of="", status="no_matching_evidence",
                    status_fa=STATUS_FA["no_matching_evidence"], decision_eligible=False, reason_fa="شاهد محلی منطبق برای این تغییر موجود نیست.",
                    suggestion_id="", substrate="", n_publications=0, n_pair_observations=0,
                    max_source_similarity=0.0, observed_publication_median_delta=np.nan, n_matching_strata=0)
        if rec["structure_status"] != "ok" or rec["heavy_atoms"] > designer.policy.max_query_heavies:
            item.update(status="invalid_smiles", reason_fa="ساختار نامعتبر یا خارج از دامنهٔ اندازه/عناصر این نسخه است.")
        elif rec["smiles_standardized"] == parent:
            item.update(status="unchanged_parent", reason_fa="ساختار پس از استانداردسازی با مولکول مرجع یکسان است.")
        elif rec["structure_id"] in seen:
            item.update(status="duplicate_structure", duplicate_of=seen[rec["structure_id"]],
                        reason_fa="این ساختار قبلاً در ردیف " + seen[rec["structure_id"]] + " وارد شده است.")
        else:
            seen[rec["structure_id"]] = row.candidate_id
            matches = suggestions[suggestions.candidate_structure_id.eq(rec["structure_id"])]
            if len(matches):
                # With multiple substrate strata, require a substrate selection before decisions.
                best = matches.sort_values(["decision_eligible", "n_publications", "max_source_similarity", "suggestion_id"],
                                           ascending=[False, False, False, True], kind="stable").iloc[0]
                item.update(best.to_dict())
                item["n_matching_strata"] = matches.substrate.nunique()
                if item["n_matching_strata"] > 1 and designer.substrate is None:
                    item.update(decision_eligible=False, reason_fa=item["reason_fa"] + "؛ چند سوبسترا موجود است؛ پیش از اولویت‌بندی یک سوبسترا انتخاب کنید.")
        if item["status"] in STATUS_FA:
            item["status_fa"] = STATUS_FA[item["status"]]
        rows.append(item)
    assessed = pd.DataFrame(rows)
    result["panel"] = assessed
    result["manifest"]["panel_rows"] = len(frame)
    result["manifest"]["panel_sha256"] = sha256(frame.to_csv(index=False).encode()).hexdigest()
    from .decision_diagnostics import enrich_result
    return enrich_result(result, designer.policy)


@lru_cache(maxsize=1000)
def _count_fp(smiles: str):
    return rdFingerprintGenerator.GetMorganGenerator(radius=2, includeChirality=True).GetSparseCountFingerprint(Chem.MolFromSmiles(smiles))


def count_similarity(a: str, b: str) -> float:
    """Diversity uses feature multiplicities; bit-vector identity is not identity."""
    return float(DataStructs.TanimotoSimilarity(_count_fp(a), _count_fp(b)))


def choose_shortlist(panel: pd.DataFrame, budget: int, mode: str = "support") -> pd.DataFrame:
    if mode not in ("support", "explore") or not isinstance(budget, int) or isinstance(budget, bool) or not 1 <= budget <= 20:
        raise ValueError("Invalid shortlist mode/budget")
    frame = panel.copy()
    if frame.empty:
        return frame.assign(selection_order=pd.Series(dtype=int), selection_reason_fa=pd.Series(dtype=str))
    if mode == "support":
        frame = frame[frame.decision_eligible.eq(True)].copy()
        frame["tier"] = 0
    else:
        frame = frame[frame.status.isin(["conflicting", "limited", "no_consistent_large_shift", "repeated_favorable", "repeated_unfavorable"])].copy()
        # Explicit heuristic: resolve conflicting evidence first, then sparse evidence.
        frame["tier"] = frame.status.map({"conflicting": 0, "limited": 1, "no_consistent_large_shift": 2,
                                         "repeated_favorable": 3, "repeated_unfavorable": 4})
    frame = frame.sort_values(["tier", "n_publications", "max_source_similarity", "candidate_id"],
                              ascending=[True, False, False, True], kind="stable").drop_duplicates("candidate_structure_id")
    selected = []
    while len(frame) and len(selected) < budget:
        best_tier = frame.tier.min()
        options = frame[frame.tier.eq(best_tier)].copy()
        if selected:
            options["diversity_similarity"] = options.candidate_smiles.map(
                lambda s: max(count_similarity(s, old["candidate_smiles"]) for old in selected))
            options = options.sort_values(["diversity_similarity", "n_publications", "candidate_id"],
                                          ascending=[True, False, True], kind="stable")
        item = options.iloc[0].to_dict()
        item["selection_order"] = len(selected) + 1
        item["selection_mode"] = mode
        item["selection_reason_fa"] = (
            "پشتوانهٔ مطلوب تکرارشده، سوبسترای مشخص و پوشش شباهت؛ تنوع ساختاری در انتخاب‌های بعدی لحاظ شد."
            if mode == "support" else
            "انتخاب اکتشافی برای بررسی تناقض یا کمبود شواهد؛ این انتخاب وعدهٔ افزایش فعالیت یا یادگیری بهینه نیست.")
        selected.append(item)
        frame = frame[frame.candidate_structure_id.ne(item["candidate_structure_id"])]
    return pd.DataFrame(selected).drop(columns=["tier"], errors="ignore") if selected else panel.iloc[:0].assign(
        selection_order=pd.Series(dtype=int), selection_reason_fa=pd.Series(dtype=str))


def safe_csv(frame: pd.DataFrame) -> bytes:
    exported = frame.copy()
    for column in exported.select_dtypes(include=["object", "string"]):
        exported[column] = exported[column].map(
            lambda v: "'" + v if isinstance(v, str) and v.lstrip().startswith(("=", "+", "-", "@", "\t", "\r")) else v)
    return exported.to_csv(index=False).encode("utf-8-sig")


def _safe_link(url: str) -> str:
    try:
        parsed = urlsplit(url)
        if parsed.scheme in ("https", "http") and parsed.netloc:
            return '<a rel="noopener noreferrer" href="%s">منبع</a>' % escape(url, quote=True)
    except ValueError:
        pass
    return ""


def decision_html(result: dict, shortlist: pd.DataFrame | None = None) -> bytes:
    from .decision_diagnostics import coverage_html, checks_html
    manifest, suggestions = result["manifest"], result["suggestions"]
    content = ['<!doctype html><html lang="fa" dir="rtl"><meta charset="utf-8"><title>گزارش طراحی مستند</title>',
               '<meta name="viewport" content="width=device-width,initial-scale=1"><style>body{font:16px Tahoma,Arial;line-height:1.8;max-width:1100px;margin:35px auto;padding:15px;color:#183a4b;background:#f6f9fb}table{border-collapse:collapse;width:100%;font-size:13px;background:white}td,th{border:1px solid #ccdbe1;padding:9px;overflow-wrap:anywhere}code{direction:ltr;unicode-bidi:embed;overflow-wrap:anywhere}.card{background:white;border:1px solid #ccdbe1;border-radius:12px;padding:18px;margin:15px 0}svg{max-width:100%}pre{white-space:pre-wrap;overflow-wrap:anywhere}summary{cursor:pointer;color:#146179}</style>',
               '<h1>گزارش پیشنهاد تغییر و انتخاب مولکول</h1>',
               '<p>اثرات عددی، مشاهدات جفت‌های منبع هستند و فعالیت مولکول پیشنهادی را پیش‌بینی نمی‌کنند. برچسب پشتوانه احتمال یا اطمینان کالیبره‌شده نیست. قابلیت سنتز و ایمنی بررسی نشده‌اند.</p>',
               '<p>تارگت: %s · گونه: %s · سوبسترای انتخابی: %s</p>' % tuple(
                   escape(str(manifest.get(k) or "همه؛ تفکیک‌شده")) for k in ("target_id", "target_species", "substrate")),
               '<div class="card"><h2>مولکول مرجع</h2>' + molecule_svg(manifest["parent_smiles"]) + '</div>']
    content.append(coverage_html(result))
    if "panel" in result:
        columns = ["candidate_id", "diagnosis_fa", "status_fa", "substrate", "n_publications", "diagnosis_detail_fa", "next_action_fa"]
        table = result["panel"][[c for c in columns if c in result["panel"]]].rename(columns={
            "candidate_id": "نام مولکول", "status_fa": "وضعیت شواهد", "substrate": "سوبسترا",
            "n_publications": "مقاله‌های مجزا", "diagnosis_fa": "نتیجهٔ بررسی", "diagnosis_detail_fa": "توضیح", "next_action_fa": "اقدام بعدی"})
        content.extend(['<h2>ارزیابی فهرست ورودی</h2>', table.to_html(index=False, escape=True, na_rep="—")])
        content.append('<details><summary>علت و شروط هر نامزد ورودی</summary>')
        for row in result["panel"].to_dict("records"):
            content.append('<div class="card"><h3>' + escape(str(row["candidate_id"])) + '</h3>' + checks_html(row) + '</div>')
        content.append('</details>')
    if shortlist is not None:
        if manifest.get("shortlist", {}).get("mode") == "explore":
            content.append('<p>این فهرست برای بررسی تناقض و کمبود شواهد انتخاب شده است؛ انتخاب اکتشافی، توصیهٔ بهبود فعالیت نیست.</p>')
        if shortlist.empty:
            content.extend(['<h2>فهرست کوتاه</h2><p>مورد واجد شروط این هدف انتخاب پیدا نشد.</p>'])
        else:
            table = shortlist[["selection_order", "candidate_id", "status_fa", "selection_reason_fa"]].rename(columns={
                "selection_order": "ترتیب", "candidate_id": "نام مولکول", "status_fa": "وضعیت شواهد", "selection_reason_fa": "دلیل انتخاب"})
            content.extend(['<h2>فهرست کوتاه</h2>', table.to_html(index=False, escape=True, na_rep="—")])
    for row in suggestions.to_dict("records"):
        content.append('<div class="card"><h2>%s</h2>%s<p><code>%s</code></p><p>%s</p><p>سوبسترا: %s · مقاله‌های مستقل: %s · شاهد جفت: %s</p>' % (
            escape(row["status_fa"]), molecule_svg(row["candidate_smiles"], row["query_constant"]),
            escape(row["transformation"]), escape(row["reason_fa"]), escape(row["substrate"]),
            row["n_publications"], row["n_pair_observations"]))
        if "panel" not in result:
            content.append(checks_html(row))
        content.append('<p>اختلاف مشاهده‌شده در منابع، واحد pIC50: میانهٔ مقاله‌ها %.3f؛ کمینه %.3f؛ بیشینه %.3f.</p>' % (
            row["observed_publication_median_delta"], row["observed_min_delta"], row["observed_max_delta"]))
        link_frame = result["evidence"]
        if len(link_frame):
            subset = link_frame[link_frame.suggestion_id.eq(row["suggestion_id"])]
            content.append('<details><summary>شواهد و منابع این پیشنهاد</summary><ul>')
            for e in subset.to_dict("records"):
                content.append('<li>%s · آزمون: %s · ΔpIC50 مشاهده‌شده در جهت پیشنهاد: %.4f · %s</li>' % (
                    escape(_plain(e.get("publication_doi") or e.get("publication_id"))),
                    escape(str(e["assay_context_id"])), e["oriented_delta_pIC50"],
                    _safe_link(_plain(e.get("reference_url")))))
            content.append('</ul></details>')
        content.append('</div>')
    if suggestions.empty:
        content.append('<p>برای این انتخاب، پیشنهاد دارای شاهد محلی منطبق یافت نشد.</p>')
    content.extend(['<details><summary>تنظیمات و ردیابی اجرا</summary><pre dir="ltr">' + escape(json.dumps(manifest, ensure_ascii=False, indent=2)) + '</pre></details></html>'])
    return "\n".join(content).encode("utf-8")
