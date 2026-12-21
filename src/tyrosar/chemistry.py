from __future__ import annotations

from functools import lru_cache
from hashlib import sha256
import math

from rdkit import Chem, DataStructs
from rdkit.Chem import AllChem, Draw, rdFingerprintGenerator, rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Scaffolds import MurckoScaffold

COUNTERIONS = {"[Na+]", "[K+]", "[Li+]", "[Cl-]", "[Br-]", "[I-]", "[Ca+2]", "[Mg+2]"}
ALLOWED_ATOMS = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 34, 35, 53}


def stable_id(value: str, prefix: str = "") -> str:
    return prefix + sha256(value.encode("utf-8")).hexdigest()[:20]


def canonical(smiles: str) -> str:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError("Invalid SMILES")
    return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)


@lru_cache(maxsize=20000)
def standardize(smiles: str) -> dict:
    """Conservative parent selection; preserve charge, isotopes and stereo."""
    result = {"smiles_original": str(smiles), "smiles_standardized": "", "structure_id": "",
              "structure_status": "invalid_smiles", "standardization_notes": "",
              "heavy_atoms": 0, "scaffold_smiles": ""}
    mol = Chem.MolFromSmiles(str(smiles))
    if mol is None:
        return result
    mol = rdMolStandardize.Cleanup(mol)
    fragments = list(Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True))
    notes = []
    if len(fragments) > 1:
        organic = [m for m in fragments if any(a.GetAtomicNum() == 6 for a in m.GetAtoms())]
        if len(organic) != 1:
            result["structure_status"] = "multiple_organic_components_or_inorganic"
            return result
        others = [m for m in fragments if m is not organic[0]]
        other_smiles = [Chem.MolToSmiles(m, isomericSmiles=True) for m in others]
        if not all(s in COUNTERIONS for s in other_smiles):
            result["structure_status"] = "unresolved_multicomponent_structure"
            return result
        mol = organic[0]
        notes.append("removed_counterions:" + ";".join(sorted(other_smiles)))
    if any(a.GetAtomicNum() not in ALLOWED_ATOMS for a in mol.GetAtoms()):
        result["structure_status"] = "unsupported_element_or_metal"
        return result
    if sum(a.GetAtomicNum() == 6 for a in mol.GetAtoms()) < 2:
        result["structure_status"] = "outside_organic_small_molecule_scope"
        return result
    normalized = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
    if normalized != str(smiles):
        notes.append("canonical_or_functional_group_normalization")
    scaffold = MurckoScaffold.GetScaffoldForMol(mol)
    result.update(smiles_standardized=normalized, structure_id=stable_id(normalized, "mol_"),
                  structure_status="ok", standardization_notes="|".join(notes),
                  heavy_atoms=mol.GetNumHeavyAtoms(),
                  scaffold_smiles=Chem.MolToSmiles(scaffold, isomericSmiles=True))
    return result


def pic50_from_nm(value: float) -> float:
    value = float(value)
    if not math.isfinite(value) or value <= 0:
        raise ValueError("IC50_nM must be finite and positive")
    return 9.0 - math.log10(value)


def potency_effect(ic50_a_nm: float, ic50_b_nm: float) -> tuple[float, float]:
    delta = pic50_from_nm(ic50_b_nm) - pic50_from_nm(ic50_a_nm)
    return delta, 10.0 ** delta


@lru_cache(maxsize=20000)
def fingerprint(smiles: str, radius: int = 2, bits: int = 2048, chirality: bool = True):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError("Invalid SMILES")
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=radius, fpSize=bits, includeChirality=chirality)
    return gen.GetFingerprint(mol)


def similarity(a: str, b: str, radius: int = 2, bits: int = 2048, chirality: bool = True) -> float:
    return float(DataStructs.TanimotoSimilarity(fingerprint(a, radius, bits, chirality),
                                               fingerprint(b, radius, bits, chirality)))


@lru_cache(maxsize=30000)
def heavy_atoms(smiles: str) -> int:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError("Invalid fragment SMILES")
    return sum(a.GetAtomicNum() > 1 for a in mol.GetAtoms())


@lru_cache(maxsize=30000)
def attachment_environment(constant_smiles: str, radius: int = 2) -> str:
    mol = Chem.MolFromSmiles(constant_smiles)
    if mol is None:
        return ""
    centers = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 0]
    if len(centers) != 1:
        return ""
    root = centers[0]
    atoms = {root}
    frontier = {root}
    for _ in range(radius + 1):
        frontier = {n.GetIdx() for i in frontier for n in mol.GetAtomWithIdx(i).GetNeighbors()} - atoms
        atoms.update(frontier)
    return Chem.MolFragmentToSmiles(mol, sorted(atoms), rootedAtAtom=root,
                                     canonical=True, isomericSmiles=True)


def reconstruct(constant_smiles: str, variable_smiles: str) -> str:
    params = Chem.SmilesParserParams()
    params.removeHs = False
    combined = Chem.MolFromSmiles(constant_smiles + "." + variable_smiles, params)
    if combined is None:
        raise ValueError("Cannot parse MMP fragments")
    mol = Chem.molzip(combined)
    Chem.SanitizeMol(mol)
    mol = Chem.RemoveHs(mol)
    return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)


def fragment_matches_source(constant_smiles: str, variable_smiles: str, source_smiles: str) -> tuple[bool, str]:
    """Require an exact stereo-preserving match; try mmpdb's own closure welding if needed."""
    expected = canonical(source_smiles)
    try:
        if reconstruct(constant_smiles, variable_smiles) == expected:
            return True, "rdkit_molzip"
    except Exception:
        pass
    try:
        from mmpdblib.analysis_algorithms import weld_fragments
        smiles, mol = weld_fragments(constant_smiles.replace("[*:1]", "*"), variable_smiles)
        if canonical(smiles) == expected:
            return True, "mmpdb_closure_welding"
    except Exception:
        pass
    return False, "exact_reconstruction_failed"


def molecule_svg(smiles: str, constant_smiles: str = "", size: tuple[int, int] = (420, 300)) -> str:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return ""
    AllChem.Compute2DCoords(mol)
    highlight = []
    if constant_smiles:
        core = Chem.MolFromSmiles(constant_smiles)
        if core is not None:
            edit = Chem.RWMol(core)
            for i in sorted((a.GetIdx() for a in core.GetAtoms() if a.GetAtomicNum() == 0), reverse=True):
                edit.RemoveAtom(i)
            core = edit.GetMol()
            # Ignore dangling aromatic valences in a query, but retain atom/bond identities.
            try:
                Chem.SanitizeMol(core)
                match = mol.GetSubstructMatch(core, useChirality=False)
                if match:
                    highlight = [i for i in range(mol.GetNumAtoms()) if i not in match]
            except Exception:
                pass
    drawer = Draw.rdMolDraw2D.MolDraw2DSVG(*size)
    drawer.drawOptions().addStereoAnnotation = True
    drawer.DrawMolecule(mol, highlightAtoms=highlight)
    drawer.FinishDrawing()
    return drawer.GetDrawingText()
