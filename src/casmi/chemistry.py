"""Masses, adducts, and tautomer-canonical InChIKey14.

The Kaggle scorer (RDKit 2026.03.3) canonicalises tautomers then compares
the first InChIKey block. We recompute that key ourselves and never trust
the shipped `inchikey14` column for matching or de-duplication.
"""

from __future__ import annotations

import re
from collections import Counter
from functools import lru_cache

import numpy as np
import pandas as pd

MASS = {
    "H": 1.00782503223,
    "C": 12.0,
    "N": 14.00307400443,
    "O": 15.99491461957,
    "F": 18.99840316273,
    "Na": 22.989769282,
    "P": 30.97376199842,
    "S": 31.9720711744,
    "Cl": 34.968852682,
    "K": 38.9637064864,
    "Br": 78.9183376,
    "I": 126.9044719,
}
ELECTRON = 0.000548579909

# atoms added/removed from M, charge sign, |z|
ADDUCT_ATOMS: dict[str, tuple[dict[str, int], int, int]] = {
    "[M+H]+": ({"H": 1}, +1, 1),
    "[M+Na]+": ({"Na": 1}, +1, 1),
    "[M+K]+": ({"K": 1}, +1, 1),
    "[M+NH4]+": ({"N": 1, "H": 4}, +1, 1),
    "[M+H-H2O]+": ({"H": -1, "O": -1}, +1, 1),
    "[M+H-2H2O]+": ({"H": -3, "O": -2}, +1, 1),
    "[M+2H]2+": ({"H": 2}, +1, 2),
    "[M-H]-": ({"H": -1}, -1, 1),
    "[M-H2O-H]-": ({"H": -3, "O": -1}, -1, 1),
    "[M+Cl]-": ({"Cl": 1}, -1, 1),
    "[M+HCOO]-": ({"C": 1, "H": 1, "O": 2}, -1, 1),
    "[M+CH3COO]-": ({"C": 2, "H": 3, "O": 2}, -1, 1),
    "[M-2H]2-": ({"H": -2}, -1, 2),
}

ADDUCTS = {
    k: (z, sum(MASS[e] * n for e, n in atoms.items()) - sign * z * ELECTRON)
    for k, (atoms, sign, z) in ADDUCT_ATOMS.items()
}

ALIASES = {
    "M+H": "[M+H]+",
    "M+Na": "[M+Na]+",
    "M+K": "[M+K]+",
    "M+NH4": "[M+NH4]+",
    "M-H": "[M-H]-",
    "M+Cl": "[M+Cl]-",
    "M+FA-H": "[M+HCOO]-",
    "M+Hac-H": "[M+CH3COO]-",
    "M-H2O+H": "[M+H-H2O]+",
    "M+H-H2O": "[M+H-H2O]+",
    "[M+FA-H]-": "[M+HCOO]-",
    "[M+Hac-H]-": "[M+CH3COO]-",
    "[M-H2O+H]+": "[M+H-H2O]+",
    "[M-2H2O+H]+": "[M+H-2H2O]+",
    "[M+H-2H2O]+": "[M+H-2H2O]+",
    "[M+CH3COOH-H]-": "[M+CH3COO]-",
    "[M+HCO2]-": "[M+HCOO]-",
    "[M+CH2O2-H]-": "[M+HCOO]-",
    "[M+HCOOH-H]-": "[M+HCOO]-",
}

FORMULA_RE = re.compile(r"([A-Z][a-z]?)(\d*)")

# Common analog mass shifts (Da) used for structure propagation.
ANALOG_SHIFTS = {
    "H2": 2.01565,
    "CH2": 14.01565,
    "O": 15.99491,
    "NH": 15.01090,
    "NH3": 17.02655,
    "H2O": 18.01056,
    "CO": 27.99491,
    "C2H4": 28.03130,
    "CH2O": 30.01056,
    "CH3OH": 32.02621,
    "CO2": 43.98983,
    "COOH": 43.98983,
    "pentose": 132.04226,
    "deoxyhexose": 146.05791,
    "hexose": 162.05282,
    "glucuronate": 176.03209,
}


def normalise_adduct(value) -> str | None:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return None
    s = str(value).strip().replace(" ", "")
    if not s or s.lower() in {"nan", "none"}:
        return None
    return ALIASES.get(s, s)


def adduct_delta(adduct: str | None) -> tuple[float, float] | None:
    """Return (|z|, delta) so that M = |z| * mz - delta, or None if unknown."""
    key = normalise_adduct(adduct)
    if key is None or key not in ADDUCTS:
        return None
    z, delta = ADDUCTS[key]
    return float(z), float(delta)


def neutral_mass_from_mz(mz: float, adduct: str | None) -> float:
    spec = adduct_delta(adduct)
    if spec is None or not np.isfinite(mz):
        return float("nan")
    z, delta = spec
    return z * float(mz) - delta


def add_neutral_mass(df: pd.DataFrame, mz_col: str = "precursor_mz", adduct_col: str = "adduct") -> pd.Series:
    key = df[adduct_col].map(normalise_adduct)
    z = key.map(lambda k: ADDUCTS[k][0] if k in ADDUCTS else np.nan)
    delta = key.map(lambda k: ADDUCTS[k][1] if k in ADDUCTS else np.nan)
    return z.astype(float) * df[mz_col].astype(float) - delta.astype(float)


def parse_formula(formula: str) -> Counter:
    counts: Counter = Counter()
    for el, n in FORMULA_RE.findall(str(formula)):
        if el:
            counts[el] += int(n) if n else 1
    return counts


def formula_mass(formula: str) -> float:
    counts = parse_formula(formula)
    return float(sum(MASS.get(el, 0.0) * n for el, n in counts.items()))


def ppm_error(observed: float, theoretical: float) -> float:
    if not np.isfinite(observed) or not np.isfinite(theoretical) or theoretical == 0:
        return float("nan")
    return (observed - theoretical) / theoretical * 1e6


def _rdkit():
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Descriptors, inchi, rdMolDescriptors
    from rdkit.Chem.MolStandardize import rdMolStandardize

    RDLogger.DisableLog("rdApp.*")
    return Chem, Descriptors, inchi, rdMolDescriptors, rdMolStandardize


@lru_cache(maxsize=1)
def _standardizers():
    _, _, _, _, rdMolStandardize = _rdkit()
    return (
        rdMolStandardize.LargestFragmentChooser(),
        rdMolStandardize.Uncharger(),
        rdMolStandardize.TautomerEnumerator(),
    )


def canonical_key14(smiles: str) -> str | None:
    """Tautomer-canonical InChIKey14 used by the competition scorer."""
    rec = standardise(smiles)
    return rec["key14_std"]


def standardise(smiles: str | None) -> dict:
    out = {
        "ok": False,
        "smiles_std": None,
        "key14_plain": None,
        "key14_std": None,
        "formula": None,
        "exact_mass": np.nan,
        "n_heavy": 0,
    }
    if smiles is None or (isinstance(smiles, float) and np.isnan(smiles)):
        return out
    Chem, Descriptors, inchi, rdMolDescriptors, _ = _rdkit()
    lfc, uncharger, tautomer = _standardizers()
    try:
        mol = Chem.MolFromSmiles(str(smiles))
        if mol is None:
            return out
        plain = inchi.MolToInchiKey(mol)
        out["key14_plain"] = plain[:14] if plain else None
        mol = lfc.choose(mol)
        mol = uncharger.uncharge(mol)
        mol = tautomer.Canonicalize(mol)
        key = inchi.MolToInchiKey(mol)
        if not key:
            return out
        out.update(
            ok=True,
            key14_std=key[:14],
            smiles_std=Chem.MolToSmiles(mol, isomericSmiles=False),
            formula=rdMolDescriptors.CalcMolFormula(mol),
            exact_mass=float(Descriptors.ExactMolWt(mol)),
            n_heavy=int(mol.GetNumHeavyAtoms()),
        )
    except Exception:
        return out
    return out


def morgan_fp_bits(smiles: str, n_bits: int = 2048, radius: int = 2) -> np.ndarray | None:
    Chem, *_ = _rdkit()
    from rdkit.Chem import rdFingerprintGenerator

    mol = Chem.MolFromSmiles(str(smiles))
    if mol is None:
        return None
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=radius, fpSize=n_bits)
    fp = gen.GetFingerprint(mol)
    arr = np.zeros((n_bits,), dtype=np.uint8)
    Chem.DataStructs.ConvertToNumpyArray(fp, arr)
    return arr


def tanimoto(a: np.ndarray, b: np.ndarray) -> float:
    inter = np.bitwise_and(a, b).sum()
    union = np.bitwise_or(a, b).sum()
    if union == 0:
        return 0.0
    return float(inter) / float(union)
