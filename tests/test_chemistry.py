from casmi.chemistry import (
    canonical_key14,
    formula_mass,
    normalise_adduct,
    neutral_mass_from_mz,
    ppm_error,
)


def test_adduct_aliases():
    assert normalise_adduct("[M-H2O+H]+") == "[M+H-H2O]+"
    assert normalise_adduct("[M+CH2O2-H]-") == "[M+HCOO]-"
    assert normalise_adduct("[M-2H2O+H]+") == "[M+H-2H2O]+"


def test_protonated_caffeine_mass():
    # C8H10N4O2 exact mass ~194.0804; [M+H]+ ~195.0877
    M = formula_mass("C8H10N4O2")
    assert abs(M - 194.080376) < 1e-3
    mz = 195.08765
    rec = neutral_mass_from_mz(mz, "[M+H]+")
    assert abs(ppm_error(rec, M)) < 5


def test_glucose_tautomers_share_key():
    # Competition worked example: connectivity of glucose is WQZGKKKJIJFFOK
    a = canonical_key14("OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O")
    b = canonical_key14("C(C1C(C(C(C(O1)O)O)O)O)O")
    assert a == b
    assert a == "WQZGKKKJIJFFOK"
