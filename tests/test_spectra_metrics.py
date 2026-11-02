import numpy as np

from casmi.metrics import first_hit_rank, mrr_at_k, parse_prediction_field
from casmi.spectra import clean_peaks, cosine_similarity, entropy_similarity


def test_identical_spectra_cosine_is_one():
    mz = np.array([100.0, 150.0, 200.0])
    i = np.array([1.0, 0.4, 0.2])
    assert cosine_similarity(mz, i, mz, i) > 0.99
    assert entropy_similarity(mz, i, mz, i) > 0.99


def test_clean_drops_noise_and_above_precursor():
    mz = np.array([50.0, 100.0, 300.0])
    i = np.array([0.001, 1.0, 0.5])
    c_mz, c_i = clean_peaks(mz, i, precursor_mz=180.0, min_rel=0.01)
    assert 300.0 not in c_mz
    assert 50.0 not in c_mz
    assert 100.0 in c_mz


def test_mrr_and_parse():
    assert parse_prediction_field("CC;CCO;CCC") == ["CC", "CCO", "CCC"]
    ranks = [1, 2, None]
    assert abs(mrr_at_k(ranks) - (1 + 0.5 + 0) / 3) < 1e-9
    # ethanol should match itself at rank 1
    assert first_hit_rank(["CCO"], "LFQSCWFLJHTTHZ") == 1
