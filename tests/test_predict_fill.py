import numpy as np
import pandas as pd

from casmi.predict import format_smiles_field
from casmi.rank import Candidate, mass_fill


def test_format_pads_with_distinct_smiles():
    out = format_smiles_field([Candidate(smiles="CCO", key14="A", score=1.0)], k=25).split(";")
    assert len(out) == 25 and len(set(out)) == 25


def test_mass_fill_keeps_closest_and_respects_exclusion():
    structs = pd.DataFrame(
        {
            "smiles": ["a", "b", "c"],
            "key14_std": ["KA", "KB", "KC"],
            "exact_mass": [200.00000, 200.00010, 200.00100],
        }
    )
    store: dict = {}
    mass_fill(store, structs, 200.0, ppm=10.0, top_n=1, exclude_keys={"KA"})
    assert list(store) == ["KB"]
