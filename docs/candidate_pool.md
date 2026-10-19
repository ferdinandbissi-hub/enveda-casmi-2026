# Candidate pool — notes (Week 3 deliverable, to complete)

## Identity convention
- Recipe used (`STD`): largest fragment → neutralise → tautomer-canonical → non-isomeric SMILES → InChIKey14 (`key14_std`). RDKit version: …
- Result of the recipe check on training structures (Week 3, section 2): matches given `inchikey14` for …% (plain) / …% (tautomer); …% of structures change identity.
- Given keys collapsing into one standard key: … → **folds and scoring use `key14_std`**.

## Composition
| Source | Structures | In training envelope | Added to pool |
|---|---|---|---|
| train | | | |
| coconut | | | |

Envelope (elements / heavy atoms / mass): …

## Findings
- External coverage of training structures (overall / per library — synthetic libraries expected lower): …
- Median / p90 / p99 window size at ± … ppm, per scenario (train only / external only / full): …
- True structure in window vs in pool (should be close): …
- Chemist's review (15 spectra): odd candidates, isomer density, near-duplicates that survived standardisation: …

## Limits and open points
- Scorer's exact canonicalisation and RDKit version **[verify on Evaluation page]**.
- Candidate recall for category 3 is 0 by construction (structure not in any source).
