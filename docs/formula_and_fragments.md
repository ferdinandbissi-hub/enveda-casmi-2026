# Formula inference and fragment consistency — notes (Week 4 deliverable, to complete)

## 1. Isotope pattern
- Share of spectra with the precursor peak: …% · with the precursor+¹³C peak: …% → verdict: usable / not usable. **Decision:** …

## 2. Formula enumeration (± … ppm)
| Mass bin | True formula found (mass only / with rules) | Median formulas (mass only / rules) |
|---|---|---|
| <200 | | |
| 200–400 | | |
| 400–600 | | |
| >600 | | |

Rules kept / loosened (they must not remove the true formula): …

## 3. Consensus neutral mass
- |ppm| single spectrum vs consensus (median / p90 / p99): …
- Test grouping column used: … (**confirmed on the Data page?** yes/no) · groups with large spread (suspect adduct labels): …

## 4. Fragment ↔ formula consistency
- Fragment accuracy measured on true formulas: robust sigma … ppm → `FRAG_PPM` = …
- Expected MRR@25 (ceiling, true structure always in pool): random … · mass only … · fragments … · fragments then mass …
- Isomers always tie (score depends on formula only). **GO / NO-GO as Week 5 ranker feature:** …

## 5. Pool expansion
| Source | Marginal coverage | Window inflation | Decision |
|---|---|---|---|
| | | | |

Thresholds used (write them down): marginal coverage ≥ … pts and inflation ≤ …×.
