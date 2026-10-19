# External resources register

One row per resource. **Nothing goes into the pool or the submission until every column is filled and checked** against the competition **Rules** page. Entries below are starting points from public knowledge — all licence cells marked *verify* must be confirmed at the source.

| Resource | Used for | Priority | Licence (reported) | Allowed by Rules? | Version / date | Offline-attachable? | Status |
|---|---|---|---|---|---|---|---|
| COCONUT (natural products) | Candidate pool (c2/c3 tracks) | High | Reported open (CC0-type) — *verify* | *verify* | | Pool built offline → private Kaggle Dataset | |
| PubChem (**filtered subset only**) | Extra candidates by mass/formula | Medium | Free to reuse; some contributed records carry their own terms — *verify* | *verify* | | | |
| ChEBI | Small biological molecules | Medium | Reported CC BY 4.0 — *verify* | *verify* | | | |
| LIPID MAPS | Lipids | Optional | *verify* before any use | *verify* | | | |
| matchms / RDKit (software) | Spectral similarity, chemistry | High | Apache-2.0 / BSD — *verify* | n/a (software) | pin RDKit to the scorer's version | wheels attached or preinstalled | |
| Pretrained spectrum embeddings (e.g. DreaMS) | Week 6 test | Medium | **Check licence of the weights**, not only the code | *verify* | | weights as a Kaggle Dataset | |
| Public spectral libraries (GNPS, MassBank, …) | Coverage checks only | Optional | Mixed per sub-library — *verify* | *verify* | | | Training data already aggregate most of them |

## Checklist per source
- [ ] Publicly accessible without a private agreement
- [ ] Explicitly allowed by the competition Rules
- [ ] Licence compatible with the competition terms **and** with releasing a winning solution (the competition data may be non-commercial — verify)
- [ ] Version and download date recorded
- [ ] Attachable to the offline submission notebook as a Kaggle Dataset
- [ ] Marginal value measured in Week 4 (`reports/source_marginal_value.csv`): kept / tier-2 / dropped

Weeks: sources are *loaded* in Week 3 (`external/` folder, never committed) and *judged* in Week 4.
