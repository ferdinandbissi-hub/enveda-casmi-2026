# Method (Ferdinand branch)

This is a **retrieval + ranking** pipeline, not a de novo SMILES generator. Community write-ups of competitive CASMI 2026 solutions converge on the same idea: get the true structure into a short list, then separate isomers.

## Channels

1. **Exact library search (category 1)**  
   Filter the training spectral library to a tight precursor window (±10 ppm) and the same adduct, then score **entropy similarity**, **cosine**, and **modified cosine**. Hits are merged per tautomer-canonical InChIKey14.

2. **Analog propagation (harder categories)**  
   Search a wider mass window (~180 Da). Spectrally similar references whose mass gap matches a known biochemical shift (CH₂, H₂O, hexose, …) transfer structural evidence to nearby candidates.

3. **Mass / formula fill (category 2)**  
   Consensus neutral mass (median over the molecule's spectra) retrieves other training structures in the same ppm window so isomers without a public spectrum still enter the top 25.

4. **Canonical identity**  
   Every SMILES is standardised (largest fragment → uncharge → tautomer canonicalise → non-isomeric SMILES → InChIKey14). This matches the scorer and avoids wasting slots on tautomer duplicates.

## What this does *not* claim

Winning is not guaranteed. Category-3 (structures in no database) is unsolved by retrieval alone. A later HistGBM / in-silico-fragmentation reranker on a same-formula isomer panel is the highest-leverage upgrade; the code is structured so that ranker can replace `blend_score`.

## Local validation

`python -m casmi.cli validate` reports MRR@25 on held-out training molecules:

- **c1**: the molecule's own reference spectra remain in the library  
- **c2**: all spectra of that InChIKey14 are hidden; only mass/analog evidence remains  

Do not tune on the public `test.parquet`. It is a training-set placeholder and leaks labels.
