# MS/MS glossary (for the whole team)

Short, practical definitions of the terms used in this project. Where a convention depends on the dataset, check the competition **Data** page and the Week 2 audit.

## The measurement

- **Mass spectrometry (MS)** – measures ions by their mass-to-charge ratio (m/z).
- **LC-MS/MS** – a liquid chromatography (LC) step separates compounds in time; each eluting ion is then analysed by tandem MS.
- **MS/MS (tandem MS)** – a *precursor ion* is selected, fragmented, and the resulting *fragment ions* form the MS/MS spectrum.
- **m/z** – mass-to-charge ratio of an ion. It is **not** the molecular mass unless the charge is 1 *and* the adduct mass is subtracted.
- **Precursor ion** (`precursor_mz`) – the ion selected before fragmentation.
- **Peak** – a signal at one m/z; its **intensity** (`ms2_normalized_intensities`) is relative to the other peaks of the spectrum.
- **Collision energy** (`collision_energy_ev`) – energy used to fragment the precursor. Low energy: few fragments, precursor often still visible. High energy: many small fragments. The same molecule can therefore give quite different spectra.
- **Ionisation mode** – positive (cations such as `[M+H]+`) or negative (anions such as `[M-H]-`).
- **Instrument type** (`instrument_type`) – the type of mass spectrometer (e.g. timsTOF, Orbitrap, QTOF). It affects mass accuracy and fragmentation patterns, which is why train libraries measured on the *test* instrument type are the most representative for validation.

## Masses and adducts

- **Monoisotopic (exact) mass** – mass computed with the most abundant isotope of each element (¹²C, ¹H, ¹⁶O, ¹⁴N…). All masses in this project are monoisotopic.
- **Adduct** – how the neutral molecule M became an ion: `[M+H]+` (gained a proton), `[M-H]-` (lost a proton), `[M+Na]+`, `[M+NH4]+`, `[M+H-H2O]+`, …
- **Neutral mass from m/z** – `M = |z| × (m/z) − Δadduct`, where Δadduct includes the electron mass.
  - `[M+H]+`: Δ = +1.007276 · `[M-H]-`: Δ = −1.007276 · `[M+Na]+`: Δ = +22.989221 · `[M+NH4]+`: Δ = +18.033826 · `[M+H-H2O]+`: Δ = −17.003289
  - Example: caffeine (C₈H₁₀N₄O₂), M = 194.080376 → `[M+H]+` m/z = 195.087652.
- **ppm error** – `(measured − theoretical) / theoretical × 10⁶`. Mass tolerances for candidate search are expressed in ppm.
- **Molecular formula** – count of each element (e.g. C₈H₁₀N₄O₂). It can often be inferred from an accurate precursor mass (plus isotope pattern).
- **Isomers** – different structures with the **same formula and the same mass**. The precursor mass alone cannot separate them; the fragment pattern is what discriminates. This is the core difficulty of the competition.

## Fragmentation

- **Fragmentation** – bond breaking/rearrangement of the precursor, producing fragment ions.
- **Neutral loss** – the difference *precursor m/z − fragment m/z* (singly charged), i.e. the mass of the piece that left as a neutral. Common ones:
  H₂O 18.0106 · NH₃ 17.0265 · CO 27.9949 · CO₂ 43.9898 · HCOOH 46.0055 · hexose (glycoside sugar) 162.0528 · deoxyhexose 146.0579 · pentose 132.0423 · glucuronic acid 176.0321.
  A neutral loss is a *hint* about a functional group or sugar unit, not proof of a structure.
- **Fragment ion vs neutral loss** – the same event can be read from either side; the two views are linked by the precursor mass.

## Structures and identifiers

- **SMILES** – text notation of a structure (`normalized_smiles` = the dataset's standardised form). Many different SMILES strings can describe the same molecule.
- **InChI / InChIKey** – standard identifier and its 27-character hash `AAAAAAAAAAAAAA-BBBBBBBBFV-P`.
- **InChIKey14 (`inchikey14`)** – the first block (14 characters): the **2D connectivity** (skeleton) without stereochemistry. The competition scores structures at this level (see the Evaluation page); two stereoisomers share the same InChIKey14.
- **Tautomers** – isomers that interconvert by moving a proton (e.g. keto/enol). Their plain InChIKeys can differ; the scorer reportedly canonicalises tautomers first, so we must canonicalise the same way (see Week 2 audit).
- **Stereochemistry** – 3D arrangement (R/S, E/Z). Not evaluated here.

## Libraries and similarity

- **Spectral library / reference spectrum** – a collection of spectra measured for known structures (`ingest_lib` tells the source of each training spectrum).
- **Spectral similarity (cosine)** – compares two spectra through their matched peaks and intensities; the basis of library search.
- **Candidate generation** – building the list of plausible structures for a molecule (by mass/formula, from structure databases or similar structures).
- **Ranking** – ordering the candidates; only the top 25 are scored.

## The metric

- **MRR@25** – for each molecule, 1 / (rank of the correct structure among the 25 predictions), or 0 if it is absent; averaged over molecules. Rank 1 → 1.0, rank 2 → 0.5, rank 5 → 0.2.
- **Recall@k** – fraction of molecules whose correct structure is within the top k.

## The three categories of test molecules

1. **Known structure, spectrum in a public library** – can often be found by spectral search.
2. **Known structure, no public spectrum** – the structure exists in databases, so it can be a candidate, but there is no reference spectrum to match.
3. **Truly novel** – the structure is in no database we use; it must be proposed by analogy or reasoning.

## Essential idea

An MS/MS spectrum is an experimental measurement. The task is to use its peaks and metadata to **propose and rank plausible structures** — at the molecule level, aggregating all the spectra of that molecule.

```
MS/MS spectrum → preprocessing → feature representation → candidate generation → candidate ranking → molecular structure → MRR@25
```
