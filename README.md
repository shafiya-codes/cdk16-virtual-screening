# CDK16 natural-product virtual screening

Companion repository for:

> Sakina S. *Virtual Screening and ADMET Profiling of Natural-Product-Like Compounds as Putative CDK16 Binders.*
> Clinical & Molecular Biomedicine 1(2):38-44, 2026. https://doi.org/10.53295/cmb.v1.i2.100010

An exploratory structure-based workflow on human CDK16 (PDB 5G6V, chain A, residues 162-474). Results are
**computational hypotheses, not validated inhibitors** (see "Limitations").

## Workflow

| Stage | Tool | Compounds |
|---|---|---|
| ZINC15 natural-product library | ZINC15 | ~90,000 |
| Physicochemical filters (Lipinski, Ghose, PAINS) | ADMETlab3.0 | ~32,000 |
| Blind docking | InstaDock v1.0 (grid 66 x 67 x 82 A, centre 26.142, 48.697, 45.302) | top 100 |
| ADMET / PAINS / solubility | SwissADME, ADMETlab 3.0 | 14 |
| Activity spectra (context only) | PASS Online | 14 |
| Interaction analysis | Discovery Studio | 2 |
| 100 ns MD (apo + 2 complexes) | GROMACS 2022, CHARMM36m, CGenFF 2.5.1, TIP3P | 2 |

Compounds taken to MD: ZINC04235972 and ZINC02160262.

## Repository contents

```
data/        Tables transcribed from the paper (docking, ADMET, physicochemical)
scripts/     analyze_tables.py - recomputes pKi / heavy-atom counts, plots docking vs LE and DILI
protocols/   GROMACS .mdp files and a run script (TEMPLATES reconstructed from the Methods)
results/     Generated figures and summary table
```

## Quick start

```bash
pip install -r requirements.txt
python scripts/analyze_tables.py
```

## What is and is not here

- `data/` holds only values **reported in the paper's tables** (13 of the top-100 docking hits, the 14 ADMET-filtered compounds).
  The full ~32,000-compound docking output is not included.
- `protocols/gromacs/` are templates written from the paper's Methods text. Check each parameter against the
  inputs actually used before citing them as the exact protocol.
- Raw trajectories and docking poses are not included.

## Limitations (from the paper)

- Docking protocol not validated by redocking the 5G6V co-crystal ligand.
- Docking scores are rankings, not binding affinities; differences of ~1 kcal/mol are within typical error.
- Both MD candidates have very high predicted DILI (0.997 and 0.995); 13 of 14 retained compounds exceed 0.9.
- One 100 ns trajectory per system; no replicates.
- Compound selection was qualitative (predicted contacts with Lys194 and Asp286), not a weighted scoring rule.

## Planned work

- [ ] Redock the 5G6V ligand and report pose-recovery RMSD
- [ ] Enrichment test with known CDK16/PCTAIRE actives (ChEMBL) vs property-matched decoys
- [ ] ML rescoring of docking hits (scaffold-split validation)
- [ ] Replicate MD runs
- [ ] Orthogonal toxicity predictions

## Citation

If you use this material, please cite the paper above.
