# AlphaFold Server run: 4 mature SRL proteoforms and 4 SRL + SERCA2a complexes

**Run date:** 24 December 2026
**Service:** Google DeepMind AlphaFold Server, `https://alphafoldserver.com/` (AlphaFold 3)
**Input:** the committed batch files in [`../alphafold_server_jobs/`](../alphafold_server_jobs/), unmodified
**Seeds:** one seed per job, specified manually as `1`, recorded in every `job_requests/*.json` (all 5 diffusion samples per job share seed `1`; no cross-seed robustness test has been run)
**Samples:** 5 diffusion samples per job, so 40 models in total

> **Interpretation limit.** These are exploratory *in silico* structural context. They are **not** evidence for Conjecture 281, **not** a measurement of binding affinity (`Kd`), and **not** proof that SRL does or does not interact with SERCA2a. AlphaFold Server does not model the membrane plane, and all four `SRL + SERCA2a` complexes make **0 luminal contacts** (topologically impossible *in vivo*), so interface scores involving SERCA2a are descriptive only and support no conclusion about binding or non-binding. Low pLDDT across the acidic D/E-rich IDR is the physically expected result, not a failed run; no job was resubmitted on account of low numbers.

## What is here, and what is not

The eight raw AlphaFold Server result archives (~190 MB total, mostly MSAs, template hits, and per-atom PAE) are **not** committed to git. External archival to a permanent repository (e.g., Zenodo with DOI) is **pending — not yet uploaded and no DOI is assigned**. What is committed is the citable, verifiable subset:

| Path | Contents |
|---|---|
| `run_summary.json` | Confidence metrics for all 40 models (including `chain_pair_iptm`, `chain_pair_pae_min`, and per-job sample spreads), per-chain and per-region pLDDT of the rank-0 model (monomers and complexes), chain lengths, seeds, and the SHA-256 and byte size of each raw archive |
| `job_requests/` | The exact input of all 8 jobs as the service recorded it, including the seed |
| `summary_confidences/` | All 40 `summary_confidences` files, verbatim |
| `models_rank0/` | The rank-0 mmCIF structure of each job, gzip-compressed |
| `per_residue_plddt_rank0.csv.gz` | Cα pLDDT per residue for every rank-0 model (9,324 residues total) |
| `terms_of_use.md` | The AlphaFold Server Output Terms of Use, as shipped inside every archive |
| `summarize_alphafold_server_run.py` | Header-driven mmCIF parser and summarizer; rebuilds from raw archives (`--archive-dir`) or from committed files (`--from-committed`) |

The archive checksums and byte sizes in `run_summary.json` let anyone holding the archives confirm that these files came from them.

## Results, rank-0 model and 5-sample spread (single seed `1`)

| Job | pTM (range) | ipTM (range) | ranking (range) | fraction disordered (range) | min inter-chain PAE A→B (Å) | `has_clash` flag |
|---|---:|---:|---:|---:|---:|---:|
| `SRL_857_mature_monomer` | 0.52 (0.52–0.52) | n/a | 0.78 (0.77–0.78) | 0.50 (0.50–0.50) | n/a | 0.0 |
| `SRL_486_mature_monomer` | 0.11 (0.11–0.11) | n/a | 0.61 (0.61–0.61) | 1.00 (1.00–1.00) | n/a | 0.0 |
| `SRL_932_mature_monomer` | 0.49 (0.49–0.49) | n/a | 0.77 (0.76–0.77) | 0.55 (0.54–0.55) | n/a | 0.0 |
| `SRL_473_mature_monomer` | 0.84 (0.83–0.84) | n/a | 0.88 (0.87–0.88) | 0.08 (0.08–0.09) | n/a | 0.0 |
| `SRL_932_mature_plus_SERCA2a` | 0.46 (0.45–0.47) | 0.18 (0.17–0.18) | 0.37 (0.23–0.37) | 0.26 (0.00–0.26) | 25.31 (25.31–29.35) | 0.0 |
| `SRL_473_mature_plus_SERCA2a` | 0.51 (0.50–0.52) | 0.15 (0.15–0.15) | 0.23 (0.23–0.23) | 0.02 (0.02–0.02) | 29.26 (28.30–29.26) | 0.0 |
| `SRL_857_mature_plus_SERCA2a` | 0.46 (0.46–0.48) | 0.18 (0.17–0.18) | 0.35 (0.24–0.35) | 0.23 (0.01–0.23) | 28.73 (26.65–29.02) | 0.0 |
| `SRL_486_mature_plus_SERCA2a` | 0.52 (0.52–0.52) | 0.18 (0.16–0.18) | 0.41 (0.24–0.41) | 0.32 (0.01–0.32) | 19.34 (19.34–24.34) | 0.0 |

**Sample variance & single-seed caveat:** Tight spread across the 5 diffusion samples holds for `ipTM` (`0.15–0.18` across all four complexes) and monomer `pTM`, **not** for `fraction_disordered` or `ranking_score` in the complexes. Because AF3's ranking formula adds `+0.5 × fraction_disordered` (`ranking_score = 0.8·ipTM + 0.2·pTM + 0.5·fraction_disordered − 100·has_clash` for multimers; `pTM + 0.5·fraction_disordered − 100·has_clash` for monomers), jumps in `fraction_disordered` (`932`: `0.00–0.26`, `857`: `0.01–0.23`, `486`: `0.01–0.32`) drive `ranking_score` spreads up to **0.14** (`SRL-932 + SERCA2a`) and **0.17** (`SRL-486 + SERCA2a`). Furthermore, all 5 samples share a **single seed (`1`)**, so cross-seed robustness was not tested.

**Clashes (`has_clash` flag vs heavy-atom overlaps `<2.0 Å`):** The AlphaFold Server `has_clash` summary flag is `0.0` across all 40 models, **but** direct inter-chain heavy-atom distance checks on the rank-0 mmCIF coordinates detect steric overlaps `<2.0 Å` in three of the four complexes:
- `SRL_932_mature_plus_SERCA2a`: **5** inter-chain heavy-atom pairs `<2.0 Å` (4 pairs `<1.6 Å`; minimum distance **1.06 Å**; 3 residue pairs)
- `SRL_486_mature_plus_SERCA2a`: **3** inter-chain heavy-atom pairs `<2.0 Å` (2 pairs `<1.6 Å`; minimum distance **1.23 Å**; 3 residue pairs)
- `SRL_473_mature_plus_SERCA2a`: **1** inter-chain heavy-atom pair `<2.0 Å` (0 pairs `<1.6 Å`; minimum distance **1.97 Å**; 1 residue pair)
- `SRL_857_mature_plus_SERCA2a`: **0** inter-chain heavy-atom pairs `<2.0 Å` (minimum distance **2.26 Å**)

## Topological impossibility of the `SRL + SERCA2a` complexes

In vivo, mature sarcalumenin resides inside the **SR lumen**, whereas SERCA2a (`ATP2A2`, UniProt `P16615-2`) spans the SR membrane with large cytosolic domains (`A`, `N`, `P`) and short luminal loops. Across **all four** rank-0 `SRL + SERCA2a` complexes:
- **Luminal contacts = 0** (0 SRL residues within `4.5 Å` or even `8.0 Å` of any UniProt `P16615` luminal loop atom).
- Closest SRL heavy atom to any SERCA2a luminal loop atom: **13.42 Å** (`SRL-932`), **17.50 Å** (`SRL-857`), **32.30 Å** (`SRL-486`), and **22.59 Å** (`SRL-473`).
- In every model, SRL docks against the **cytosolic domains (`A`/`N`/`P`) or TM3 edges** of SERCA2a — an orientation that is **topologically impossible *in vivo***. Combined with `ipTM = 0.15–0.18` (well below AlphaFold Server's `0.6` threshold) and minimum inter-chain PAE `19.34–29.39 Å`, these four complex models support **no conclusion about binding or non-binding**.

## Per-residue pLDDT, rank-0 models

Mature numbering throughout: UniProt `Q86TD4` numbering minus the 20-aa signal peptide.

| Model | Region | Mean pLDDT | Prior value |
|---|---|---:|---|
| SRL-473 | whole mature chain | **86.97** | AlphaFold DB v6: 86.12 |
| SRL-473 | Dynamin-type G core, mature 70–311 | **90.63** | AlphaFold DB v6: 90.05 |
| SRL-932 | acidic IDR, mature 1–459 | **24.61** | AlphaFold DB v6: 35.31 |
| SRL-932 | C-terminal domain, mature 460–912 | **86.45** | AlphaFold DB v6: 83.92 |
| SRL-857 | acidic IDR, mature 1–384 | **23.59** | no prior 3D model |
| SRL-857 | C-terminal domain, mature 385–837 | **86.76** | no prior 3D model |
| SRL-486 (monomer) | whole mature chain (`1–466`) | **49.82** | `metapredict` v3: 100% disordered |
| SRL-486 (monomer) | N-terminal ordered window (`1–53`) | **79.39** | 51/53 residues (96.23%) ≥70 (53/466 whole chain, 11.37%), max 91.63 |
| SRL-486 (`+ SERCA2a`) | whole mature chain (`1–466`) | **23.36** | 0% ≥50 (all 466 residues <50) |

Whole-chain monomer summary: SRL-932 mean `55.32` (`53.40%` <50); SRL-857 mean `57.78` (`49.10%` <50); SRL-486 mean `49.82` (`61.59%` <50); SRL-473 mean `86.97` (`6.40%` <50).

**The control reproduces.** AlphaFold 3 on this service recovers the AlphaFold DB v6 (AlphaFold 2) picture for SRL-473 to within one pLDDT unit, both whole-chain and in the Dynamin-type G core (G-core Cα RMSD `0.71 Å`).

**The gap is filled.** SRL-857 had no 3D model in AlphaFold DB. It folds like SRL-932: a disordered acidic tail near pLDDT `24` (`23.59`) and a confidently folded C-terminal domain near `87` (`86.76`; G-core Cα RMSD `0.22 Å` to SRL-932), with no secondary structure at the deletion junction (`380–390`, mean pLDDT `36.29`).

**SRL-486 monomer is NOT uniformly disordered.** Although `fraction_disordered = 1.00` (a surface-accessibility disorder metric that adds `+0.50` to `pTM = 0.11`, inflating monomer `ranking_score` to `0.61`), mature residues `1–53` have mean pLDDT `79.39` (`51/53` residues ≥70; `53/466` whole-chain residues ≥70, `11.37%`, max `91.63`), with DSSP identifying two confident N-terminal α-helices at mature residues `11–22` (mean `79.7`) and `28–38` (mean `89.3`). By contrast, the identical N-terminal sequence has pLDDT ~`30` in the `SRL-932` and `SRL-857` monomers, and in the `SRL-486 + SERCA2a` complex all `466` residues drop below `50` (mean `23.36`).

**The complexes support no conclusion, and that is the honest reading.** `ipTM` is `0.15–0.18` for all four, SERCA2a is confidently folded throughout (chain B mean pLDDT `82.55–83.74`), and all four dock SRL on the wrong side of the membrane (0 luminal contacts). **Differences in `ipTM` or `ranking_score` between proteoforms must not be read as differences in binding.**

## Reproducing & CI verification

```bash
# From raw archives (<job>.zip):
python3 analysis/proteoform_biophysics/alphafold_server_run/summarize_alphafold_server_run.py \
    --archive-dir /path/to/af_server_outputs \
    --out-dir analysis/proteoform_biophysics/alphafold_server_run

# Or rebuild run_summary.json from the committed files:
python3 analysis/proteoform_biophysics/alphafold_server_run/summarize_alphafold_server_run.py \
    --from-committed \
    --out-dir analysis/proteoform_biophysics/alphafold_server_run
```

Integrity of the committed files in this directory (8 job requests, 40 `summary_confidences/*.json`, 8 rank-0 mmCIFs, `per_residue_plddt_rank0.csv.gz` across all 9,324 residues, and `run_summary.json`) is verified offline by `analysis/consistency_tests.py`.

## Licence & Terms of Use

AlphaFold Server output in this directory (`models_rank0/`, `summary_confidences/`, `per_residue_plddt_rank0.csv.gz`, and AF3-derived metrics in `run_summary.json`) is governed by the **AlphaFold Server Output Terms of Use** (reproduced verbatim in `terms_of_use.md`, non-commercial research use) and is **NOT covered by the repository's MIT or CC BY 4.0 licenses**. Any publication or redistribution of this material must cite:

> Abramson, J et al. *Accurate structure prediction of biomolecular interactions with AlphaFold 3*. Nature (2024).

and state that further use is governed by the AlphaFold Server Output Terms of Use.
