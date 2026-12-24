# AlphaFold Server run: 4 mature SRL proteoforms and 4 SRL + SERCA2a complexes

**Run date:** 24 December 2026
**Service:** Google DeepMind AlphaFold Server, `https://alphafoldserver.com/` (AlphaFold 3)
**Input:** the committed batch files in [`../alphafold_server_jobs/`](../alphafold_server_jobs/), unmodified
**Seeds:** one seed per job, specified manually as `1`, recorded in every `job_requests/*.json`
**Samples:** 5 diffusion samples per job, so 40 models in total

> **Interpretation limit.** These are exploratory *in silico* structural context. They are **not** evidence for Conjecture 281, **not** a measurement of binding affinity (`Kd`), and **not** proof that SRL does or does not interact with SERCA2a. AlphaFold Server does not model the membrane plane, so interface scores involving a membrane protein such as SERCA2a are descriptive only. Low pLDDT across the acidic D/E-rich IDR is the physically expected result, not a failed run; no job was resubmitted on account of low numbers.

## What is here, and what is not

The eight result archives total roughly 190 MB, almost all of it MSAs, template hits and per-atom PAE. They are **not** committed. What is committed is the part that can be cited and checked:

| Path | Contents |
|---|---|
| `run_summary.json` | Confidence metrics for all 40 models, per-chain and per-region pLDDT of the rank-0 model, chain lengths, seeds, and the SHA-256 and byte size of each archive |
| `job_requests/` | The exact input of all 8 jobs as the service recorded it, including the seed |
| `summary_confidences/` | All 40 `summary_confidences` files, verbatim |
| `models_rank0/` | The rank-0 mmCIF structure of each job, gzip-compressed |
| `per_residue_plddt_rank0.csv.gz` | Cα pLDDT per residue for every rank-0 model |
| `terms_of_use.md` | The output terms, as shipped inside every archive |
| `summarize_alphafold_server_run.py` | Rebuilds everything above from the archives; byte-deterministic on rerun |

The archive checksums in `run_summary.json` let anyone holding the archives confirm that these files came from them.

## Results, rank-0 model of each job

| Job | pTM | ipTM | ranking | fraction disordered | clash |
|---|---:|---:|---:|---:|---:|
| `SRL_857_mature_monomer` | 0.52 | n/a | 0.78 | 0.50 | 0.0 |
| `SRL_486_mature_monomer` | 0.11 | n/a | 0.61 | 1.00 | 0.0 |
| `SRL_932_mature_monomer` | 0.49 | n/a | 0.77 | 0.55 | 0.0 |
| `SRL_473_mature_monomer` | 0.84 | n/a | 0.88 | 0.08 | 0.0 |
| `SRL_932_mature_plus_SERCA2a` | 0.46 | 0.18 | 0.37 | 0.26 | 0.0 |
| `SRL_473_mature_plus_SERCA2a` | 0.51 | 0.15 | 0.23 | 0.02 | 0.0 |
| `SRL_857_mature_plus_SERCA2a` | 0.46 | 0.18 | 0.35 | 0.23 | 0.0 |
| `SRL_486_mature_plus_SERCA2a` | 0.52 | 0.18 | 0.41 | 0.32 | 0.0 |

No clashes anywhere. Spread across the five samples is negligible (ipTM range 0.15 to 0.18 across all four complexes), so the single seed is not concealing variance at this level.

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
| SRL-486 | whole mature chain | **49.82** | `metapredict` v3: 100% disordered |

Whole-chain: SRL-932 mean 55.32 with 53.40% of residues below 50; SRL-857 mean 57.78 with 49.10% below 50; SRL-486 mean 49.82 with 61.59% below 50; SRL-473 mean 86.97 with 6.40% below 50.

**The control reproduces.** AlphaFold 3 on this service recovers the AlphaFold DB v6 (AlphaFold 2) picture for SRL-473 to within one pLDDT unit, both whole-chain and in the Dynamin-type G core.

**The gap is filled.** SRL-857 had no 3D model in AlphaFold DB. It folds like SRL-932: a disordered acidic tail near pLDDT 24 and a confidently folded C-terminal domain near 87. Structurally it is SRL-932 without the deleted 75-aa block, with no surprise at the new junction.

**SRL-486 is disordered, as predicted.** `fraction_disordered` of 1.00 and a mean pLDDT below 50 match the sequence-based prediction. This is the expected outcome for an acidic D/E-rich chain.

**The complexes support no conclusion, and that is the honest reading.** ipTM is 0.15 to 0.18 for all four, below the 0.6 the service itself calls probably unsuccessful, while the SERCA2a chain is confidently folded throughout (chain mean pLDDT 82.55 to 83.74). The SRL chain carries its own disorder (23.36 for SRL-486, 50.27 for SRL-932, 52.25 for SRL-857, 75.51 for SRL-473). **Differences in ipTM between proteoforms must not be read as differences in binding.**

## Reproducing

```bash
python3 analysis/proteoform_biophysics/alphafold_server_run/summarize_alphafold_server_run.py \
    --archive-dir /path/to/af_server_outputs \
    --out-dir analysis/proteoform_biophysics/alphafold_server_run
```

Archives must be named `<job name>.zip`. This directory is not covered by `analysis/consistency_tests.py`, in common with the rest of `analysis/proteoform_biophysics/`.

## Licence

AlphaFold Server output is subject to the AlphaFold Server Output Terms of Use, reproduced in `terms_of_use.md`. The service is for non-commercial use. Any publication of this material must cite:

> Abramson, J et al. *Accurate structure prediction of biomolecular interactions with AlphaFold 3*. Nature (2024).

and state that further use is governed by those terms.
