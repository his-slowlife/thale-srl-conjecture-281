# SRL Proteoform Biophysics, Structural Context & Evolutionary Conservation (932, 857, 486, 473 aa)

**Status:** Computational / *in silico* reference-sequence biophysics, AlphaFold DB v6 structural context, mammalian/vertebrate ortholog conservation, and SR-lumen motif audit. **No experimental Ca²⁺ Kd, stoichiometry, protein abundance, stability, ERAD/misfolding, or biological effect is claimed.**

## Summary of Findings

### 1. Exact Physicochemical & Ca²⁺-Buffering Profile (Mature Proteoforms, Signal Peptide aa 1–20 Cleaved)

All four locked proteoform sequences share the UniProt Q86TD4 signal peptide (aa 1–20, `MRALVLLGCLLASLLFSGQA`). Net charge at SR lumen pH 7.2 is verified across three standard Henderson–Hasselbalch pKa sets (**EMBOSS**, **Biopython/Bjellqvist**, and **IPC 2.0**); full-length and pH 7.0/7.4 sensitivity values are in `proteoform_biophysics_table.csv` and `proteoform_biophysics_summary.json`.

| Proteoform | Mature / Full (aa) | Mature Avg MW (Da) | Asp (D) / Glu (E) / Total D+E | Net Charge at pH 7.2 (EMBOSS / Biopython / IPC2) | pI (EMBOSS / Biopython) | Acidic IDR D+E Retained vs 932 | C-term Structured Domain Retained |
|---|---:|---:|---:|---:|---:|---:|---:|
| **SRL-932** (Full-length long) | 912 / 932 | 98,771.8 | 51 / 136 / **187** (20.50%) | **−107.7** / −109.3 / −109.3 | 4.03 / 4.33 | **100.0%** (123/123) | **100%** (453/453 aa) |
| **SRL-857** (Upstream Δ75-aa splice) | 837 / 857 | 90,725.4 | 48 / 120 / **168** (20.07%) | **−95.0** / −96.4 / −96.4 | 4.04 / 4.34 | **84.55%** (104/123) | **100%** (453/453 aa) |
| **SRL-486** (Ref INS / NMD) | 466 / 486 | 47,085.0 | 27 / 98 / **125** (26.82%) | **−102.8** / −103.7 / −103.6 | 3.54 / 4.05 | **99.19%** (122/123) | **0%** (0/453 aa) |
| **SRL-473** (Canonical short) | 453 / 473 | 52,371.6 | 25 / 39 / **64** (14.13%) | **−5.8** / −6.8 / −6.8 | 6.09 / 5.85 | **0.0%** (0/123) | **100%** (453/453 aa) |

- **75-aa segment deleted in SRL-857** (`SRL_932` aa 405–479): 19 acidic residues (3 D, 16 E; 25.33% D+E), net charge **−12.7** (EMBOSS) at pH 7.2 — accounting for **11.8%** of total mature net negative charge and **15.45%** of acidic-IDR D+E residues.
- **16-aa novel frameshift tail in SRL-486** (aa 471–486, `EGESHHCCPGRDGGCK`): 3 acidic (1 D, 2 E), 2 basic (1 K, 1 R), 2 His, 3 Cys; net charge **−0.85** (EMBOSS) at pH 7.2.
- **Caveat:** Net negative charge at pH 7.2 is a *charge-based comparative upper-bound metric*, not an experimentally measured Ca²⁺ Kd or binding stoichiometry.

### 2. Honest Structural Context (AlphaFold DB v6 + metapredict v3.1.1)

- **Real 3D AlphaFold DB v6 models (CC-BY-4.0):**
  - `AF-Q86TD4-1-F1` (**SRL-932**, 932 aa; 930/932 exact match, diffs at 294 N→S and 296 S→A): global mean pLDDT **59.28**. The acidic IDR (aa 21–479) is strongly disordered (**mean pLDDT 35.31**, **99.78%** < 50, mean intra-PAE **27.43 Å**); the 75-aa segment deleted in SRL-857 (aa 405–479) lies entirely inside this disordered region (**mean pLDDT 33.63**, **100%** < 50). The C-terminal domain (aa 480–932) is confidently folded (**mean pLDDT 83.92**, **87.42%** ≥ 70, mean intra-PAE **9.25 Å**; UniProt Dynamin-type G core aa 549–790: **mean pLDDT 89.17**, mean intra-PAE **4.86 Å**).
  - `AF-Q86TD4-F1` (**SRL-473**, 473 aa; **473/473 exact match**): mature mean pLDDT **86.12** (**88.52%** ≥ 70, mean intra-PAE **9.32 Å**; Dynamin-type G core aa 90–331: **mean pLDDT 90.05**, mean intra-PAE **4.88 Å**).
  - **3D Superposition of the shared 453-aa C-terminal domain (SRL-932 aa 480–932 vs SRL-473 aa 21–473):** **0.345 Å** Cα RMSD over the 242-aa Dynamin-type G core, **0.658 Å** over the 394-aa high-confidence core (pLDDT ≥ 70 in both), and **2.477 Å** over all 453 Cα atoms (pLDDT Pearson *r* = **0.9846**).
- **Sequence-based disorder across all 4 exact sequences (`metapredict` v3.1.1):** calibrated against AlphaFold DB v6 pLDDT (SRL-932 Pearson *r* = **0.9167**, Spearman ρ = **0.8189**; SRL-473 Pearson *r* = **0.7678**). Predicts **100%** of mature SRL-486 residues as disordered (mean disorder **0.969**, mean predicted pLDDT **34.73**), vs **52.57%** in mature SRL-857, **56.36%** in mature SRL-932, and **11.70%** in mature SRL-473.
- **Hardware / GPU transparency:** Local execution ran on an 8-CPU / 15 GiB RAM box without GPU; legacy `api.esmatlas.com` is retired. Ready-to-upload **AlphaFold Server (`alphafoldserver.com`) JSON jobs** for all 4 mature monomers and all 4 SRL + SERCA2a (`P16615-2`) complexes are provided in `alphafold_server_jobs/`, alongside `parse_alphafold_server_outputs.py`. Each job carries **one seed** (`modelSeeds: ["1"]`): the service rejects a job with several seeds before submission, whether they are written as integers or as strings, and returns five diffusion samples per job, so five models rather than fifteen. Verified against the live service on 2026-12-24 by uploading six variants of a single job; only the two three-seed variants were refused. The eight jobs as committed here were accepted without error.

### 3. Mammalian/Vertebrate Ortholog Conservation, Primate Ancestry & SR-Lumen Motif Audit

Run deterministically offline from verified UniProt REST and Ensembl REST snapshots in `ortholog_snapshots/` (9 mammalian long-isoform SRL orthologs: chimpanzee `A0A2I3TJ62`, gorilla `G3R6R0`, rhesus macaque `A0A1D5QA18`, mouse `Q7TQ48-1` [SP], rat `F1LWG8`, rabbit `P13666-1` [SP], horse `F6WRB4`, cat `A0ABI7WE53`, pig `F1RK48`; plus chicken `Q90577-2` [SP] as an avian outgroup):

- **Domain-level sequence identity to human SRL-932:**
  - C-terminal structured domain (480–932): **97.70% ± 1.65%** across 9 mammals (**96.62% ± 0.39%** across 6 non-primate mammals; **90.29%** in chicken).
  - Dynamin-type G core (549–790): **98.67% ± 1.09%** across 9 mammals (**98.00% ± 0.55%** non-primate; **94.63%** chicken).
  - G1–G5 nucleotide-binding motifs (17 aa total): **100.0%** across all 9 mammals **and chicken**.
  - Acidic IDR core (21–404): **64.93% ± 21.22%** across 9 mammals (**50.96% ± 2.29%** non-primate; **25.00%** chicken).
  - **857-deleted 75-aa segment (405–479):** **52.45% ± 33.44%** across 9 mammals (**30.67% ± 8.68%** non-primate; **26.67%** chicken) — the least sequence-conserved segment of SRL.
- **Bulk negative charge conservation in the acidic IDR:** Despite primary sequence divergence and IDR lengths spanning 331–501 aa across the 10 mammals, acidic-IDR D+E content stays tightly conserved at **27.19% ± 1.19%** (chicken **28.43%**) and net charge density at pH 7.2 stays at **−22.89 ± 1.58 per 100 aa** (chicken **−22.25 per 100 aa**).
- **Ancestral primate state of `rs58255304` (`chr16:4206755–4206759`):** In the Ensembl EPO 10-primate alignment, **9/9 non-human primates** and **9/9 reconstructed ancestral primate nodes** carry 4 C's (+ strand) / 4 G's (coding − strand) = `DEL` (intact 932-aa ORF). The GRCh38 human reference 5-G `INS` allele (frameshifting to 486 aa) is the human-derived insertion.
- **SR-lumen Cysteine & N-glycosylation (`N-X-[S/T]`, X≠P) inventory:**
  - Native mature cysteines reside exclusively in the C-terminal domain (0 in the acidic IDR; 5 in the C-terminal domain of `932`/`857`/`473`). **SRL-486 loses all 5 native C-terminal cysteines and gains 3 ectopic cysteines** in its 16-aa frameshift tail (`477, 478, 485` — odd count + vicinal `CC` motif in the oxidizing SR lumen). *This is a sequence-based biophysical observation, not experimental proof of misfolding or ERAD.*
  - Mature N-glycosylation sequons: `SRL-932` and `SRL-857` have 4 (`N99 NAS`, `N294 NQS` unannotated in the IDR + UniProt `Q86TD4`-annotated C-terminal sites `N740/665 NVT` and `N848/773 NVS`); `SRL-473` has 2 (both UniProt-annotated); `SRL-486` has 2 (IDR only; loses both UniProt-annotated C-terminal sites).

## Reproducing

```bash
python3 analysis/proteoform_biophysics/run_proteoform_biophysics.py
python3 analysis/proteoform_biophysics/run_ortholog_conservation.py
python3 analysis/proteoform_biophysics/build_web_export.py
```

## Output Files

- `proteoform_biophysics_summary.json`, `proteoform_biophysics_table.csv`, `proteoform_sliding_profiles.csv` — biophysical metrics and sliding charge/disorder profiles.
- `structural_comparison_summary.json` — AlphaFold DB v6 pLDDT/PAE statistics, 3D superposition RMSD, and `metapredict` v3 calibration.
- `ortholog_conservation_summary.json`, `ortholog_conservation_table.csv`, `ortholog_per_residue_conservation.csv`, `sr_lumen_motif_inventory.json` — mammalian/vertebrate ortholog conservation, primate `rs58255304` ancestry, and SR-lumen cysteine/N-glycosylation inventory.
- `ortholog_snapshots/` — SHA-256-verified UniProt REST and Ensembl REST snapshots for deterministic offline reproduction.
- `figures/` — publication-grade PNG (300 dpi) and SVG figures (`proteoform_domain_charge_profile`, `proteoform_ca_buffer_summary`, `alphafold_pae_domain_map`, `srl_ortholog_conservation`).
- `alphafold_server_jobs/` — 1-click JSON batch files for `alphafoldserver.com` (monomers + SERCA2a complexes, one seed per job) and ColabFold FASTA.
- [`alphafold_server_run/`](alphafold_server_run/README.md) — the 24 December 2026 AlphaFold 3 run of those eight jobs: confidence metrics for all 40 models, the exact submitted inputs, rank-0 structures, per-residue pLDDT, and archive checksums. The ~190 MB result archives themselves are not committed.
- `web_export/experiment_page_metrics.json` and `web_export/experiment_page_update_draft.md` — consolidated verified metrics JSON and copy-ready update draft for `https://thale.health/experiment/`.
