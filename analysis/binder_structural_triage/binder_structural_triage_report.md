# Optional Structural & Accessibility Triage of SRL-857 Junction Binder Windows

**Status:** optional computational triage (`optional_computational_structural_triage_no_857aa_structure_or_affinity_claim`). **Binder development is an optional stretch branch ("if separately resourced") and is not on the Stage 0–2 critical path.** No 857-aa experimental structure exists, no 857-aa de novo structure prediction was run, and no binder affinity or native-protein recognition is predicted.

**Reproduction script:** [`triage_857_binders.py`](triage_857_binders.py) (uses AlphaFold DB v6 `AF-Q86TD4-1-F1`; committed outputs are hash-checked in `analysis/consistency_tests.py`).

## 1. Structural basis and limits

- **Reference model:** AlphaFold DB v6 predicted structure of human canonical 932-aa sarcalumenin (**`AF-Q86TD4-1-F1`**, [PDB](https://alphafold.ebi.ac.uk/files/AF-Q86TD4-1-F1-model_v6.pdb)).
- **Sequence alignment to `SRL_932.fasta`:** **930/932** identical (**100% identical across residues 351–550**, covering the entire 404/480 junction neighborhood). The two differences (`N294S`, `S296A`) lie >100 residues upstream at the sequence-dependent N-glycosylation sequon.
- **Mapping to 857-aa:** Because 857-aa deletes residues 405–479 (75 aa) of 932-aa, each 857-aa window's left flank (`≤404`) and right flank (`≥405 → +75`) are mapped onto the 932-aa AlphaFold model to inspect flanking pLDDT and Shrake–Rupley solvent accessibility (RSA, Tien et al. 2013 max ASA). These are **932-aa flanking context surrogates**, not a predicted 857-aa junction conformation.

## 2. Summary across all 144 junction-spanning windows

Full table: [`binder_structural_triage.csv`](binder_structural_triage.csv); summary JSON: [`binder_structural_triage_summary.json`](binder_structural_triage_summary.json).

- **pLDDT (932-aa flanking context):** **32.46–48.84** across all 144 windows (**144/144 < 50**). This confirms that the junction lies inside a very-low-confidence, predicted intrinsically disordered acidic repeat region (consistent with `metapredict` disorder > 0.92).
- **Relative solvent accessibility (RSA):** **0.6378–0.7755** across all 144 windows (highly solvent-exposed in the predicted unfolded chain).
- **N-glycosylation sequon proximity:** All four 857-aa sequons (`N99`, `N294`, `N665`, `N773`) lie at least **96 residues** away from every junction window, so N-glycan steric shielding of the linear junction sequence is not expected.
- **Key developability / specificity liabilities:** Every window carries ≥3 risk flags: predicted disorder (no fixed rigid pocket for conformational binders), high acidic D/E content (>35%), homopolymeric E/Q runs (≥4), and strong negative net charge (≤ −6.2 at pH 7). Furthermore, Ca²⁺-dependent compaction of the acidic repeat domain is not captured by apo AlphaFold coordinates.

### Top 5 centered windows (fewest risk flags, balanced flanks) for specialist review only

| Peptide | Length | Flanks (L/R) | 932-aa flank pLDDT | 932-aa flank RSA | Charge (pH 7) | Acidic (D+E) | Risk flags |
|---|---:|---|---:|---:|---:|---:|---:|
| `GGEPQEEETEDAN` | 13 | 6 / 7 | 32.84 | 0.7450 | −6.225 | 0.4615 | 3 |
| `GGEPQEEETEDA` | 12 | 6 / 6 | 32.50 | 0.7495 | −6.225 | 0.5000 | 3 |
| `GEPQEEETEDAN` | 12 | 5 / 7 | 32.87 | 0.7412 | −6.225 | 0.5000 | 3 |
| `GEPQEEETEDA` | 11 | 5 / 6 | 32.50 | 0.7456 | −6.225 | 0.5455 | 3 |
| `GGEPQEEETED` | 11 | 6 / 5 | 32.62 | 0.7515 | −6.222 | 0.5455 | 3 |

If separately resourced, any antibody/nanobody campaign targeting these linear acidic peptides must counter-screen directly against recombinant **932**, **486**, and **473** proteoforms under native and Ca²⁺-supplemented conditions.
