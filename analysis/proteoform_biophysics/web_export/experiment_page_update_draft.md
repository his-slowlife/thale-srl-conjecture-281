> **Superseded / archived draft (pre-PR #14 / v2.0-pre-host).** Do not publish directly; see root `README.md` and the latest website patch.

# Update Draft for https://thale.health/experiment/

*Tone: calm, plain, understated, zero hype — matching the existing page. All numbers are verified directly from `analysis/proteoform_biophysics/web_export/experiment_page_metrics.json`.*

---

## New section: What we checked before touching a cell

Before sending samples to a laboratory, we ran every check that can be done from public sequences, structures, genomes and simulations. None of these prove what living heart cells will do. They narrow the design, show where methods can fail, and make clear what the protein forms actually are.

### The four protein forms, by the numbers

Sarcalumenin sits inside the calcium store of the heart cell (the sarcoplasmic reticulum, near pH 7.2). Its job depends on two halves: a long, negatively charged acidic tail that buffers calcium, and a folded C-terminal domain (containing a Dynamin-type G core) that anchors it to the calcium pump SERCA2a.

| Protein form | Mature length (full) | Asp + Glu | Net charge at pH 7.2 (EMBOSS) | Acidic tail kept | Folded C-terminal domain kept |
| --- | --- | --- | --- | --- | --- |
| **932** (full long form) | 912 aa (932) | 187 (20.5%) | −107.7 | 100% (123/123 D+E) | 100% (453 aa) |
| **857** (cut long form) | 837 aa (857) | 168 (20.1%) | −95.0 | 84.6% (104/123 D+E) | 100% (453 aa) |
| **486** (frameshift form) | 466 aa (486) | 125 (26.8%) | −102.8 | 99.2% (122/123 D+E) | 0% (lost) |
| **473** (short form) | 453 aa (473) | 64 (14.1%) | −5.8 | 0% (lost) | 100% (453 aa) |

*Net charge at pH 7.2 is a sequence-based comparative metric (verified across EMBOSS, Biopython and IPC 2.0 pKa sets), not a measured calcium binding affinity or stoichiometry.*

- **857 loses a modest slice of charge, not the folded core.** The 75 amino acids cut out in 857 (residues 405–479) remove 19 acidic residues and 11.8% of the mature protein's net negative charge, while leaving the entire C-terminal domain intact.
- **486 loses the entire folded domain and gains three unusual cysteines.** The native acidic tail has zero cysteines, and all five native mature cysteines sit in the C-terminal domain. The 16-amino-acid frameshift tail of 486 (`EGESHHCCPGRDGGCK`) introduces three cysteines (positions 477, 478, 485 — an odd count with a paired `CC`) and loses both UniProt-annotated C-terminal N-glycosylation sites (`N740`, `N848`). In the oxidizing interior of the calcium store, unpaired cysteines are a sequence-level red flag, though whether 486 misfolds or is cleared by the cell has to be measured.

*Figures: `analysis/proteoform_biophysics/figures/proteoform_domain_charge_profile.{png,svg}` and `proteoform_ca_buffer_summary.{png,svg}`.*

### Structure and evolution point to the same boundary

Public AlphaFold DB v6 models cover the exact 932 and 473 forms, and a sequence disorder predictor (`metapredict` v3, calibrated against AlphaFold on 932 at *r* = 0.917) covers all four:

- **The acidic tail is flexible; the C-terminal domain is folded.** In AlphaFold DB v6, the acidic tail of 932 (residues 21–479) has a mean pLDDT of 35.3 (99.8% below 50), and the 75 amino acids cut out in 857 lie entirely inside this disordered region (mean pLDDT 33.6, 100% below 50). The C-terminal domain (480–932) folds cleanly (mean pLDDT 83.9; Dynamin-type G core 89.2), and 473 superimposes onto 932 across the G core at 0.345 Å Cα RMSD. Because the 75-aa difference sits in a disordered tail, 3D folding models cannot predict whether 857 and 932 behave differently in a cell.
- **Evolution conserves the folded core's sequence and the acidic tail's charge.** Across nine mammalian long-isoform orthologs (chimpanzee, gorilla, rhesus macaque, mouse, rat, rabbit, horse, cat, pig) plus chicken as an outgroup, the C-terminal domain averages 97.7% sequence identity (98.7% in the Dynamin-type G core; 100.0% across all G1–G5 nucleotide-binding motifs, even in chicken). By contrast, the 75-amino-acid segment deleted in 857 is the least conserved part of the protein (52.4% across all nine mammals; 30.7% across non-primate mammals; 26.7% in chicken). Yet despite that sequence drift, the acidic tail's bulk negative charge density stays tightly conserved across all ten mammals (−22.9 ± 1.6 net charge per 100 aa; 27.2% ± 1.2% Asp+Glu; chicken −22.2 per 100 aa).
- **The intact 932-aa reading frame is ancestral in primates.** In the Ensembl EPO 10-primate genome alignment at `rs58255304` (`chr16:4206755–4206759`), all nine non-human primates (from mouse lemur to chimpanzee and bonobo) and all nine reconstructed ancestral primate nodes carry the 4-G `DEL` allele that preserves the full 932-aa reading frame. The 5-G `INS` allele in the GRCh38 human reference — the extra letter that causes the 486-aa frameshift — is a human-derived insertion.

*Figures: `analysis/proteoform_biophysics/figures/alphafold_pae_domain_map.{png,svg}` and `srl_ortholog_conservation.{png,svg}`.*

### Engineering checks on editing, donor DNA, mass spectrometry and statistics

- **Editing specificity funnel:** From 171 initial prime-editing (pegRNA) candidates around `rs58255304`, 165 pass full-haplotype reconstruction across 10 unique spacers. After genome-wide GRCh38 BLAST off-target screening and ViennaRNA secondary-structure folding, **one spacer (`AGCCCGAGGAGGGACATCAG`) has zero NGG off-target sites with ≤2 mismatches** (with up to 95.24% native scaffold pairing preserved). All 165 candidates show spacer–PBS self-pairing (≥6 bp), flagging that epegRNA optimization and cellular screening are required before locking a guide.
- **Donor DNA around the edit:** Across `chr16:4,204,000–4,207,500`, Ensembl lists 1,742 variant records, 168 overlapping the editing window or RNA primers, and **12 common variants (MAF ≥ 1%)** — including `rs76859811` (max MAF 15.7%) sitting **1 bp from the target edit anchor** and `rs9924822` (max MAF 49.8%) under candidate RNA primers. Donor lines must be phased and genotyped before ordering oligos.
- **Synthetic mass-spectrometry stress test:** Across 126 synthetic LC-MS runs testing isotope, charge-state, glycoform, unequal-response and carryover mismatches, matched models stay within 0.33% fraction error with zero false identifications, whereas **sample carryover causes 100% false identifications in null and blank controls**. That failure mode is now directly addressed by mandatory carryover blanks and standards-first calibration in the Proteomics Pilot RFQ.
- **Small-sample statistics in R:** Under Kenward–Roger mixed-model calibration (400 simulations per scenario in R `lme4`/`pbkrtest`), when clone variance hits zero on a singular boundary, Satterthwaite degrees of freedom inflate from 8 to 20 while Kenward–Roger holds at 8. Moving from 3 to 4 clones per condition increases calibrated power at 20% effect / 10% scatter from 68.5% to 83.8% for H1 and from 69.5% to 86.2% for paired H3.

---

## Updated Ready block

### Ready

The modular pre-host protocol (v2.0-pre-host), vendor-ready Stage 0 RNA and Proteomics Pilot RFQs, the locked sequences and biophysical/evolutionary profiles of all four proteins, an audit of 35 claims behind the conjecture, genome-wide editing and donor-variant screens, synthetic LC-MS stress tests, and R Kenward–Roger power calibrations. All of it is public.

---

## Updated Sources block

### Sources

- [Modular Pre-Host Protocol (v2.0-pre-host)](https://github.com/his-slowlife/thale-srl-conjecture-281/blob/main/README.md) — Stage 0 RNA plan, H2 proteoform feasibility, and statistical addendum ([archived Protocol v1.2](https://github.com/his-slowlife/thale-srl-conjecture-281/blob/main/paper/archive/preregistered_protocol_v1.2.md))
- [Proteomics Pilot RFQ v1.0](https://github.com/his-slowlife/thale-srl-conjecture-281/blob/main/grant/proteomics_pilot_RFQ_v1_0.md) and [Stage 0 RNA Pilot RFQ v1.0](https://github.com/his-slowlife/thale-srl-conjecture-281/blob/main/grant/stage0_rna_pilot_RFQ_v1_0.md)
- [Proteoform biophysics, AlphaFold DB v6 structure, and mammalian ortholog conservation](https://github.com/his-slowlife/thale-srl-conjecture-281/tree/main/analysis/proteoform_biophysics)
- [Pre-host computational design package](https://github.com/his-slowlife/thale-srl-conjecture-281/tree/main/analysis/prehost_design) — editing off-target screen, synthetic LC-MS stress test, and donor haplotype screen
- [Audit of the conjecture: population counts and the 0.24 probability](https://github.com/his-slowlife/thale-srl-conjecture-281/tree/main/analysis)
- Shimura et al., 2008: sarcalumenin and the life of SERCA2a
- Yoshida et al., 2005: calcium handling without sarcalumenin
