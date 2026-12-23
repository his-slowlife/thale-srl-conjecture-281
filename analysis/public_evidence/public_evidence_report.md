# Public Evidence Audit: Open Proteomics Atlases, Population Ancestry, and Archaic Hominin Genomes for `SRL` (`rs58255304`)

This audit evaluates what existing public proteomics and genomics resources already establish—and what remains unobserved—without any wet-lab work. All outputs are regenerated offline from primary API snapshots in `analysis/public_evidence/snapshots/`.

---

## Part A: Open Human Proteomics Atlases (Peptide-Level Evidence per Proteoform)

### 1. Summary by Proteoform (`EBI Proteins API /proteomics`: PeptideAtlas + ProteomicsDB)

| Proteoform | UniProt Accession | Total Mapped Peptides | Unique Diagnostic Peptides Observed | Interpretation |
|---|---|---:|---:|---|
| **SRL-932** (`DEL`, 4-G intact) | `Q86TD4-1` | **96** (96 PeptideAtlas, 41 ProteomicsDB) | **12** in 405–479 (4 flagged `unique=True`) | **Directly observed.** Includes locked repo anchor `AEEPEEGHQGR` (461–471, `unique=True`, PeptideAtlas) and 479/480 junction peptide `ESPIIVAQEETEDANEEAPLR` (472–492, `unique=True`, PeptideAtlas + ProteomicsDB). |
| **SRL-857** (`DEL` Δ75-aa) | `A0ACP2B1M9` | **Accession not indexed** by the EBI `/proteins/api/proteomics` endpoint (HTTP 404; UniProt and `/proteins/api/proteins/{accession}` return HTTP 200) | **0** | **No sequence-level junction detection.** An HTTP 404 means this accession is not indexed by that endpoint, not that a search found no peptide. At sequence level, no PeptideAtlas or ProteomicsDB peptide mapped to `Q86TD4`, `Q86TD4-1`, or `I3L4D6` spans the SRL-857 deletion junction. The 404/405 deletion junction sits inside a 53-aa hyper-acidic tryptic peptide, explaining why standard tryptic bottom-up MS misses it and why our protocol targets Glu-C (`GGAPQEGGEPQEE`). |
| **SRL-486** (`INS`, 5-G frameshift) | `I3L4D6` / `A0ACP2DBC1` | **19** on `I3L4D6` (`A0ACP2DBC1`: accession not indexed by EBI `/proteins/api/proteomics`, HTTP 404) | **0** (all 19 end ≤ pos 460; `unique=False`) | **No frameshift-tail detection at sequence level.** No PeptideAtlas or ProteomicsDB peptide mapped to `Q86TD4`, `Q86TD4-1`, or `I3L4D6` spans the SRL-486 frameshift tail; all 19 mapped peptides lie strictly in the shared N-terminal region (residues 52–460); 0 peptides map to the frameshift junction or novel 16-aa tail `EGESHHCCPGRDGGCK` (465–486). |
| **SRL-473** (short canonical) | `Q86TD4` | **72** (72 PeptideAtlas, 34 ProteomicsDB) | **0** (min residue = 36) | **No isoform-unique N-terminal junction peptide observed.** All 72 peptides lie in the shared C-terminal domain (≥36) shared with `SRL-932` and `SRL-857`. |
| **Shared C-term control** | `Q86TD4` / `Q86TD4-1` | **75** (480–932 of `Q86TD4-1`) | Positive control | Confirms robust sarcalumenin detection in human proteomics atlases. |

### 2. Tissue Context (Human Protein Atlas, ProteomicsDB, PRIDE)
- **Human Protein Atlas (`ENSG00000185739`):** `Group enriched` — skeletal muscle **478.1 nTPM**, tongue **357.1 nTPM**, **heart muscle 263.9 nTPM**; IHC reliability **`Enhanced`** (antibodies `HPA041535, HPA045520`). HPA does **not** resolve the four `SRL` proteoforms.
- **ProteomicsDB (`Q86TD4`):** **Heart ranks #1** among 11 quantified human tissues (`normalized intensity = 6.43`).
- **PRIDE Archive v2 (`keyword=sarcalumenin`):** 2 projects explicitly match the keyword (`PXD041837`, `PXD001527` — human muscle chronological ageing).
- **Direct PeptideAtlas web endpoint note:** `db.systemsbiology.net/sbeams/cgi/PeptideAtlas/GetProtein` returned a JavaScript bot-challenge page; PeptideAtlas peptide-level mappings were obtained cleanly via the official EBI Proteins API (`/proteins/api/proteomics`).

### 3. Critical Proteomics-RFQ Finding: Carbamidomethyl-Cys (+57.0215 Da) Alkylation on `SRL-486`
In silico tryptic and Lys-C digestion of `SRL-486`'s novel 16-aa frameshift tail (`EGESHHCCPGRDGGCK`, **3 ectopic cysteines** at C477, C478, C485) reveals two actionable facts for the proteomics RFQ (full table in `tryptic_alkylated_diagnostic_peptides.csv`):
1. **Mass-shift correction for `theoretical_transition_candidates.csv`:** When this audit was committed (`a970735`), the locked transition table listed the **unmodified** precursor `[M+2H]2+ = 1137.9480` (neutral `2273.8814 Da`) for `AEEPEEGHQGEGESHHCCPGR`. Since 2026-12-24, `precursor_mz_theoretical` and `fragment_mz_theoretical` in that table assume fixed Carbamidomethyl (C) (+57.021464 Da per Cys, IAA), and the unmodified values are retained in `precursor_mz_unmodified` / `fragment_mz_unmodified`. Under standard DTT/TCEP reduction + IAA alkylation (**2x Carbamidomethyl-Cys = +114.0429 Da**), the true precursor shifts to **neutral `2387.9244 Da`**, **`[M+2H]2+ = 1194.9695`** (+57.0215 m/z) and **`[M+3H]3+ = 796.9821`** (+38.0143 m/z).
2. **Sole usable tryptic target:** Trypsin cleaves after R481, leaving C-terminal `DGGCK` (5 aa, 1 Cys, CAM `535.2060 Da`, `[M+2H]2+ = 268.6103`), which is too short/hydrophilic for standard bottom-up RP-LC-MS/MS. Thus `AEEPEEGHQGEGESHHCCPGR` (21 aa, 2x CAM-Cys) is the sole practical tryptic PRM/SRM target for `SRL-486` (while Lys-C yields the 26-aa 3x CAM-Cys peptide `AEEPEEGHQGEGESHHCCPGRDGGCK`, +171.0644 Da).

---

## Part B: `rs58255304` Population Frequencies and Archaic Hominin Genomes

### 1. Strand and Allele Mapping (Triple-Checked)
- **GRCh38 (+ strand):** `16-4206754-TC-T` (`16:4206755-4206759 CCCCC > CCCC`)
- **GRCh37/hg19 (+ strand, Ensembl REST map):** `16:4256755 TC > T` (`16:4256756-4256760 CCCCC > CCCC`, exact +50,001 bp offset)
- **`SRL` coding strand (- strand):** `GGGGG` (5-G) -> `GGGG` (4-G)
- **`REF` (`CCCCC` + / `5-G` -) = `INS` (frameshift -> `SRL-486`)**
- **`ALT` (`CCCC` + / `4-G` -) = `DEL` (intact ORF -> `SRL-932`)**

### 2. Population Frequencies & Homopolymer QC (`gnomAD v4.1` + `1000 Genomes Phase 3`)
- **gnomAD v4.1 QC status:** `16-4206754-TC-T` has empty filter lists for **exomes** (`filters=[]`, AN=304,584) and **genomes** (`filters=[]`, AN=151,968); the **joint** call carries `filters=['discrepant_frequencies']` with variant-level `flags=[]` (AN=456,552, 57,146 `DEL/DEL` homozygotes). Per-ancestry exome and genome AFs agree closely (NFE 48.5% vs 48.7%, AFR 74.2% vs 75.5%, EAS 27.6% vs 27.9%); the global exome vs genome difference (45.7% vs 54.5% `DEL`) reflects cohort ancestry composition, not a calling artifact.
- **Allele representation and cross-database comparability:** `rs58255304` is a homopolymer indel. Ensembl/dbSNP catalogue a third allele (`CCC`, `CCCCC>CCC`), but no frequency for `CCC` is observed in the queried population datasets (Ensembl population records list only `CCCCC` and `CCCC`), so the cross-database frequency comparison is effectively biallelic (`5-C`/`4-C`). Because homopolymer indel alleles can be normalized or represented differently across callers and catalogues, allele definitions should be checked against the phased sequence before MAFs from different databases are compared directly.
- **Out-of-Africa allele-frequency cline** (`rs58255304_population_frequencies.csv`, `figures/rs58255304_population_ancestry.png`):
  - **African (AFR):** **75.3% DEL / 24.7% INS** (gnomAD v4.1 joint, AN=50,082; 1000G AFR 78.1% DEL, up to 88.4% in LWK, 91.7% in HGDP San, 100% in HGDP Mbuti).
  - **Middle Eastern (MID):** **60.7% DEL / 39.3% INS** (gnomAD v4.1 joint).
  - **Non-Finnish European (NFE):** **48.5% DEL / 51.5% INS** (gnomAD v4.1 joint, AN=226,900; 1000G EUR 49.4% DEL).
  - **Admixed American (AMR):** **40.1% DEL / 59.9% INS** (gnomAD v4.1 joint; 1000G AMR 38.0% DEL).
  - **South Asian (SAS):** **39.2% DEL / 60.8% INS** (gnomAD v4.1 joint; 1000G SAS 38.0% DEL).
  - **East Asian (EAS):** **27.7% DEL / 72.3% INS** (gnomAD v4.1 joint, AN=14,372; 1000G EAS 32.5% DEL, reaching **81.7% INS** in JPT).
  - *Evolutionary caveat:* This out-of-Africa gradient is consistent with neutral serial founder effects / genetic drift and does **not** by itself demonstrate positive selection.

### 3. Archaic & Ancient Hominin Genomes (Primary MPI-EVA VCFs, GRCh37/hg19)

| Individual | Approx. Age | Direct GATK Indel Call (`16:4256755 TC>T`) | snpAD Depth Collapse (`4256755 / 4256756 / 4256757`) | Linked LD-Proxy `rs9924822` (`16:4257286 T>C`, r2=0.988-1.000) |
|---|---|---|---|---|
| **Altai Neanderthal** | ~122 kya | **`1/1` (DEL/DEL)**, AD=2,41, DP=43, QUAL=1305.8 | `41 / 1 / 40` | **`1/1` (C/C)**, DP=35, GQ=140 |
| **Vindija 33.19 Neanderthal** | ~52 kya | **`1/1` (DEL/DEL)**, AD=3,13, DP=16, QUAL=382.5, GQ=39.0 | `17 / 2 / 16` | **`1/1` (C/C)**, DP=25, GQ=105 |
| **Denisova 3** | ~72 kya | **`1/1` (DEL/DEL)**, AD=0,32, DP=32, QUAL=1041.8, GQ=96.3 | `30 / 0 / 29` | **`1/1` (C/C)**, DP=18, GQ=88 |
| **Ust'-Ishim (AMH, Siberia)** | ~45 kya | *(no separate GATK indel VCF in dir)* | `28 / 0 / 28` | **`1/1` (C/C)**, DP=39, GQ=146 |
| **Chagyrskaya Neanderthal** | ~80 kya | *Not callable in `chr16.noRB.vcf.gz` (0 records in window)* | — | — |

**Conclusion:** All three high-coverage archaic hominins (Altai Neanderthal, Vindija 33.19 Neanderthal, and Denisova 3) carry **explicit direct GATK indel calls of `1/1` (`DEL/DEL`, intact 4-G / 932-aa ORF)**, independently corroborated by snpAD depth collapse at `hg19:4256756` and homozygous ancestral `C/C` (`1/1`) at the tightly linked proxy `rs9924822`. Combined with 9/9 non-human primates (Ensembl EPO), the frameshifting 5-G `INS` allele (`SRL-486`) is **not observed in the three high-coverage archaic genomes** (Altai, Vindija 33.19, Denisova 3), consistent with an ancestral `DEL` state. Ust'-Ishim (~45 kya AMH) is inferred `DEL` only indirectly: there is no separate GATK indel VCF in the MPI-EVA directory, and the missing snpAD record at hg19 `4256756` is interpreted as depth 0, alongside the `rs9924822` `1/1` `C/C` proxy. Homopolymer indel calls (`HRun=5`) in ancient DNA also carry calling uncertainty (Altai `AD=2,41`, Vindija `AD=3,13`, Denisova `AD=0,32`). These data do not by themselves establish that the 5-G `INS` is specific to modern *Homo sapiens*.

---

## Primary Data Sources (Archived in `snapshots/`)
1. EBI Proteins API (`https://www.ebi.ac.uk/proteins/api/proteomics/{accession}`) — PeptideAtlas & ProteomicsDB mappings for `Q86TD4`, `Q86TD4-1`, `I3L4D6`, `A0ACP2DBC1`, `A0ACP2B1M9`.
2. Human Protein Atlas (`https://www.proteinatlas.org/ENSG00000185739.json`).
3. ProteomicsDB (`Q86TD4` tissue expression API).
4. PRIDE Archive v2 (`https://www.ebi.ac.uk/pride/ws/archive/v2/search/projects?keyword=sarcalumenin&pageSize=20`).
5. gnomAD v4.1 GraphQL API (`https://gnomad.broadinstitute.org/api`, `16-4206754-TC-T` & `16-4207285-T-C`).
6. Ensembl REST API (`/variation/human/rs58255304?pops=1`, `/variation/human/rs9924822?pops=1`, `/map/human/GRCh38/.../GRCh37`).
7. NCBI dbSNP RefSNP API (`https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/58255304`).
8. MPI-EVA Archaic Hominin VCFs (`http://ftp.eva.mpg.de/neandertal/Vindija/VCF/` — GATK indel VCFs and snpAD VCFs for Altai, Vindija 33.19, Denisova 3, and Ust'-Ishim).
