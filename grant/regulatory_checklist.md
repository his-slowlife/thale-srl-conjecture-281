# Regulatory and compliance checklist v1.0

**For the host institution's research-compliance, biosafety and contracting offices.**
Companion to the [host review packet](host_review_packet.md).

**Not legal or regulatory advice.** Requirements differ by country and institution, and the
host's own compliance offices are the only authority on what applies. This checklist exists
so nothing surfaces late: it lists the approvals a project of this shape usually needs, who
normally owns each one, and the typical lead time, so that the slow items start in parallel
with scientific discussion rather than after it.

**Sponsor status:** independent researcher, no institution, no laboratory, no regulatory
standing. Every item below is the host's to assess and own. Nothing has been obtained.

---

## 1. What this study does and does not involve

Stating the scope precisely removes most of the questions a committee asks first.

**The work involves**

- Established human induced pluripotent stem cell (hiPSC) lines, obtained under existing
  consent.
- Somatic, *in vitro* precision genome editing of a single base in those lines — prime
  editing preferred, subject to host validation.
- Differentiation to cardiomyocytes, maturation culture, and chronic electrical pacing.
- Targeted and intact-mass proteomics, digital PCR, targeted amplicon and long-read
  sequencing, calcium imaging.
- Local haplotype sequencing of the donor lines around `chr16:4206754`.
- Possible viral vectors, **only** in the optional H4 rescue aim, which is outside the base
  award.

**The work does not involve**

| Not involved | Note |
|---|---|
| Human subjects intervention or recruitment | No participants are enrolled; no identifiable recruitment. |
| Human germline modification | Editing is somatic and *in vitro* in hiPSC; no embryos, no gametes, no reproductive use, no transfer to a uterus. |
| Human embryonic stem cells | hiPSC only. |
| Animal work | None in the base scope. |
| Pathogens, select agents, or any enhancement of transmissibility or virulence | No infectious agents are engineered. |
| Gain-of-function research of concern | Not applicable by construction. |
| Clinical, therapeutic or diagnostic application | Explicitly excluded; the geroscience framing is an interpretation, not a finding. |
| Identifiable patient data | No clinical records are used. |

The application's safety statement already records this; a committee asking "is this
germline editing?" can be answered with §1 of this file.

---

## 2. Approval checklist

Status column is for the host to complete. Lead times are typical rather than promised.

| # | Item | Normally owned by | Typical lead time | Status |
|---|---|---|---|---|
| 2.1 | Stem-cell oversight review (ESCRO / SCRO / institutional stem-cell committee, where the jurisdiction requires one for hiPSC editing) | Stem-cell oversight committee | 4–12 weeks | |
| 2.2 | Confirmation that donor consent permits genome editing, derivative generation, and public data release | PI with the line provider / biobank | 1–4 weeks | |
| 2.3 | Human-subjects determination — usually "not human-subjects research" for de-identified established lines, but the determination itself is often required in writing | IRB / REC | 2–6 weeks | |
| 2.4 | Institutional Biosafety Committee registration for genome editing in human cells | IBC / biosafety officer | 4–8 weeks | |
| 2.5 | Separate biosafety approval for viral vectors, if H4 is ever activated | IBC | 4–8 weeks | Not in base scope |
| 2.6 | Material Transfer Agreement(s) for incoming hiPSC lines | Technology transfer / contracts | 4–12 weeks | |
| 2.7 | Check for MTA restrictions on editing, derivative sharing, commercial use, or publication | Contracts office | With 2.6 | |
| 2.8 | Data-protection assessment for donor genotype and haplotype data (GDPR, HIPAA or local equivalent) | Data protection officer | 2–6 weeks | |
| 2.9 | Data management plan consistent with open release of all outcomes, including nulls | PI / library / research office | 1–3 weeks | |
| 2.10 | Export-control screening for outgoing materials, standards and sequence data, if any crosses a border | Export control office | 2–4 weeks | |
| 2.11 | Institutional sign-off to accept an award with indirect costs capped at $20,000 | Sponsored research office | 1–4 weeks | |
| 2.12 | **Signature on Anthropic's non-negotiable program terms — required before review begins, not at award** | Institutional signatory, who may be neither the applicant nor the PI | **Start immediately; often the slowest item** | |
| 2.13 | Eligible Claude Team or Enterprise organisation in place | IT / procurement | 1–6 weeks | |
| 2.14 | Conflict-of-interest disclosure covering the external collaboration | PI / COI office | 1–2 weeks | |
| 2.15 | Core-facility service agreements and quotations (proteomics, sequencing) | PI with core facilities | 2–6 weeks | |
| 2.16 | Chemical and laser safety registration for imaging and MS workflows, if not already held | EHS | Usually held | |
| 2.17 | **Third-party licence check before any transfer to a commercial CRO.** AlphaFold Server outputs carry non-commercial Output Terms; PrimeDesign is AGPL-3.0 for academic use with a separate commercial licence required; PRIDICT2.0 outputs are MIT and unrestricted | PI with technology transfer | 1–2 weeks, only if a commercial CRO is used | |

Item **2.17** applies to almost no academic host and to every commercial CRO. An academic or
nonprofit laboratory may use the whole repository under each component's own terms and needs
no additional permission. The restriction bites only when designs or model outputs are
forwarded outward: **AlphaFold Server outputs and PrimeDesign-derived designs do not go to a
commercial CRO** without confirming commercial rights, while repository-original MIT scripts
and PRIDICT2.0 outputs may be shared freely. If the editing work is done in-house, this item
closes immediately.

Item **2.12** is the one that most often determines whether an application can be submitted
at all, because the program does not begin review until the institution has signed, and
conjecture 281 closes once a group is selected or Anthropic begins testing it itself.
Applications are reviewed on a rolling basis beginning in January 2027.

---

## 3. Parallel-track recommendation

The slow administrative items do not depend on the science being settled, and the science
does not depend on them. Running them in sequence is the most common way a rolling-deadline
application misses its window.

| Track | Items | Can start |
|---|---|---|
| **A — Administrative** | 2.11, 2.12, 2.13, 2.14 | Immediately, before any experiment is agreed |
| **B — Materials and consent** | 2.2, 2.6, 2.7, 2.8 | As soon as candidate donor lines are named |
| **C — Committees** | 2.1, 2.3, 2.4 | Once the editing route is chosen |
| **D — Quotations** | 2.15, plus the two sponsor RFQs | Immediately; both RFQs are drafted and unsent |

Track D is unblocked today: the
[Stage 0 RNA Pilot RFQ](stage0_rna_pilot_RFQ_v1_0.md) and the
[Proteomics Pilot RFQ](proteomics_pilot_RFQ_v1_0.md) are complete quotation
specifications that a core facility or vendor can price without any approval being in
place, and the resulting quotations are themselves a submission requirement.

---

## 4. Open-science and reporting commitments

These are commitments the host is asked to accept, not approvals to obtain.

1. All confirmatory outcomes — positive, negative, null and non-evaluable — are released
   publicly with a dated deviation log.
2. Public release is targeted within six months of award, consistent with the program's
   sharing expectation, subject to the host's publication plans.
3. Applications to the program are **not confidential**, and Anthropic states its own work
   may overlap with what is proposed. The host should assume no secrecy.
4. Analyses reusing datasets underlying the original conjecture are labelled computational
   reproducibility, never independent biological replication.
5. Original code is MIT-licensed and original scientific text CC BY 4.0; third-party
   materials retain their own terms. The AlphaFold Server outputs under
   `analysis/proteoform_biophysics/alphafold_server_run/` are **not** covered by either
   licence and are governed by the non-commercial AlphaFold Server Output Terms of Use;
   publication or redistribution must cite Abramson et al., *Nature* 2024.
6. Use of AI assistance is disclosed, and AI-assisted outputs used scientifically are
   versioned and checked against raw records by the responsible investigators.

---

## 5. What the sponsor has not done

For completeness, so that no item is assumed covered:

- No approvals, determinations or registrations of any kind have been sought or obtained.
- No donor lines have been identified, acquired or genotyped; the
  [haplotype screen](../analysis/donor_haplotype_screening/donor_haplotype_report.md) uses
  public data only.
- No MTAs exist. No vendor or core-facility quotations have been requested; both RFQs are
  unsent.
- No institutional signatory exists, and the program terms are unsigned.
- No external timestamp has been applied, by design: it belongs to the PI-co-signed
  revision immediately before Stage 1, not to a pre-host draft.
- The raw AlphaFold Server archives (~190 MB) are **pending external archival**; no Zenodo
  DOI has been assigned. Only the committed summaries, confidences and rank-0 structures
  are in the repository.
- No third-party commercial licence has been obtained, because no commercial CRO is
  engaged (item 2.17).
- No laboratory, personnel, instrument or facility is committed to this project.

---

**Sergei Goriachev**, independent researcher —
[hello@sergeigoriachev.com](mailto:hello@sergeigoriachev.com)

Nothing in this checklist constitutes legal, regulatory or institutional advice, and no
approval, capability or compliance status is asserted.
