# Draft collaboration terms sheet v1.0

**Non-binding. Not legal advice. Not reviewed by counsel.**

**Version 1.0, 24 December 2026.** Companion to the
[host review packet](host_review_packet.md).

This sheet states the sponsor's opening position on roles, data, authorship, intellectual
property and exit, so that a prospective PI can see the terms before investing time, and
so the institution's contracting office has something concrete to react to. It is written
to be easy to say yes to and easy to amend.

**Status of this document.** It creates no obligation on either party, binds no one, and
has no effect until replaced by an agreement executed by the host institution. Where it
conflicts with the host institution's own policies, **the institution's policies prevail
without negotiation**. Where it conflicts with Anthropic's program terms, which are
non-negotiable, the program terms prevail. The host's sponsored-research or technology-
transfer office should treat this as a term sheet to mark up, not as a contract.

---

## 1. Parties and roles

| Party | Role |
|---|---|
| **Host institution** | Award recipient, employer of record, owner of data and materials generated in its laboratories, institutional signatory. |
| **Lead PI** | Scientific lead and decision-maker for all laboratory work, safety, and the final content of publications. Approves or rejects every protocol element. |
| **Sponsor** (Sergei Goriachev, independent researcher) | Author of the pre-host design package; computational analysis, reproducibility infrastructure, documentation, and application support. No laboratory, no institutional affiliation, no authority over laboratory conduct. |

The sponsor is not eligible to hold the award. Anthropic's Grants FAQ restricts
eligibility to researchers at academic or nonprofit institutions and requires an
institutional signatory who is neither the applicant nor the PI. **Funds flow to the host
institution**, which administers them under its own rules.

### 1.1 What the sponsor is explicitly not

- Not a co-investigator with authority over experiments.
- Not a vendor or subcontractor, unless the institution chooses to create such an
  arrangement.
- Not a party with any claim on the host's laboratory, personnel or facilities.

The PI can overrule the sponsor on any experimental, safety or interpretive question. The
one thing the sponsor asks in return is in §4.3: deviations from the registered design are
documented rather than silent.

---

## 2. Division of labour

| Work package | Owner |
|---|---|
| Donor line selection, consent review, genotyping, haplotype sequencing | Host |
| Genome editing, clone generation, on-target and structural QC | Host |
| hiPSC-CM differentiation, maturation, purity characterisation | Host |
| RNA assay qualification and execution (G1–G5) | Host, against sponsor-supplied designs |
| Proteomics pilots and execution (P0a–P5) | Host and its core facility |
| Chronic pacing and calcium imaging (Stage 2) | Host |
| Experimental design package, assay candidate design, in-silico screens | Sponsor (complete) |
| Power simulation, statistical calibration, final-layout recalibration | Sponsor, approved by host biostatistician |
| Reproducibility infrastructure, checksums, consistency tests, public repository | Sponsor |
| Deviation log, dated amendments, public release packaging | Sponsor, signed off by PI |
| Grant application drafting and supporting material | Sponsor, submitted by host |
| Institutional approvals, biosafety, MTAs, finance | Host |

Sponsor-supplied designs are **candidates, not instructions**. The host is expected to
substitute, reorder or discard them on technical grounds; the
[host capability questionnaire](host_capability_questionnaire.md) asks for exactly those
judgements.

---

## 3. Decision rights

1. **Scientific and laboratory decisions rest with the PI.** This includes editing route,
   differentiation protocol, instrument choice, and whether any experiment proceeds.
2. **Gate outcomes are decided by the prespecified rules**, not by either party's
   preference. The gates are G1–G6 in the
   [Stage 0 assay plan](../protocol/stage0_assay_plan_v1_0.md) and P0a, P0b, P1–P5 in the
   [H2 feasibility plan](../protocol/proteoform_assay_feasibility_v1_0.md).
3. **Safety and compliance decisions rest with the host institution** and are not subject
   to discussion.
4. **Statistical analysis is locked prospectively** and requires the host biostatistician's
   approval. The sponsor cannot activate the
   [statistical addendum](../protocol/statistical_analysis_addendum_v1_0.md) unilaterally;
   it is proposed, not active.
5. **Protocol amendments** after the external freeze must be explicit, prospective, dated,
   and made before confirmatory unblinding. Either party may propose one; the PI approves
   it.
6. **The sponsor has no access to unblinded confirmatory data before the analysis is
   locked.**

---

## 4. Data, materials and records

### 4.1 Ownership

Raw data, cell lines, edited clones, constructs and physical materials generated in the
host's laboratories are the **host institution's property**, governed by its data-
management and materials policies. The sponsor asserts no ownership over any of it.

### 4.2 Access

The sponsor requests working access to processed data and metadata sufficient to perform
the agreed computational analysis and to maintain the public reproducibility record —
typically assay outputs, batch manifests, QC records and sequencing summaries, not
identifiable donor information. Access timing respects blinding: pre-unblinding access is
limited to blinded variance estimates and structural metadata.

### 4.3 Deviations

Deviations from the registered design are recorded in a dated deviation log and published
with the results. This is the sponsor's single substantive ask of the collaboration. **An
endpoint that cannot be measured is reported as non-evaluable rather than replaced** — in
particular, if intact-protein validation fails, RNA is not substituted for the protein
endpoint.

### 4.4 Public release

All confirmatory outcomes, including negative, null and non-evaluable results, are intended
for public release with dated deviations, consistent with the program's sharing
expectation and with the repository's existing open-science policy. Release timing and
embargo accommodate the host's publication plans and any institutional review; the
commitment is that results are released, not that they are released immediately.

### 4.5 Personal data

No identifiable human-subject data is anticipated. Donor consent terms for any hiPSC line
govern what may be released, and the host's determination on that point is final.

---

## 5. Authorship and credit

1. Authorship follows **ICMJE criteria** and the host institution's own rules, with
   contributions described using the **CRediT** taxonomy.
2. The host laboratory performs the experimental work and would normally hold **first and
   senior authorship** on the primary molecular publication.
3. The sponsor expects **co-authorship where ICMJE criteria are met** — conceptualisation,
   methodology, formal analysis, software, data curation, writing — and no authorship
   where they are not. Gift authorship is not sought and ghost authorship is not accepted.
4. **The PI has final authority over manuscript content, journal choice and submission
   timing.**
5. Core-facility staff, students and technicians are credited according to actual
   contribution, not seniority.
6. The pre-host design package is already public and citable at tag
   [`v2.2.1-pre-host`](https://github.com/his-slowlife/thale-srl-conjecture-281/releases/tag/v2.2.1-pre-host);
   it may be cited rather than re-described.
7. Preprint posting is expected and should be agreed at the outset rather than negotiated
   at submission.

---

## 6. Intellectual property

The sponsor's position is deliberately simple, because IP is a common reason
collaborations stall and there is nothing here worth stalling over.

1. **The hypothesis is already public.** It originates in
   [Claude Conjecture Genome Gazing 281](https://conjectures.claude.com/genome-gazing/281),
   published 17 December 2026. No party can claim it as confidential or proprietary.
2. **The design package is already licensed openly**: original code under MIT, original
   scientific text and protocols under CC BY 4.0, third-party materials under their own
   terms. See [`LICENSE`](../LICENSE). The host needs no licence from the sponsor and owes
   no royalty.
   **One carve-out matters in practice.** Two third-party components are not covered by the
   repository's own licences, and an academic host is unaffected by both while a commercial
   CRO is not:
   - **AlphaFold Server outputs** in `analysis/proteoform_biophysics/alphafold_server_run/`
     carry the non-commercial **AlphaFold Server Output Terms of Use**, reproduced verbatim
     in that directory. Publication or redistribution must cite Abramson et al., *Nature*
     2024 and state that further use is governed by those terms.
   - **PrimeDesign** is dual-licensed: AGPL-3.0 for academic and non-commercial research,
     with a separate commercial licence required for for-profit use. **PRIDICT2.0** outputs
     are MIT-licensed and carry no such restriction.

   The operational rule is that an academic or nonprofit host laboratory may use the entire
   package freely, but **AlphaFold Server outputs and PrimeDesign-derived designs are not
   forwarded to a commercial CRO** without confirming commercial rights first. Transfers to
   a commercial CRO are restricted to repository-original MIT scripts and PRIDICT2.0
   outputs. See [regulatory checklist item 2.17](regulatory_checklist.md#2-approval-checklist).
3. **Inventions arising from the host's work belong to the host institution**, under its
   own invention policy. The sponsor claims no ownership, no co-inventorship by default,
   and no option, licence or right of first refusal. Co-inventorship, if it ever arises, is
   a legal question of actual conception, determined by the institution's counsel.
4. **Anthropic's program terms govern anything the program covers** and are
   non-negotiable; nothing in this sheet modifies them.
5. **Nothing in the project depends on confidentiality.** Applications to the program are
   not confidential, Anthropic states its own work may overlap, and the entire repository
   is public. Parties should assume no secrecy and plan accordingly.

If the technology-transfer office nonetheless wants an IP clause, the sponsor's preferred
clause is: *the sponsor assigns and waives any claim to inventions arising from the host's
performance of this work.*

---

## 7. Funding and compensation

1. The planning envelope is **$120,000 cash — including up to $20,000 indirect costs — plus
   $100,000 in Claude credits**, subject to eligibility and competitive review. Funding is
   not implied by this sheet or by the repository.
2. Funds are administered by the host institution. The
   [indicative budget](anthropic_application.md) is a feasibility plan, **not a quotation**;
   the host's finance office reallocates it into institutional salary, fringe, consumables
   and service categories, and host quotations are required before submission.
3. **The base budget assumes no salary, fee or consultancy payment to the sponsor.** If the
   institution prefers to formalise the sponsor's analytical role as a paid consultancy or
   subaward, that is entirely at its discretion, must come out of a revised budget, and is
   not a condition of collaboration.
4. If the institution's indirect requirement is below the $20,000 ceiling, the balance may
   be repurposed to direct cost.
5. If the envelope proves insufficient for the full scope, the preferred response is an
   explicit descope with the limitation stated publicly, not a silently weakened endpoint.
6. The H4 rescue aim is outside the base award and separately resourced.

---

## 8. Stage gates, exit and termination

1. **Either party may withdraw at any time before Stage 1 begins, for any reason, with no
   penalty and no explanation required.** The gate structure exists so that withdrawal is
   a normal outcome rather than a failure.
2. Natural decision points are the end of Stage 0 (G1–G6), the proteomics pre-pilot
   (P0a/P0b), and the intact-workflow validation (P1).
3. If a gate fails, the prespecified consequence applies — amendment, descope, or stop —
   and the result is published as an assay and feasibility report rather than discarded.
4. On withdrawal or termination, the host retains its data and materials; both parties may
   publish their own contributions with appropriate attribution; the sponsor will state
   publicly that the collaboration ended and at which gate, without attributing fault.
5. **Nothing in this project may be used as the basis of a clinical, therapeutic or
   geroprotective claim.** The geroscience framing is an interpretation, not a finding.

---

## 9. Conduct and communication

1. A standing technical call at a cadence the PI sets; written minutes; decisions recorded
   in the repository.
2. The repository is the shared record of truth for design, deviations and analysis.
3. Disagreements are resolved in favour of the PI on laboratory matters and in favour of
   the prespecified rule on analytical matters. Unresolved scientific disagreement is
   published as a stated disagreement rather than suppressed.
4. The sponsor will not represent the host institution, the PI or any laboratory capability
   publicly without written approval, and does not do so now.
5. Use of AI assistance in analysis and drafting is disclosed; all AI-assisted outputs used
   scientifically are versioned, checked against raw records, and reviewed by the
   responsible investigators.

---

## 10. Open items for the first call

These are deliberately unresolved and are the host's to settle.

1. Whether the PI or a postdoc is the named applicant (the FAQ permits either, with PI
   approval).
2. Which office signs the program terms, and how long that takes.
3. Whether a sponsor consultancy or subaward line is wanted at all.
4. Confirmation of the primary H2 denominator. The project owner has already proposed
   `fmol SRL-932 / µg total protein` in the assayed SR-enriched fraction as the primary
   H2 readout, with the within-long-form ratio `932/(932+857)` as a key secondary; this
   baseline is proposed, not active, and awaits PI and Stage 0 sign-off. See the
   [H2 primary-estimand addendum](../protocol/h2_primary_estimand_addendum_v1_0.md).
5. Embargo and preprint policy.
6. Whether Stage 2 (H3) is in scope at all for this laboratory.

---

**Sergei Goriachev**, independent researcher —
[hello@sergeigoriachev.com](mailto:hello@sergeigoriachev.com)

This document is a statement of intent for discussion. It is not a contract, not an offer,
and not legal advice, and it has not been reviewed by a lawyer. No collaboration, funding,
laboratory capability or institutional commitment is asserted or implied.
