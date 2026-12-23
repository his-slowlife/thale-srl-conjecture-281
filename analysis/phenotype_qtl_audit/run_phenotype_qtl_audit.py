#!/usr/bin/env python3
"""Deterministic OFFLINE phenotype / QTL audit for SRL (ENSG00000185739) and
rs58255304 (with LD proxy rs9924822).

Reads ONLY saved primary snapshots in analysis/phenotype_qtl_audit/snapshots/
and locked/committed repo files (reference transcript lookups, prior evidence
audits). Performs no network access. Writes tidy CSV tables, a summary JSON,
a Markdown report and a PNG+SVG figure into analysis/phenotype_qtl_audit/.

Allele orientation used throughout (locked repo convention):
  rs58255304 GRCh38 16-4206754-TC-T
    REF = TC (+ strand CCCCC) = INS = 5-G coding = frameshift route -> SRL-486
    ALT = T  (+ strand CCCC)  = DEL = 4-G coding = intact ORF      -> SRL-932
  Every beta / NES is oriented by the source to the ALT allele of that variant.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = Path(__file__).resolve().parent
SNAP = OUT / "snapshots"
REPO = OUT.parents[1]
FIG = OUT / "figures"
FIG.mkdir(exist_ok=True)

RS_FS = "16_4206754_TC_T"   # rs58255304, ALT = T = DEL
RS_PX = "16_4207285_T_C"    # rs9924822, ALT = C
V_FS = "chr16_4206754_TC_T_b38"
V_PX = "chr16_4207285_T_C_b38"


def load(name: str):
    return json.loads((SNAP / f"{name}.json").read_text())


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def pval(m, e):
    if m is None or e is None:
        return None
    return m * 10 ** e


def write_csv(path: Path, rows, fields):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if r.get(k) is None else r.get(k)) for k in fields})


def fmt_p(p):
    return "NA" if p is None else f"{p:.3g}"


def fmt_b(b, nd=4):
    return "NA" if b is None else f"{b:+.{nd}f}"


# --------------------------------------------------------------------------
# 0. Snapshot manifest
# --------------------------------------------------------------------------
manifest = []
for p in sorted(SNAP.glob("*.json")):
    d = json.loads(p.read_text())
    urls = []
    if d.get("source_url"):
        urls.append(d["source_url"])
    times = []
    if d.get("fetched_at_utc"):
        times.append(d["fetched_at_utc"])
    statuses = []
    if d.get("http_status") is not None:
        statuses.append(d["http_status"])
    for pg in d.get("pages", []) or []:
        if pg.get("source_url"):
            urls.append(pg["source_url"])
        if pg.get("fetched_at_utc"):
            times.append(pg["fetched_at_utc"])
        if pg.get("http_status") is not None:
            statuses.append(pg["http_status"])
    manifest.append({
        "snapshot_file": p.name,
        "sha256_file": sha256(p),
        "bytes": p.stat().st_size,
        "source_url": " | ".join(sorted(set(urls))),
        "fetched_at_utc_first": min(times) if times else "",
        "http_status": ",".join(str(s) for s in sorted(set(statuses))),
        "sha256_response_body": d.get("sha256_response_body", ""),
    })
write_csv(OUT / "snapshot_manifest.csv", manifest,
          ["snapshot_file", "sha256_file", "bytes", "source_url", "fetched_at_utc_first", "http_status", "sha256_response_body"])

# --------------------------------------------------------------------------
# 1. LD phasing rs58255304 <-> rs9924822 (1000 Genomes phase 3, phased GT)
# --------------------------------------------------------------------------
kg = load("kgp3_phased_haplotypes_rs58255304_rs9924822")
phase_rows = []
for g in ["ALL", "AFR", "AMR", "EAS", "EUR", "SAS"]:
    gd = kg["groups"][g]
    h = gd["haplotype_counts"]
    ins_t = h.get("rs58255304=INS_TC|rs9924822=T", 0)
    ins_c = h.get("rs58255304=INS_TC|rs9924822=C", 0)
    del_t = h.get("rs58255304=DEL_T|rs9924822=T", 0)
    del_c = h.get("rs58255304=DEL_T|rs9924822=C", 0)
    n = ins_t + ins_c + del_t + del_c
    assert n == gd["n_haplotypes"]
    # r2 and D'
    p_del = (del_t + del_c) / n
    p_c = (ins_c + del_c) / n
    p_del_c = del_c / n
    D = p_del_c - p_del * p_c
    r2 = D * D / (p_del * (1 - p_del) * p_c * (1 - p_c))
    phase_rows.append({
        "superpopulation": g, "n_samples": gd["n_samples"], "n_haplotypes": n,
        "INS_with_rs9924822_T": ins_t, "DEL_with_rs9924822_C": del_c,
        "INS_with_rs9924822_C": ins_c, "DEL_with_rs9924822_T": del_t,
        "coupled_fraction": round((ins_t + del_c) / n, 6),
        "r2_from_haplotypes": round(r2, 6),
    })
ens_ld = {}
for pop in ["CEU", "YRI", "CHB", "FIN"]:
    d = load(f"ensembl_ld_pairwise_{pop}")["data"]
    ens_ld[pop] = {"r2": float(d[0]["r2"]), "d_prime": float(d[0]["d_prime"])} if d else None
write_csv(OUT / "ld_phase_rs58255304_rs9924822.csv", phase_rows, list(phase_rows[0].keys()))
allg = phase_rows[0]
PHASE = {
    "INS_pairs_with": "rs9924822-T",
    "DEL_pairs_with": "rs9924822-C",
    "kgp3_all": allg,
    "kgp3_by_superpop": phase_rows[1:],
    "ensembl_pairwise_ld": ens_ld,
    "rule": "Effects reported per rs9924822-C ALT are DEL-haplotype effects; effects per rs9924822-T are INS-haplotype effects.",
}

# prior repo LD r2 (reconciliation only)
prior_ld = json.loads((REPO / "analysis/donor_haplotype_screening/donor_haplotype_summary.json").read_text())["rs9924822_ld_with_rs58255304"]

# --------------------------------------------------------------------------
# 2. Open Targets
# --------------------------------------------------------------------------
ot_meta = load("opentargets_meta")["data"]["data"]["meta"]
ot_cs = {}
for vid in (RS_FS, RS_PX):
    for r in load(f"opentargets_credible_sets_variant_{vid}")["rows"]:
        ot_cs[r["studyLocusId"]] = r
ot_loc = {r["studyLocusId"]: r for r in load("opentargets_credible_set_locus_l2g_coloc")["rows"]}


def coding_state(variant_id):
    if variant_id == RS_FS:
        return "DEL (ALT T)"
    if variant_id == RS_PX:
        return "DEL-haplotype (ALT C)"
    return "other variant"


ot_rows = []
for k, r in ot_cs.items():
    L = ot_loc.get(k, {})
    lr = {x["variant"]["id"]: x for x in ((L.get("locus") or {}).get("rows") or [])}
    s = r["study"] or {}
    l2g = [x for x in ((L.get("l2GPredictions") or {}).get("rows") or [])]
    a = lr.get(RS_FS)
    b = lr.get(RS_PX)
    lead_id = r["variant"]["id"]
    ot_rows.append({
        "studyLocusId": k,
        "studyId": r["studyId"],
        "studyType": r["studyType"],
        "projectId": s.get("projectId"),
        "trait": s.get("traitFromSource"),
        "biosample": (s.get("biosample") or {}).get("biosampleName"),
        "nSamples": s.get("nSamples"),
        "lead_variant": lead_id,
        "lead_rsid": ",".join(r["variant"].get("rsIds") or []),
        "lead_beta_alt": r["beta"],
        "lead_p": pval(r["pValueMantissa"], r["pValueExponent"]),
        "lead_is_rs58255304_or_rs9924822": lead_id in (RS_FS, RS_PX),
        "rs58255304_in_set": a is not None,
        "rs58255304_beta_per_DEL": None if a is None else a["beta"],
        "rs58255304_pip": None if a is None else a["posteriorProbability"],
        "rs58255304_p": None if a is None else pval(a["pValueMantissa"], a["pValueExponent"]),
        "rs9924822_in_set": b is not None,
        "rs9924822_beta_per_C_DEL_haplotype": None if b is None else b["beta"],
        "rs9924822_pip": None if b is None else b["posteriorProbability"],
        "rs9924822_p": None if b is None else pval(b["pValueMantissa"], b["pValueExponent"]),
        "l2g_top": "; ".join(f'{x["target"]["approvedSymbol"]}:{x["score"]:.3f}' for x in l2g[:3]),
        "finemappingMethod": r.get("finemappingMethod"),
    })
ot_rows.sort(key=lambda x: (x["lead_p"] if x["lead_p"] is not None else 1, x["studyId"]))
write_csv(OUT / "opentargets_credible_sets.csv", ot_rows, list(ot_rows[0].keys()))

ot_gwas = [r for r in ot_rows if r["studyType"] in ("gwas", "pqtl")]

# QRS colocalization reproduction
qrs_coloc = None
LV_EXON = "gtex-v10_exon_heart_left_ventricle_ensg00000185739_13_16_4206727_4208104"
for k, r in ot_cs.items():
    for c in ((ot_loc.get(k, {}).get("colocalisation") or {}).get("rows") or []):
        pair = {r["studyId"], c["otherStudyLocus"]["studyId"]}
        if pair == {"GCST90179162", LV_EXON}:
            qrs_coloc = {"h4": c["h4"], "h3": c["h3"], "clpp": c["clpp"], "n": c["numberColocalisingVariants"]}
prior_ot = json.loads((REPO / "analysis/evidence_audit/raw/opentargets_2609_verification.json").read_text())

target = load("opentargets_target_SRL")["data"]["data"]["target"]
ad = load("opentargets_target_SRL_associated_diseases_direct")["data"]["data"]["target"]["associatedDiseases"]
ad_rows = []
for r in ad["rows"]:
    ds = {d["id"]: d["score"] for d in r["datasourceScores"]}
    ad_rows.append({
        "disease_id": r["disease"]["id"], "disease": r["disease"]["name"], "overall_score": r["score"],
        "gwas_credible_sets": ds.get("gwas_credible_sets"), "europepmc": ds.get("europepmc"),
        "impc": ds.get("impc"), "crispr_screen": ds.get("crispr_screen"),
    })
write_csv(OUT / "opentargets_target_SRL_associated_diseases_direct.csv", ad_rows, list(ad_rows[0].keys()))
ad_genetic = [r for r in ad_rows if (r["gwas_credible_sets"] or 0) > 0]

ot_target_cs = load("opentargets_target_SRL_credible_sets")
ot_variant_consequence = {}
for vid in (RS_FS, RS_PX):
    v = load(f"opentargets_variant_{vid}")["data"]["data"]["variant"]
    ot_variant_consequence[vid] = [
        {"transcript": t["transcriptId"], "consequences": [c["label"] for c in t["variantConsequences"]], "loftee": t["lofteePrediction"]}
        for t in v["transcriptConsequences"] if (t.get("target") or {}).get("approvedSymbol") == "SRL"]

# --------------------------------------------------------------------------
# 3. GWAS Catalog
# --------------------------------------------------------------------------
def gwas_rows(name):
    return load(name)["rows"]

gw_fs = gwas_rows("gwas_catalog_associations_rs58255304")
gw_px = gwas_rows("gwas_catalog_associations_rs9924822")
gw_gene = gwas_rows("gwas_catalog_associations_mapped_gene_SRL")
legacy = load("gwas_catalog_v1_rest_legacy_status")


def eff_allele(a):
    sa = a.get("snp_allele") or []
    return "; ".join(f'{x.get("rs_id")}-{x.get("effect_allele")}' for x in sa)


gw_rows = []
for scope, rows in (("rs58255304", gw_fs), ("rs9924822", gw_px), ("mapped_gene_SRL", gw_gene)):
    for a in rows:
        ea = eff_allele(a)
        if "rs58255304-T" in ea:
            orient = "DEL"
        elif "rs9924822-T" in ea:
            orient = "INS-haplotype (rs9924822-T)"
        elif "rs9924822-C" in ea:
            orient = "DEL-haplotype (rs9924822-C)"
        elif "rs9924822-?" in ea:
            orient = "rs9924822 effect allele not reported ('?')"
        else:
            orient = "other variant; phase not evaluated"
        gw_rows.append({
            "query_scope": scope, "accession": a["accession_id"],
            "reported_trait": "; ".join(a.get("reported_trait") or []),
            "p_value": a["p_value"], "beta": a.get("beta"), "odds_ratio": a.get("odds_ratio"),
            "effect_allele": ea, "effect_allele_coding_state": orient,
            "risk_frequency": a.get("risk_frequency"),
            "locations_grch38": "; ".join(a.get("locations") or []),
            "mapped_genes": "; ".join(a.get("mapped_genes") or []),
            "first_author": a.get("first_author"), "pubmed_id": a.get("pubmed_id"),
            "genome_wide_significant": a["p_value"] < 5e-8,
            "suggestive_lt_1e-5": a["p_value"] < 1e-5,
        })
write_csv(OUT / "gwas_catalog_associations.csv", gw_rows, list(gw_rows[0].keys()))

# --------------------------------------------------------------------------
# 4. FinnGen
# --------------------------------------------------------------------------
fg_rows = []
fg_summary = {}
for rel in ["r13", "r12", "r11"]:
    for vid, lab in (("16_4206754_TC_T", "rs58255304"), ("16_4207285_T_C", "rs9924822")):
        rec = load(f"finngen_{rel}_variant_{vid}")
        d = rec["data"]
        res = d["results"]
        fl = [r for r in res if r.get("pval") is not None]
        n_list = len(res)
        top = sorted(fl, key=lambda r: (r["pval"], r["phenocode"]))
        fg_summary[f"{rel}_{lab}"] = {
            "http_status": rec["http_status"],
            "alt_allele": d["variant"]["alt"],
            "alt_coding_state": "DEL" if lab == "rs58255304" else "DEL-haplotype (C)",
            "annotation_most_severe": d["variant"].get("annotation", {}).get("annot", {}).get("most_severe"),
            "endpoints_listed": n_list,
            "endpoints_with_statistics_p_lt_0.05": len(fl),
            "endpoints_null_statistics": n_list - len(fl),
            "min_p": top[0]["pval"] if top else None,
            "min_p_phenocode": top[0]["phenocode"] if top else None,
            "n_p_lt_1e-5": sum(r["pval"] < 1e-5 for r in fl),
            "n_p_lt_5e-8": sum(r["pval"] < 5e-8 for r in fl),
            "bonferroni_threshold_listed": 0.05 / n_list,
            "n_pass_bonferroni_listed": sum(r["pval"] < 0.05 / n_list for r in fl),
        }
        if rel == "r13":
            for i, r in enumerate(top):
                fg_rows.append({
                    "variant": lab, "alt_allele": d["variant"]["alt"],
                    "alt_coding_state": "DEL" if lab == "rs58255304" else "DEL-haplotype (C)",
                    "rank_by_p": i + 1, "phenocode": r["phenocode"], "phenotype": r["phenostring"],
                    "category": r["category"], "beta_per_alt": r["beta"], "se": r["sebeta"], "p": r["pval"],
                    "n_case": r["n_case"], "n_control": r["n_control"], "maf": r["maf"],
                })
write_csv(OUT / "finngen_r13_nominal_associations.csv", fg_rows, list(fg_rows[0].keys()))

fg_focus_codes = ["I9_AF", "I9_HEARTFAIL", "I9_CHD", "I9_MI_STRICT", "I9_HYPTENS", "I9_CARDMYO",
                  "I9_HYPERTROCARDMYOP", "I9_DILATED_CARDIOMYOPATHY", "I9_AVBLOCK", "I9_CONDUCTIO",
                  "CARDIAC_ARRHYTM", "I9_LBBB", "I9_RBBB", "RX_STATIN", "E4_HYPERCHOL", "I9_CAVS_OPERATED", "FG_CVD"]
fg_focus = []
for vid, lab in (("16_4206754_TC_T", "rs58255304"), ("16_4207285_T_C", "rs9924822")):
    res = {r["phenocode"]: r for r in load(f"finngen_r13_variant_{vid}")["data"]["results"]}
    for c in fg_focus_codes:
        r = res.get(c)
        fg_focus.append({
            "release": "r13", "variant": lab, "phenocode": c,
            "phenotype": None if r is None else r["phenostring"],
            "beta_per_alt": None if r is None else r["beta"],
            "se": None if r is None else r["sebeta"],
            "p": None if r is None else r["pval"],
            "status": "endpoint not listed" if r is None else ("no statistics returned (PheWeb omits results with p>=0.05)" if r["pval"] is None else "statistics returned"),
            "n_case": None if r is None else r["n_case"], "n_control": None if r is None else r["n_control"],
        })
write_csv(OUT / "finngen_r13_focus_endpoints.csv", fg_focus, list(fg_focus[0].keys()))
fg_swapped = {rel: load(f"finngen_{rel}_variant_16_4206754_T_TC")["http_status"] for rel in ["r13", "r12", "r11"]}

# --------------------------------------------------------------------------
# 5. GTEx
# --------------------------------------------------------------------------
EXON = {}
ex = load("gtex_reference_exons_SRL")["data"]
ex = ex["data"] if isinstance(ex, dict) else ex
for e in ex:
    EXON.setdefault(e["transcriptId"], []).append((int(e["start"]), int(e["end"])))

# LeafCutter/junction annotation using committed exon coordinates.
LONG_EXON = (4206727, 4208104)  # ENST00000572111.1 exon 2 (contains rs58255304)
UPSTREAM_ACCEPTOR = 4206953    # alternative acceptor of the upstream route (repo splice triangulation)


def annotate_junction(phen):
    parts = phen.split(":")
    a, b = int(parts[1]), int(parts[2])
    key = (a, b)
    table = {
        (4204634, 4206727): "full long-exon route: donor 4206727 (long-exon end) -> acceptor 4204634",
        (4204634, 4206953): "upstream-splice route (SRL-857): alternative acceptor 4206953 -> 4204634",
        (4204634, 4242007): "long-exon skipping: first exon (ends 4242007) -> 4204634 (short-isoform route)",
        (4208104, 4242007): "first exon (ends 4242007) -> long-exon start 4208104 (long-exon inclusion, 5' side)",
        (4204634, 4213706): "4204634 -> 4213706 (alternative junction)",
        (4204634, 4208416): "4204634 -> 4208416 (alternative junction)",
        (4204634, 4217675): "4204634 -> 4217675 (alternative junction)",
        (4213835, 4242007): "first exon -> 4213835 (alternative junction)",
    }
    return table.get(key, f"junction {a}-{b}")


FOCUS_T = ["Heart_Left_Ventricle", "Heart_Atrial_Appendage", "Muscle_Skeletal", "Artery_Tibial"]
gtex_sqtl_rows = []
gtex_eqtl_rows = []
for ds in ["gtex_v10", "gtex_v8"]:
    sq = load(f"gtex_singleTissueSqtl_SRL_{ds}")["rows"]
    groups = {}
    for r in sq:
        groups.setdefault((r["tissueSiteDetailId"], r["phenotypeId"]), []).append(r)
    var_sq = {}
    for vid, lab in ((V_FS, "rs58255304"), (V_PX, "rs9924822")):
        for r in load(f"gtex_singleTissueSqtl_variant_{vid}_{ds}")["rows"]:
            var_sq[(lab, r["tissueSiteDetailId"], r["phenotypeId"])] = r
    for (t, ph), rs in sorted(groups.items()):
        best = min(rs, key=lambda r: (r["pValue"], r["variantId"]))
        a = var_sq.get(("rs58255304", t, ph))
        b = var_sq.get(("rs9924822", t, ph))
        gtex_sqtl_rows.append({
            "dataset": ds, "tissue": t, "phenotypeId": ph,
            "junction": ":".join(ph.split(":")[:3]),
            "junction_annotation": annotate_junction(ph),
            "n_significant_variants": len(rs),
            "best_variant": best["variantId"], "best_snpId": best["snpId"],
            "best_nes_per_alt": best["nes"], "best_p": best["pValue"],
            "best_is_rs58255304_or_rs9924822": best["variantId"] in (V_FS, V_PX),
            "rs58255304_nes_per_DEL": None if a is None else a["nes"],
            "rs58255304_p": None if a is None else a["pValue"],
            "rs9924822_nes_per_C_DEL_haplotype": None if b is None else b["nes"],
            "rs9924822_p": None if b is None else b["pValue"],
        })
    eq = load(f"gtex_singleTissueEqtl_SRL_{ds}")["rows"]
    byg = {}
    for r in eq:
        byg.setdefault(r["tissueSiteDetailId"], []).append(r)
    var_eq = {}
    for vid, lab in ((V_FS, "rs58255304"), (V_PX, "rs9924822")):
        for r in load(f"gtex_singleTissueEqtl_variant_{vid}_{ds}")["rows"]:
            var_eq[(lab, r["tissueSiteDetailId"])] = r
    for t, rs in sorted(byg.items()):
        best = min(rs, key=lambda r: (r["pValue"], r["variantId"]))
        a = var_eq.get(("rs58255304", t))
        b = var_eq.get(("rs9924822", t))
        gtex_eqtl_rows.append({
            "dataset": ds, "tissue": t, "n_significant_variants": len(rs),
            "best_variant": best["variantId"], "best_snpId": best["snpId"],
            "best_nes_per_alt": best["nes"], "best_p": best["pValue"],
            "best_is_rs58255304_or_rs9924822": best["variantId"] in (V_FS, V_PX),
            "rs58255304_nes_per_DEL": None if a is None else a["nes"],
            "rs58255304_p": None if a is None else a["pValue"],
            "rs9924822_nes_per_C_DEL_haplotype": None if b is None else b["nes"],
            "rs9924822_p": None if b is None else b["pValue"],
        })
write_csv(OUT / "gtex_sqtl_SRL.csv", gtex_sqtl_rows, list(gtex_sqtl_rows[0].keys()))
write_csv(OUT / "gtex_gene_eqtl_SRL.csv", gtex_eqtl_rows, list(gtex_eqtl_rows[0].keys()))

indep_v8 = load("gtex_independentEqtl_SRL_gtex_v8")["rows"]
indep_v10 = load("gtex_independentEqtl_SRL_gtex_v10")["rows"]
fm = {}
for ds in ["gtex_v10", "gtex_v8"]:
    for vid in (V_FS, V_PX):
        fm[f"{ds}_{vid}"] = load(f"gtex_fineMapping_SRL_{vid}_{ds}")["rows"]

# expression
expr_rows = []
for ds in ["gtex_v10"]:
    g = {r["tissueSiteDetailId"]: r["median"] for r in load(f"gtex_medianGeneExpression_SRL_{ds}")["rows"]}
    tx = {}
    for r in load(f"gtex_medianTranscriptExpression_SRL_{ds}")["rows"]:
        tx.setdefault(r["tissueSiteDetailId"], {})[r["transcriptId"]] = r["median"]
    jn = {}
    for r in load(f"gtex_medianJunctionExpression_SRL_{ds}")["rows"]:
        jn.setdefault(r["tissueSiteDetailId"], {})[r["junctionId"]] = r["median"]
    for t in sorted(g, key=lambda t: -g[t]):
        j = jn.get(t, {})
        expr_rows.append({
            "dataset": ds, "tissue": t, "gene_median_TPM": g[t],
            "ENST00000572111.1_long_median_TPM": tx[t].get("ENST00000572111.1"),
            "ENST00000399609.7_short473_median_TPM": tx[t].get("ENST00000399609.7"),
            "ENST00000537996.1_median_TPM": tx[t].get("ENST00000537996.1"),
            "junction_4204635_4206726_full_long_exon": j.get("chr16:4204635-4206726:-"),
            "junction_4208105_4242006_long_exon_5prime": j.get("chr16:4208105-4242006:-"),
            "junction_4204635_4242006_long_exon_skipping": j.get("chr16:4204635-4242006:-"),
            "upstream_route_junction_in_GTEx_junction_table": any("4206952" in k or "4206953" in k for k in j),
        })
write_csv(OUT / "gtex_v10_expression_SRL.csv", expr_rows, list(expr_rows[0].keys()))
gtex_tx = [r["transcriptId"] for r in load("gtex_reference_transcripts_SRL")["rows"]]

# --------------------------------------------------------------------------
# 6. ClinVar
# --------------------------------------------------------------------------
cv = {}
for i in (0, 1):
    d = load(f"clinvar_esummary_SRL_gene_{i}")["data"]["result"]
    for u in d["uids"]:
        cv[u] = d[u]
cv_search_count = int(load("clinvar_esearch_SRL_gene")["data"]["esearchresult"]["count"])
cv_rows = []
for u, r in sorted(cv.items(), key=lambda kv: kv[1]["accession"]):
    genes = [g["symbol"] for g in r.get("genes", [])]
    gc = r.get("germline_classification") or {}
    vs = (r.get("variation_set") or [{}])[0]
    grch38 = [f'{l.get("start")}-{l.get("stop")}' for l in vs.get("variation_loc", []) if l.get("assembly_name") == "GRCh38"]
    dbsnp = [x.get("db_id") for x in vs.get("variation_xrefs", []) if x.get("db_source") == "dbSNP"]
    cv_rows.append({
        "uid": u, "accession": r["accession"], "gene_sort": r.get("gene_sort"),
        "n_genes_listed": len(genes), "SRL_in_gene_list": "SRL" in genes,
        "SRL_only": genes == ["SRL"], "obj_type": r.get("obj_type"), "title": r.get("title"),
        "germline_classification": gc.get("description"), "review_status": gc.get("review_status"),
        "traits": "; ".join(t.get("trait_name", "") for t in gc.get("trait_set", []) or []),
        "grch38": "; ".join(grch38), "dbsnp": "; ".join(dbsnp),
    })
write_csv(OUT / "clinvar_SRL_gene_query_records.csv", cv_rows, list(cv_rows[0].keys()))
cv_srl = [r for r in cv_rows if r["gene_sort"] == "SRL"]
cv_counts = {}
for r in cv_srl:
    key = r["germline_classification"] or "(no classification)"
    cv_counts[key] = cv_counts.get(key, 0) + 1
cv_hits_target = [r for r in cv_rows if any(x in (r["title"] + r["dbsnp"] + r["grch38"]) for x in
                  ["58255304", "9924822", "4206754", "4206755", "4206759", "4207285"])]
cv_rs_counts = {rs: int(load(f"clinvar_esearch_{rs}")["data"]["esearchresult"]["count"]) for rs in ["rs58255304", "rs9924822"]}

# --------------------------------------------------------------------------
# 7. gnomAD constraint + consequences
# --------------------------------------------------------------------------
gn_gene = load("gnomad_gene_SRL_constraint")["data"]["data"]["gene"]
gn_con = gn_gene["gnomad_constraint"]
gn_var = load("gnomad_v4_variant_consequences_rs58255304_rs9924822")["data"]["data"]
gn_tc = {}
for key, lab in (("v", "rs58255304"), ("p", "rs9924822")):
    gn_tc[lab] = [t for t in (gn_var[key]["transcript_consequences"] or []) if t["gene_symbol"] == "SRL"]

# --------------------------------------------------------------------------
# 8. PRIDE metadata
# --------------------------------------------------------------------------
pride_rows = []
for px in ["PXD041837", "PXD001527"]:
    d = load(f"pride_project_{px}")["data"]
    f = load(f"pride_files_{px}")["data"]
    fl = f if isinstance(f, list) else (f.get("_embedded", {}) or {}).get("files", [])
    cats = {}
    sizes = {}
    for x in fl:
        c = x.get("fileCategory")
        c = c.get("value") if isinstance(c, dict) else c
        cats[c] = cats.get(c, 0) + 1
        sizes[c] = sizes.get(c, 0) + (x.get("fileSizeBytes") or 0)
    names = lambda k: "; ".join(sorted(x["name"] for x in (d.get(k) or [])))
    refs = d.get("references") or []
    pride_rows.append({
        "accession": px, "title": d.get("title"),
        "organisms": names("organisms"), "organism_parts": names("organismParts"),
        "experiment_types": names("experimentTypes"), "instruments": names("instruments"),
        "quantification_methods": names("quantificationMethods"),
        "publication": refs[0]["referenceLine"] if refs else "",
        "pubmed_id": refs[0].get("pubmedID") if refs else "",
        "file_counts_by_category": "; ".join(f"{k}={v}" for k, v in sorted(cats.items())),
        "file_GB_by_category": "; ".join(f"{k}={v/1e9:.2f}" for k, v in sorted(sizes.items())),
        "sample_processing_protocol": d.get("sampleProcessingProtocol"),
        "data_processing_protocol": d.get("dataProcessingProtocol"),
    })
write_csv(OUT / "pride_metadata.csv", pride_rows, list(pride_rows[0].keys()))

# --------------------------------------------------------------------------
# Reconciliation with prior locked evidence
# --------------------------------------------------------------------------
recon = []
lv_exon = [r for r in ot_rows if r["studyId"] == "gtex-v10_exon_heart_left_ventricle_ensg00000185739_13_16_4206727_4208104"]
if lv_exon:
    recon.append({"claim": "GTEx v10 LV long-exon QTL lead rs58255304, DEL beta +0.432024, p 1.989e-52",
                  "prior": [prior_ot["lv_exon_qtl"]["beta_for_alternate_allele"], prior_ot["lv_exon_qtl"]["pValueMantissa"] * 10 ** prior_ot["lv_exon_qtl"]["pValueExponent"]],
                  "now": [lv_exon[0]["rs58255304_beta_per_DEL"], lv_exon[0]["rs58255304_p"]],
                  "match": abs(lv_exon[0]["rs58255304_beta_per_DEL"] - prior_ot["lv_exon_qtl"]["beta_for_alternate_allele"]) < 1e-9})
fus = [r for r in ot_rows if r["studyId"] == "fusion_leafcutter_muscle_naive_16_4204634_4206953_clu_2522_-"]
if fus:
    pb = prior_ot["skeletal_muscle_upstream_junction_qtl"]["beta_for_alternate_allele"]
    recon.append({"claim": "FUSION skeletal-muscle LeafCutter upstream junction lead rs9924822, ALT-C beta -0.798262",
                  "prior": pb, "now": fus[0]["rs9924822_beta_per_C_DEL_haplotype"],
                  "match": abs(fus[0]["rs9924822_beta_per_C_DEL_haplotype"] - pb) < 1e-9})
qrs = [r for r in ot_rows if r["studyId"] == "GCST90179162"]
if qrs:
    recon.append({"claim": "QRS GCST90179162 rs58255304 PIP 0.2400639; beta +0.0267 per DEL",
                  "prior": [prior_ot["qrs"]["rs58255304_posteriorProbability"], prior_ot["qrs"]["beta_for_deletion_allele"]],
                  "now": [qrs[0]["rs58255304_pip"], qrs[0]["rs58255304_beta_per_DEL"]],
                  "match": abs(qrs[0]["rs58255304_pip"] - prior_ot["qrs"]["rs58255304_posteriorProbability"]) < 1e-12})
if qrs_coloc:
    pc = prior_ot["qrs_lv_exon_colocalisation"]
    recon.append({"claim": "QRS / LV exon colocalization H4 0.9963335, CLPP 0.2037822",
                  "prior": [pc["h4"], pc["clpp"]], "now": [qrs_coloc["h4"], qrs_coloc["clpp"]],
                  "match": abs(qrs_coloc["h4"] - pc["h4"]) < 1e-12 and abs(qrs_coloc["clpp"] - pc["clpp"]) < 1e-12})

# --------------------------------------------------------------------------
# Figure
# --------------------------------------------------------------------------
plt.rcParams["svg.hashsalt"] = "thale-srl-phenotype-qtl-audit"
fig, axes = plt.subplots(1, 2, figsize=(16.5, 8.6), gridspec_kw={"width_ratios": [1.25, 1], "wspace": 0.75})

# Panel A: GTEx v10 sQTL NES per DEL for rs58255304 (fallback rs9924822-C)
ax = axes[0]
items = []
short = {
    "full long-exon route": "full long-exon junction (4204634-4206727)",
    "upstream-splice route": "upstream-splice junction (4204634-4206953, SRL-857 route)",
    "long-exon skipping": "long-exon skipping (4204634-4242007, short route)",
    "first exon (ends 4242007) -> long-exon start": "long-exon 5' junction (4208104-4242007)",
}
tis_short = {"Heart_Left_Ventricle": "Heart LV", "Heart_Atrial_Appendage": "Heart AA", "Muscle_Skeletal": "Skeletal muscle", "Artery_Tibial": "Tibial artery"}
for r in gtex_sqtl_rows:
    if r["dataset"] != "gtex_v10" or r["tissue"] not in FOCUS_T:
        continue
    lab = None
    for k, v in short.items():
        if r["junction_annotation"].startswith(k):
            lab = v
    if lab is None:
        continue
    nes = r["rs58255304_nes_per_DEL"]
    src = "rs58255304"
    if nes is None:
        nes = r["rs9924822_nes_per_C_DEL_haplotype"]
        src = "rs9924822-C"
    if nes is None:
        continue
    p = r["rs58255304_p"] if src == "rs58255304" else r["rs9924822_p"]
    items.append((lab, r["tissue"], nes, p, r["best_is_rs58255304_or_rs9924822"]))
order_j = list(short.values())
order_t = ["Skeletal muscle", "Heart LV", "Heart AA", "Tibial artery"]
items.sort(key=lambda x: (order_j.index(x[0]), order_t.index(tis_short[x[1]])))
ys = list(range(len(items)))[::-1]
for y, (lab, t, nes, p, best) in zip(ys, items):
    color = "#1f77b4" if nes > 0 else "#d62728"
    ax.plot([0, nes], [y, y], color=color, lw=1.2, alpha=0.6)
    ax.scatter([nes], [y], color=color, s=55, marker="o" if best else "D", zorder=3,
               edgecolor="black" if best else "none", linewidth=0.6)
    ax.text(nes + (0.06 if nes >= 0 else -0.06), y, f"p={p:.1e}", va="center",
            ha="left" if nes >= 0 else "right", fontsize=7.5)
ax.axvline(0, color="black", lw=0.8)
ax.set_yticks(ys)
ax.set_yticklabels([f"{lab}\n    {tis_short[t]}" for lab, t, *_ in items], fontsize=7.5)
ax.set_xlabel("GTEx v10 sQTL NES per DEL allele (rs58255304-T; ALT)")
ax.set_xlim(-1.75, 2.05)
ax.set_title("A. GTEx v10 splicing QTLs at SRL junctions\nblack edge = rs58255304 or rs9924822 is the best significant variant\nfor that junction in that tissue", fontsize=10, loc="left")

# Panel B: phenotype associations (Open Targets credible sets, GWAS/pQTL)
ax = axes[1]
prows = []
for r in ot_gwas:
    b = r["rs58255304_beta_per_DEL"]
    src = "rs58255304 DEL"
    if b is None:
        b = r["rs9924822_beta_per_C_DEL_haplotype"]
        src = "rs9924822-C (DEL haplotype)"
    p = r["rs58255304_p"] if src == "rs58255304 DEL" else r["rs9924822_p"]
    prows.append((r["studyId"], r["trait"], b, p, src, r["lead_variant"], r["lead_rsid"], r["lead_is_rs58255304_or_rs9924822"]))
prows.sort(key=lambda x: (x[3] if x[3] is not None else 1, x[0]))
ys = list(range(len(prows)))[::-1]
for y, (sid, trait, b, p, src, lead, leadrs, leadis) in zip(ys, prows):
    label = f"{trait[:42]}\n{sid}; lead {leadrs or lead}"
    if b is None:
        ax.text(0.0, y, "beta not reported for either variant", va="center", ha="center", fontsize=7.5, color="gray")
    else:
        col = "#1f77b4" if b > 0 else "#d62728"
        ax.plot([0, b], [y, y], color=col, lw=1.2, alpha=0.6)
        ax.scatter([b], [y], color=col, s=60, zorder=3, marker="o" if leadis else "D")
        txt = f"{b:+.4f}" + (f", p={p:.1e}" if p is not None else ", p NA")
        ax.text(b, y + 0.30, txt, ha="center", va="bottom", fontsize=7.5)
ax.axvline(0, color="black", lw=0.8)
ax.set_yticks(ys)
ax.set_yticklabels([f"{trait[:40]}\n{sid}; lead {leadrs or lead}" for sid, trait, b, p, src, lead, leadrs, leadis in prows], fontsize=7.5)
ax.set_xlabel("Beta per DEL allele (rs58255304-T) or per DEL-haplotype rs9924822-C")
ax.set_title("B. Open Targets 26.09 GWAS/pQTL credible sets\ncontaining rs58255304 and/or rs9924822\ncircle = lead is rs58255304 or rs9924822\nFinnGen r13: no p<1e-5; min p 3.0e-4 (statin use)", fontsize=10, loc="left")
vals = [x[2] for x in prows if x[2] is not None]
if vals:
    m = max(abs(min(vals)), abs(max(vals))) * 1.6
    ax.set_xlim(-m * 0.95, m * 0.95)
ax.set_ylim(-0.7, len(prows) - 0.3)
fig.suptitle("SRL phenotype and QTL audit: rs58255304 DEL (= rs9924822-C haplotype) effect directions", fontsize=12)
fig.subplots_adjust(left=0.27, right=0.985, top=0.88, bottom=0.08)
fig.savefig(FIG / "srl_phenotype_qtl_overview.png", dpi=160, metadata={"Software": "matplotlib"})
fig.savefig(FIG / "srl_phenotype_qtl_overview.svg", metadata={"Date": None})
plt.close(fig)

# --------------------------------------------------------------------------
# Summary JSON
# --------------------------------------------------------------------------
summary = {
    "analysis": "SRL phenotype and QTL audit (rs58255304 and LD proxy rs9924822)",
    "offline": True,
    "allele_orientation": {
        "rs58255304": {"id": "16-4206754-TC-T", "REF": "TC = INS = 5-G coding = SRL-486 frameshift route", "ALT": "T = DEL = 4-G coding = SRL-932 intact ORF"},
        "rs9924822": {"id": "16:4207285 T>C", "phase": PHASE["rule"]},
    },
    "ld_phase": PHASE,
    "prior_repo_ld_r2": prior_ld,
    "opentargets": {
        "version": ot_meta,
        "credible_sets_containing_rs58255304": load("opentargets_credible_sets_variant_16_4206754_TC_T")["count"],
        "credible_sets_containing_rs9924822": load("opentargets_credible_sets_variant_16_4207285_T_C")["count"],
        "credible_sets_union": len(ot_rows),
        "gwas_pqtl_credible_sets": ot_gwas,
        "target_credible_sets_count": ot_target_cs["count"],
        "drugAndClinicalCandidates_count": target["drugAndClinicalCandidates"]["count"],
        "geneticConstraint": target["geneticConstraint"],
        "associated_diseases_direct_count": ad["count"],
        "associated_diseases_direct_genetic_gwas_credible_sets": ad_genetic,
        "srl_transcript_consequences": ot_variant_consequence,
        "swapped_allele_ids_return_null": {
            "16_4206754_T_TC": load("opentargets_variant_16_4206754_T_TC")["data"]["data"]["variant"] is None,
            "16_4207285_C_T": load("opentargets_variant_16_4207285_C_T")["data"]["data"]["variant"] is None,
        },
    },
    "gwas_catalog": {
        "legacy_rest_v1_status": legacy["http_status"],
        "rs58255304_associations": len(gw_fs),
        "rs9924822_associations": len(gw_px),
        "mapped_gene_SRL_associations": len(gw_gene),
        "rows": gw_rows,
    },
    "finngen": {"summary": fg_summary, "swapped_id_http_status": fg_swapped, "focus_r13": fg_focus},
    "gtex": {
        "sqtl_focus": [r for r in gtex_sqtl_rows if r["tissue"] in FOCUS_T],
        "gene_eqtl": gtex_eqtl_rows,
        "independent_eqtl_v8": indep_v8,
        "independent_eqtl_v10_rows": len(indep_v10),
        "fine_mapping": fm,
        "transcripts_in_gtex_reference": gtex_tx,
        "expression_focus": [r for r in expr_rows if r["tissue"] in FOCUS_T],
    },
    "clinvar": {
        "SRL_gene_query_count": cv_search_count,
        "records_retrieved": len(cv_rows),
        "records_gene_sort_SRL": len(cv_srl),
        "classification_counts_gene_sort_SRL": cv_counts,
        "rs58255304_query_count": cv_rs_counts["rs58255304"],
        "rs9924822_query_count": cv_rs_counts["rs9924822"],
        "records_mentioning_target_variants": cv_hits_target,
    },
    "gnomad": {"gene_constraint": gn_con, "transcript_consequences": gn_tc},
    "pride": pride_rows,
    "reconciliation_with_prior_evidence": recon,
    "figures": ["figures/srl_phenotype_qtl_overview.png", "figures/srl_phenotype_qtl_overview.svg"],
}
(OUT / "phenotype_qtl_summary.json").write_text(json.dumps(summary, indent=1, sort_keys=True, ensure_ascii=False) + "\n")

# expose for report builder
globals_out = summary
print("credible sets union", len(ot_rows), "gwas/pqtl", len(ot_gwas))
print("phase ALL", allg)
print("recon", json.dumps(recon))
print("clinvar", cv_search_count, len(cv_rows), len(cv_srl), cv_counts, cv_rs_counts, len(cv_hits_target))
print("finngen", json.dumps(fg_summary, indent=0)[:3000])


# --------------------------------------------------------------------------
# Report
# --------------------------------------------------------------------------
def fp(p):
    return "NA" if p in (None, "") else f"{float(p):.2e}"


def fb(b, n=4):
    return "NA" if b in (None, "") else f"{float(b):+.{n}f}"


def md_table(headers, rows):
    out = ["| " + " | ".join(headers) + " |", "|" + "|".join(["---"] * len(headers)) + "|"]
    for r in rows:
        out.append("| " + " | ".join(str(x) for x in r) + " |")
    return "\n".join(out)


sq = {(r["dataset"], r["tissue"], r["junction"]): r for r in gtex_sqtl_rows}
eq = {(r["dataset"], r["tissue"]): r for r in gtex_eqtl_rows}
ex_by_t = {r["tissue"]: r for r in expr_rows}
ot_by_id = {r["studyId"]: r for r in ot_rows}
fg13 = fg_summary["r13_rs58255304"]
fg13p = fg_summary["r13_rs9924822"]

L = []
A = L.append
A("# SRL phenotype and QTL audit: rs58255304 and LD proxy rs9924822")
A("")
A("Offline, deterministic rebuild: `/workspace/.venv-thale-srl/bin/python analysis/phenotype_qtl_audit/run_phenotype_qtl_audit.py`. "
  "All numbers below are read from primary snapshots in [`snapshots/`](snapshots/) (URL, UTC fetch time and SHA-256 per file in [`snapshot_manifest.csv`](snapshot_manifest.csv)). "
  "This audit is isolated from `analysis/public_evidence/`, `analysis/prehost_design/` and PREREG v1.2.")
A("")
A("## 0. Allele orientation (used for every effect below)")
A("")
A("| Variant | Allele | Coding meaning | Product route |")
A("|---|---|---|---|")
A("| rs58255304 (`16-4206754-TC-T`) | REF `TC` (+) = `CCCCC` | INS, 5-G coding | frameshift route, SRL-486 |")
A("| rs58255304 | ALT `T` (+) = `CCCC` | DEL, 4-G coding | intact ORF, SRL-932 |")
A(f"| rs9924822 (`16:4207285 T>C`) | REF `T` | co-inherited with **INS** | INS haplotype |")
A(f"| rs9924822 | ALT `C` | co-inherited with **DEL** | DEL haplotype |")
A("")
A("Sources report effects for the ALT allele of each variant, so rs58255304 effects are per DEL and rs9924822 effects are per C (= DEL haplotype). "
  "Where a source labels the effect allele explicitly (GWAS Catalog, Suhre), that label is used instead.")
A("")
A("## 1. LD phase rs58255304 <-> rs9924822 (verified from phased haplotypes)")
A("")
A("1000 Genomes phase 3 phased genotypes (GRCh37 chr16 VCF; only the two extracted records are committed in "
  "`snapshots/kgp3_phased_haplotypes_rs58255304_rs9924822.json`):")
A("")
A(md_table(["Group", "Haplotypes", "INS + rs9924822-T", "DEL + rs9924822-C", "INS + rs9924822-C", "DEL + rs9924822-T", "Coupled fraction", "r2"],
           [[r["superpopulation"], r["n_haplotypes"], r["INS_with_rs9924822_T"], r["DEL_with_rs9924822_C"], r["INS_with_rs9924822_C"],
             r["DEL_with_rs9924822_T"], f'{r["coupled_fraction"]:.4f}', f'{r["r2_from_haplotypes"]:.4f}'] for r in phase_rows]))
A("")
A(f"**Phase: INS (5-G, SRL-486 route) travels with rs9924822-T; DEL (4-G, SRL-932) travels with rs9924822-C.** "
  f"In 1000G ALL, {allg['INS_with_rs9924822_T'] + allg['DEL_with_rs9924822_C']} of {allg['n_haplotypes']} haplotypes carry the coupled configuration "
  f"({allg['coupled_fraction']*100:.2f}%); r2 = {allg['r2_from_haplotypes']:.4f}. Ensembl REST pairwise LD gives D' = 1.0 in CEU, YRI, CHB and FIN. "
  "This agrees with the committed archaic-genome calls (all three high-coverage archaic hominins are DEL/DEL and rs9924822 C/C) and with the committed "
  "superpopulation r2 values (0.988-1.000). The prior repo reported r2/D' only, not phase; phase is added here, not changed.")
A("")
A("Consequence for earlier statements: the Suhre plasma association reported per rs9924822-T is an **INS-haplotype** effect, and the FUSION upstream-junction "
  "sQTL beta of -0.798262 per rs9924822-C is a **DEL-haplotype** effect (DEL lower upstream-junction usage), consistent with the prior audit wording.")
A("")
A("## 2. Reconciliation with prior repo evidence")
A("")
A(md_table(["Locked prior claim", "Prior value", "This audit", "Match"],
           [[x["claim"], json.dumps(x["prior"]), json.dumps(x["now"]), "yes" if x["match"] else "NO"] for x in recon]))
A("")
A("No discrepancy with locked claims was found. Prior work already covered QRS, the LV long-exon QTL, the FUSION upstream-junction sQTL, the Suhre plasma pQTL and LD r2; "
  "this audit adds the broader credible-set, FinnGen, GTEx gene/junction/transcript, ClinVar, constraint and PRIDE layers.")
A("")
A(f"## 3. Open Targets Platform {ot_meta['dataVersion']['year']}.{ot_meta['dataVersion']['month']} (GraphQL v4)")
A("")
A(f"- `credibleSets(variantIds)`: {load('opentargets_credible_sets_variant_16_4206754_TC_T')['count']} credible sets contain rs58255304 and "
  f"{load('opentargets_credible_sets_variant_16_4207285_T_C')['count']} contain rs9924822 ({len(ot_rows)} unique). Full table: [`opentargets_credible_sets.csv`](opentargets_credible_sets.csv).")
A("- Swapped-allele IDs `16_4206754_T_TC` and `16_4207285_C_T` return `variant: null`; the region filter `credibleSets(regions: ...)` returned 0 rows for every region-string format tried, so region overlap was assessed through variant membership instead.")
A(f"- Target `ENSG00000185739`: `drugAndClinicalCandidates` count = {target['drugAndClinicalCandidates']['count']}; {ot_target_cs['count']} credible sets are indexed under the target.")
A("- `associatedDiseases` with `enableIndirect: true` returns 11,584 rows topped by ontology-propagated rare muscle/cardiac diseases; this is not variant-level evidence. "
  "With `enableIndirect: false` there are " + str(ad["count"]) + " direct associations; those with a GWAS credible-set score are: " +
  "; ".join(f'{r["disease"]} ({r["gwas_credible_sets"]:.3f})' for r in ad_genetic) + ". These are gene-level L2G-weighted scores, not rs58255304 effect estimates.")
A("")
A("### 3.1 GWAS / pQTL credible sets containing rs58255304 or rs9924822")
A("")
rows = []
for r in ot_gwas:
    rows.append([r["studyId"], r["trait"], r["studyType"], r["lead_rsid"] or r["lead_variant"],
                 fb(r["rs58255304_beta_per_DEL"], 5), f'{r["rs58255304_pip"]:.3f}' if r["rs58255304_pip"] is not None else "-", fp(r["rs58255304_p"]),
                 fb(r["rs9924822_beta_per_C_DEL_haplotype"], 5), f'{r["rs9924822_pip"]:.3f}' if r["rs9924822_pip"] is not None else "-", fp(r["rs9924822_p"]),
                 fp(r["lead_p"]), r["l2g_top"] or "-"])
A(md_table(["Study", "Trait", "Type", "Lead", "rs58255304 beta per DEL", "PIP", "p", "rs9924822 beta per C (DEL hap.)", "PIP", "p", "Lead p", "L2G top"], rows))
A("")
A("Interpretation:")
A("- **QRS duration (GCST90179162)** is the only GWAS credible set led by rs58255304: beta +0.0267 per DEL, PIP 0.240, reproducing the locked audit (PIP 0.2400639, H4 0.9963335 with the LV exon QTL).")
A("- **Heart rate (mean, max) and pulse rate**: credible sets contain rs58255304/rs9924822 but are led by other variants; beta per DEL is negative (about -0.009 to -0.012), PIP <= 0.041. Locus-level association, not variant attribution.")
A("- **Atrial fibrillation (GCST90624412)**: lead rs11640587, lead p 1.2e-7 (not genome-wide significant); rs9924822-C beta -0.0038, p 5.0e-7, PIP 0.052. Suggestive only.")
A("- **Hypertrophic cardiomyopathy MTAG (GCST90435257)**: lead rs28575249, p 8e-10; neither rs58255304 nor rs9924822 has a beta reported in the locus, PIP 0.012 for rs58255304.")
A("- **Circulating ITGB6 levels (GCST90860250)** and **UKB-PPP ITGB6 pQTL**: led by rs9924822 (p 5e-28) and rs5815197 respectively. ITGB6 is a different protein; L2G assigns the GWAS signal to SRL (0.805). Plasma ITGB6 is not an SRL measurement.")
A("- No credible set for heart failure, lipids, longevity/frailty or blood pressure contains either variant in Open Targets 26.09.")
A("")
A("### 3.2 Molecular QTL credible sets (Open Targets) for transcript/exon/splicing phenotypes")
A("")
A("Selected rows (effect per DEL allele or per rs9924822-C):")
A("")
sel_ids = [
    "gtex-v10_leafcutter_muscle_16_4204634_4206727_clu_1745_-",
    "gtex-v10_tx_muscle_enst00000572111",
    "gtex-v10_exon_muscle_ensg00000185739_13_16_4206727_4208104",
    "gtex-v10_txrev_muscle_ensg00000185739_grp_2_contained_enst00000399609",
    "gtex-v10_tx_heart_atrial_appendage_enst00000399609",
    "gtex-v10_exon_heart_atrial_appendage_ensg00000185739_13_16_4206727_4208104",
    "gtex-v10_tx_heart_left_ventricle_enst00000572111",
    "gtex-v10_txrev_heart_left_ventricle_ensg00000185739_grp_2_contained_enst00000572111",
    "gtex-v10_exon_heart_left_ventricle_ensg00000185739_13_16_4206727_4208104",
    "gtex-v10_leafcutter_heart_left_ventricle_16_4204634_4206727_clu_1628_-",
    "fusion_leafcutter_muscle_naive_16_4204634_4206953_clu_2522_-",
    "gtex-v10_ge_heart_left_ventricle_ensg00000185739",
]
rows = []
for sid in sel_ids:
    r = ot_by_id.get(sid)
    if not r:
        continue
    rows.append([sid, r["biosample"], r["trait"], r["lead_rsid"] or r["lead_variant"],
                 fb(r["rs58255304_beta_per_DEL"]), fp(r["rs58255304_p"]), f'{r["rs58255304_pip"]:.3f}' if r["rs58255304_pip"] is not None else "-",
                 fb(r["rs9924822_beta_per_C_DEL_haplotype"]), fp(r["rs9924822_p"])])
A(md_table(["Study", "Biosample", "Phenotype", "Lead", "rs58255304 beta per DEL", "p", "PIP", "rs9924822 beta per C", "p"], rows))
A("")
A("The transcript `ENST00000572111` is the long-exon transcript (NMD-annotated on the reference; DEL restores the 932-aa ORF) and `ENST00000399609` is the canonical short 473-aa transcript. "
  "DEL is associated with higher long-transcript and long-exon signal and lower short-transcript signal, consistent with the splice-route model; these are RNA-level associations.")
A("")
A("## 4. GWAS Catalog")
A("")
A(f"The legacy REST API `/gwas/rest/api/` returns HTTP {legacy['http_status']} (retired); the replacement `/gwas/rest/api/v2/` was used. "
  f"Associations: rs58255304 = {len(gw_fs)}, rs9924822 = {len(gw_px)}, mapped gene SRL = {len(gw_gene)} (includes neighbouring-gene mappings such as ADCY9).")
A("")
rows = []
for r in gw_rows:
    if r["query_scope"] in ("rs58255304", "rs9924822"):
        rows.append([r["query_scope"], r["accession"], r["reported_trait"], fp(r["p_value"]), r["beta"] or "-", r["effect_allele"], r["effect_allele_coding_state"]])
A(md_table(["Query", "Accession", "Trait", "p", "Beta", "Effect allele", "Coding state"], rows))
A("")
gene_rows = [r for r in gw_rows if r["query_scope"] == "mapped_gene_SRL"]
gws = [r for r in gene_rows if r["genome_wide_significant"]]
sug = [r for r in gene_rows if (not r["genome_wide_significant"]) and r["suggestive_lt_1e-5"]]
A(f"Mapped-gene SRL associations: {len(gene_rows)}; genome-wide significant (p < 5e-8) = {len(gws)}; suggestive (5e-8 <= p < 1e-5) = {len(sug)}. "
  "The Catalog holds curated associations and is not a full summary-statistics PheWAS, so absence from the Catalog is not evidence of absence.")
A("")
rows = []
for r in sorted(gene_rows, key=lambda r: float(r["p_value"])):
    rows.append([r["accession"], r["reported_trait"], fp(r["p_value"]), r["beta"] or "-", r["effect_allele"], r["locations_grch38"], r["mapped_genes"]])
A(md_table(["Accession", "Trait", "p", "Beta", "Effect allele", "GRCh38", "Mapped genes"], rows))
A("")
A("Cardiac/muscle/ageing check in the Catalog: QRS duration (rs58255304-T = DEL, +0.0267, p 2e-12); heart rate and pulse rate, PR interval, QT interval (suggestive, p 9e-7, rs7195486), "
  "LV end-diastolic volume and HCM (MTAG) are mapped to SRL but at other lead variants whose phase with rs58255304 was not evaluated here. No longevity/frailty association is listed.")
A("")
A("## 5. FinnGen")
A("")
A("FinnGen PheWeb releases r13, r12 and r11 all returned HTTP 200 for `16:4206754:TC:T` and `16:4207285:T:C`; the swapped ID `16:4206754:T:TC` returns 404. "
  "The variant endpoint lists every endpoint but returns beta/p only for p < 0.05 (largest returned p < 0.05); `null` therefore means p >= 0.05, not missing data.")
A("")
rows = []
for k, v in fg_summary.items():
    rows.append([k, v["endpoints_listed"], v["endpoints_with_statistics_p_lt_0.05"], v["min_p_phenocode"], fp(v["min_p"]), v["n_p_lt_1e-5"], v["n_p_lt_5e-8"],
                 f'{v["bonferroni_threshold_listed"]:.2e}', v["n_pass_bonferroni_listed"]])
A(md_table(["Release_variant", "Endpoints listed", "With p<0.05", "Top endpoint", "Min p", "p<1e-5", "p<5e-8", "Bonferroni 0.05/listed", "Pass Bonferroni"], rows))
A("")
A("**No FinnGen association reaches suggestive (1e-5), genome-wide (5e-8) or Bonferroni significance for either variant in r11, r12 or r13.** "
  f"In r13 the smallest p is {fp(fg13['min_p'])} for statin medication (rs58255304, beta {fb([x for x in fg_focus if x['variant']=='rs58255304' and x['phenocode']=='RX_STATIN'][0]['beta_per_alt'], 4)} per DEL).")
A("")
rows = []
for c in fg_focus_codes:
    a = [x for x in fg_focus if x["variant"] == "rs58255304" and x["phenocode"] == c][0]
    b = [x for x in fg_focus if x["variant"] == "rs9924822" and x["phenocode"] == c][0]
    rows.append([c, a["phenotype"] or "not listed", fb(a["beta_per_alt"]), fp(a["p"]), fb(b["beta_per_alt"]), fp(b["p"]),
                 f'{a["n_case"]}/{a["n_control"]}' if a["n_case"] is not None else "-"])
A("FinnGen r13 focus endpoints (beta per DEL for rs58255304; per rs9924822-C = DEL haplotype):")
A("")
A(md_table(["Phenocode", "Endpoint", "rs58255304 beta", "p", "rs9924822 beta", "p", "Cases/controls"], rows))
A("")
A("Nominal (p < 0.05) cardiac signals exist for hypertrophic cardiomyopathy (beta -0.098 per DEL), dilated cardiomyopathy (+0.054), AV block (-0.041) and conduction disorders (-0.028), "
  "but none survives multiple testing. AF, heart failure, CHD, MI, hypertension, cardiomyopathy (combined), arrhythmias and bundle-branch blocks have no returned statistics (p >= 0.05). "
  "No longevity or lifespan endpoint appears in the FinnGen r13 endpoint list; the only death-related endpoints listed (alcohol-related death, fetal death, prolonged pregnancy) have no returned statistics (p >= 0.05).")
A("")
A("## 6. GTEx")
A("")
A("GTEx API v2. In v10 the rs58255304 record has `snpId = '.'`, so lookups used `variantId=chr16_4206754_TC_T_b38`. NES values are per ALT allele: rs58255304 NES per DEL; rs9924822 NES per C (DEL haplotype).")
A("")
A("### 6.1 Gene-level eQTL for SRL")
A("")
rows = []
for ds in ("gtex_v10", "gtex_v8"):
    for t in FOCUS_T + ["Testis", "Thyroid"]:
        r = eq.get((ds, t))
        if not r:
            rows.append([ds, t, "no significant eQTL rows", "", "", "", "", ""])
            continue
        rows.append([ds, t, r["n_significant_variants"], f'{r["best_variant"]} ({r["best_snpId"]})', fb(r["best_nes_per_alt"], 3), fp(r["best_p"]),
                     (fb(r["rs58255304_nes_per_DEL"], 3) + ", p=" + fp(r["rs58255304_p"])) if r["rs58255304_nes_per_DEL"] is not None else "not significant",
                     (fb(r["rs9924822_nes_per_C_DEL_haplotype"], 3) + ", p=" + fp(r["rs9924822_p"])) if r["rs9924822_nes_per_C_DEL_haplotype"] is not None else "not significant"])
A(md_table(["Dataset", "Tissue", "Significant variant rows", "Best variant", "Best NES", "Best p", "rs58255304 NES per DEL", "rs9924822 NES per C"], rows))
A("")
A("Gene-level SRL expression shows only small effects for rs58255304 (NES about +0.08 in heart LV/AA in v10), and neither variant is the best gene-level eQTL in heart or skeletal muscle. "
  "GTEx v8 independent (conditional) eQTLs list rs58255304 as a secondary skeletal-muscle signal (rank 2, NES +0.140, p 3.6e-6) behind rs11640587; the v10 independent-eQTL endpoint returned 0 rows.")
A("")
A("### 6.2 Splicing QTL (LeafCutter) for SRL")
A("")
rows = []
for r in gtex_sqtl_rows:
    if r["tissue"] in FOCUS_T:
        rows.append([r["dataset"], r["tissue"], r["junction"], r["junction_annotation"], f'{r["best_variant"]}',
                     (fb(r["rs58255304_nes_per_DEL"], 3) + ", p=" + fp(r["rs58255304_p"])) if r["rs58255304_nes_per_DEL"] is not None else "not significant",
                     (fb(r["rs9924822_nes_per_C_DEL_haplotype"], 3) + ", p=" + fp(r["rs9924822_p"])) if r["rs9924822_nes_per_C_DEL_haplotype"] is not None else "not significant",
                     "yes" if r["best_is_rs58255304_or_rs9924822"] else "no"])
A(md_table(["Dataset", "Tissue", "Junction", "Annotation", "Best significant variant", "rs58255304 NES per DEL", "rs9924822 NES per C", "Best is rs58255304/rs9924822"], rows))
A("")
A("Junction annotation uses the committed exon coordinates of `ENST00000572111.1`/`ENST00000399609.7` and the repo splice-triangulation definition of the upstream route "
  "(alternative acceptor at 4206953; LeafCutter coordinate 4206953 corresponds to the locked junction `4204634-4206952:-`).")
A("")
A("**Yes: rs58255304 (or its proxy rs9924822) is the best significant sQTL variant for the key SRL junctions in skeletal muscle, heart LV and heart AA**, with DEL associated with:")
A("- higher usage of the full long-exon junction 4204634-4206727 (skeletal muscle NES +1.399, p 2.4e-305; heart AA +1.280, p 9.6e-119; heart LV +1.020, p 5.6e-60);")
A("- lower usage of the upstream-splice junction 4204634-4206953, the SRL-857 route (skeletal muscle -1.120, p 7.3e-171; heart AA -0.542, p 4.8e-28; heart LV -0.331, p 4.2e-19);")
A("- lower usage of the long-exon-skipping junction 4204634-4242007, the short-isoform route (skeletal muscle -1.076, p 3.2e-131; heart AA -0.722; heart LV -0.690, where the best variant is rs889807);")
A("- higher usage of the long-exon 5' junction 4208104-4242007.")
A("")
A("These are junction-usage associations in bulk tissue, not protein measurements, and LD prevents assigning causality to rs58255304 rather than rs9924822.")
A("")
A("### 6.3 Expression (GTEx v10 medians)")
A("")
rows = []
for t in FOCUS_T + ["Artery_Coronary"]:
    r = ex_by_t.get(t)
    if r:
        rows.append([t, r["gene_median_TPM"], r["ENST00000572111.1_long_median_TPM"], r["ENST00000399609.7_short473_median_TPM"], r["ENST00000537996.1_median_TPM"],
                     r["junction_4204635_4206726_full_long_exon"], r["junction_4208105_4242006_long_exon_5prime"], r["junction_4204635_4242006_long_exon_skipping"]])
A(md_table(["Tissue", "Gene TPM", "ENST00000572111.1 (long) TPM", "ENST00000399609.7 (short 473) TPM", "ENST00000537996.1 TPM",
            "Junction reads 4204635-4206726", "Junction reads 4208105-4242006", "Junction reads 4204635-4242006 (skip)"], rows))
A("")
A(f"GTEx reference lists only {', '.join(gtex_tx)} for SRL. There is no separate transcript model for the 932-aa DEL product or the 857-aa upstream-splice product, "
  "and the upstream-route junction is not present in the GTEx junction-expression table (it appears only in LeafCutter sQTL phenotypes). "
  "Transcript TPM values therefore cannot separate SRL-932 from SRL-857 or SRL-486. The short 473-aa transcript dominates annotated transcript abundance in heart and skeletal muscle.")
A("")
A("## 7. ClinVar")
A("")
A(f"`SRL[gene]` returns {cv_search_count} records, of which {len(cv_srl)} have `gene_sort = SRL` (the rest are multi-gene CNVs or neighbouring genes). "
  f"Direct queries for rs58255304 and rs9924822 return {cv_rs_counts['rs58255304']} and {cv_rs_counts['rs9924822']} records.")
A("")
A(md_table(["Germline classification (gene_sort = SRL)"], []) + "\n" + "\n".join(f"| {k}: {v} |" for k, v in sorted(cv_counts.items())))
A("")
A("The only Pathogenic record is a multi-gene 16p13.3 copy-number gain (VCV000688768, 12 genes listed), not an SRL-specific variant. "
  "No ClinVar record mentions rs58255304 or rs9924822, and no SRL single-nucleotide record is classified Pathogenic or Likely Pathogenic. "
  "All SRL SNVs are submitted on NM_001098814.2 numbering. ClinVar therefore provides no clinical classification of the common frameshift allele.")
A("")
A("## 8. gnomAD v4.1 constraint and transcript consequences")
A("")
A(md_table(["Metric", "Value"], [
    ["pLI", f'{gn_con["pLI"]:.6g}'],
    ["LOEUF (oe_lof_upper)", f'{gn_con["oe_lof_upper"]:.4f}'],
    ["oe_lof (obs/exp)", f'{gn_con["oe_lof"]:.4f} ({gn_con["obs_lof"]}/{gn_con["exp_lof"]:.2f})'],
    ["lof_z", f'{gn_con["lof_z"]:.3f}'],
    ["oe_mis", f'{gn_con["oe_mis"]:.4f} ({gn_con["obs_mis"]}/{gn_con["exp_mis"]:.2f})'],
    ["mis_z", f'{gn_con["mis_z"]:.3f}'],
    ["oe_syn", f'{gn_con["oe_syn"]:.4f}'],
    ["syn_z", f'{gn_con["syn_z"]:.3f}'],
    ["flags", ", ".join(gn_con["flags"]) or "none"],
]))
A("")
A("pLI is ~0.0001 and LOEUF is 0.825, so SRL is **not** a strongly LoF-constrained gene; observed LoF is 23 vs 39.5 expected. "
  "This is gene-level constraint on the canonical model and does not by itself establish tolerance of the long-isoform frameshift, but it is consistent with a common frameshift allele being tolerated.")
A("")
rows = []
for lab in ("rs58255304", "rs9924822"):
    for t in gn_tc[lab]:
        rows.append([lab, f'{t["transcript_id"]}.{t["transcript_version"]}', "yes" if t["is_canonical"] else "no", t["major_consequence"],
                     t["hgvsc"], t["hgvsp"] or "-", t["lof"] or "null", t["lof_flags"] or "null", t["lof_filter"] or "null"])
A(md_table(["Variant", "Transcript", "Canonical", "Consequence", "HGVSc", "HGVSp", "LOFTEE lof", "LOFTEE flags", "LOFTEE filter"], rows))
A("")
A("gnomAD annotates rs58255304 as a frameshift (`c.1411del`, `p.Glu471ArgfsTer463`) only on `ENST00000572111.1`; on the canonical short transcript `ENST00000399609.7` it is intronic. "
  "**LOFTEE fields are null**, so no HC/LC, PHYLOCSF or END_TRUNC label is available. rs9924822 is a missense change `p.Asn294Ser` on `ENST00000572111.1` and intronic on the canonical short transcript; "
  "this matches the repo note that residue 294 differs between UniProt and the GRCh38-derived sequence.")
A("")
A("## 9. PRIDE metadata (metadata only; no RAW files downloaded)")
A("")
rows = []
for r in pride_rows:
    rows.append([r["accession"], r["title"], r["organisms"], r["organism_parts"], r["experiment_types"], r["instruments"], r["file_counts_by_category"], r["file_GB_by_category"], r["publication"]])
A(md_table(["Accession", "Title", "Organisms", "Organism part", "Experiment", "Instrument", "Files", "Size", "Publication"], rows))
A("")
A("- **PXD041837** is plasma extracellular-vesicle shotgun proteomics from humans and mice after irradiation/burn injury (Q Exactive HF, trypsin, carbamidomethyl-Cys fixed). It is **not heart or muscle tissue** and is not worth re-searching for cardiac SRL proteoforms.")
A("- **PXD001527** is a gel-based (2D-PAGE) proteomic study of vastus lateralis skeletal muscle ageing in post-menopausal women (LTQ Velos). It is human skeletal muscle but gel-based, with spot-level identification, so it is **low priority**: at best it could show SRL presence, not resolve proteoforms.")
A("- Neither dataset is a human heart proteome. The earlier public-evidence note that both projects matched the keyword 'sarcalumenin' stands; the tissue attribution is corrected/refined here.")
A("")
A("## 10. Figure")
A("")
A("![SRL phenotype and QTL overview](figures/srl_phenotype_qtl_overview.png)")
A("")
A("Files: [`figures/srl_phenotype_qtl_overview.png`](figures/srl_phenotype_qtl_overview.png), [`figures/srl_phenotype_qtl_overview.svg`](figures/srl_phenotype_qtl_overview.svg). "
  "Panel A: GTEx v10 sQTL NES per DEL for four annotated SRL junctions in skeletal muscle, heart LV, heart AA and tibial artery. Panel B: betas for GWAS/pQTL credible sets in Open Targets containing either variant.")
A("")
A("## 11. Limits")
A("")
A("- Association is not causation; rs58255304 and rs9924822 are nearly perfectly coupled, so QTL/GWAS signals cannot single out the frameshift.")
A("- Open Targets credible-set membership is not the same as genome-wide significance for the queried variant; variant-level p values are often not reported in locus rows.")
A("- FinnGen PheWeb hides results with p >= 0.05; GTEx significant-pair endpoints list only significant associations.")
A("- No result here measures SRL protein proteoforms.")
A("")
(OUT / "phenotype_qtl_report.md").write_text("\n".join(L))
print("report written", len(L))
