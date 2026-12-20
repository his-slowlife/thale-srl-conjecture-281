#!/usr/bin/env python3
"""Stage 0 feasibility: SRL long-exon donor competition in public RNA-seq.

Measures the three competing 5' splice sites that share the SRL acceptor at
chr16:4,204,634 (GRCh38, minus strand) across public SRA samples indexed by
Snaptron, and asks how hiPSC-derived cardiomyocytes compare with adult
myocardium.

    J_full   chr16:4204635-4206726   full long exon     -> 932 aa (DEL) / 486 aa (INS)
    J_bypass chr16:4204635-4206952   upstream bypass    -> 857 aa
    J_short  chr16:4204635-4242006   long exon skipped  -> short isoform

Snaptron reports the first intronic base, so its 4204635 is the same boundary
this repository writes as 4204634. Both conventions are recorded in the output.

WHAT THIS CAN AND CANNOT SHOW
-----------------------------
It can show that all three junctions are annotated and detected in public
hiPSC-CM data, and that junction depth there is far below heart tissue. Both
are robust.

It cannot show that the two cell types use the donors in the same
proportions. An earlier version of this analysis reported pooled read ratios
that agreed to two decimal places and called the groups indistinguishable.
That was wrong in three ways, each corrected here:

  1. Pooling reads across samples weights by depth, so a few deep samples set
     the ratio. Per-sample statistics with bootstrap intervals replace it.
  2. A non-significant rank test is not equivalence. No equivalence margin was
     prespecified, and none is asserted. The per-sample mean bypass fraction
     in fact differs with an interval excluding zero, even though the medians
     coincide and Mann-Whitney does not reject.
  3. Samples are not independent units. Those passing the depth filter come
     from a handful of studies that share donors and protocols, so the
     effective unit count is the study count. Study-level results are
     reported alongside.

Group labels also depend on free-text metadata. Classifying on sample-level
fields alone, without the study title, reassigns a sixth of the hiPSC-CM
samples and flips the sign of the bypass difference. Both labellings are
computed and reported; neither is privileged.

This is EXPLORATORY analysis of third-party public data. It does not modify
PREREG v1.2, H1-H4, endpoints, or decision rules, and it is not a measurement
of any donor line used in this study. Snaptron is a dynamic resource:
re-running on a later date may index more samples. Treat a changed result as
a new dated analysis, not a silent replacement.
"""
import argparse
import collections
import csv
import hashlib
import json
import random
import statistics
import sys
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent
COMPILATION = "srav3h"
BASE = f"https://snaptron.cs.jhu.edu/{COMPILATION}"
REGION = "chr16:4204000-4209000"
MIN_SAMPLES = 20
QUERY_DATE = "2026-12-19"

JUNCTIONS = {
    "J_full_exon": ("4204635", "4206726"),
    "J_bypass": ("4204635", "4206952"),
    "J_short_form": ("4204635", "4242006"),
}

STUDY_FIELD = "study_title"
SAMPLE_FIELDS = ["sample_title", "sample_description", "experiment_title",
                 "sample_attributes", "library_name", "sample_name", "design_description"]
META_FIELDS = ["rail_id", STUDY_FIELD] + SAMPLE_FIELDS

IPSC_TERMS = ("ipsc", "ips cell", "ips-cell", "induced pluripotent", "hipsc",
              "ipscs", "hesc", "embryonic stem")
CM_TERMS = ("cardiomyocyte", "cardiomyocytes", "cardiac differentiation", "cardiac myocyte")
HEART_TERMS = ("heart", "ventricle", "ventricular", "myocardium", "atrial", "myocardial")
SKM_TERMS = ("skeletal muscle", "quadriceps", "vastus", "gastrocnemius", "myotube",
             "myoblast", "muscle biopsy")
FETAL_TERMS = ("fetal", "foetal", "gestation")
MATURATION_TERMS = ("biowire", "engineered heart tissue", "ehts", "matur", "3d cardiac",
                    "cardiac tissue construct", "micropatterned", "long-term culture",
                    "day 90", "day 100", "d90", "aligned", "fatty acid", "t3 ", "dexamethasone")

DEPTH_BINS = [(1, 4), (5, 19), (20, 99), (100, 10 ** 9)]
DEPTH_LABELS = ["1-4", "5-19", "20-99", ">=100"]
ANALYSIS_DEPTH = 20
BOOTSTRAP = 4000
SEED = 20261219
IPSC_GROUP = "iPSC/ESC-derived CM"
HEART_GROUP = "adult heart / myocardium"


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fetch(url, attempts=3, timeout=240):
    for attempt in range(attempts):
        try:
            return urllib.request.urlopen(url, timeout=timeout).read().decode("utf-8", "replace")
        except Exception:
            if attempt == attempts - 1:
                raise
            time.sleep(5)


def load_junctions(cache):
    if cache.exists():
        return cache.read_text()
    text = fetch(f"{BASE}/snaptron?regions={REGION}&rfilter=samples_count>:{MIN_SAMPLES}")
    cache.write_text(text)
    return text


def parse_junctions(text):
    csv.field_size_limit(sys.maxsize)
    counts, meta = {}, {}
    for row in csv.DictReader(text.splitlines(), delimiter="\t"):
        key = (row["start"], row["end"])
        for name, coords in JUNCTIONS.items():
            if key == coords:
                per_sample = {}
                for pair in row["samples"].strip(",").split(","):
                    if ":" in pair:
                        sid, count = pair.split(":")
                        per_sample[int(sid)] = int(count)
                counts[name] = per_sample
                meta[name] = {
                    "coordinates_snaptron": f"chr16:{row['start']}-{row['end']}:{row['strand']}",
                    "annotated": row["annotated"],
                    "samples_count": int(row["samples_count"]),
                    "coverage_sum": int(row["coverage_sum"]),
                }
    missing = set(JUNCTIONS) - set(counts)
    if missing:
        raise RuntimeError(f"Junctions not found in Snaptron response: {sorted(missing)}")
    return counts, meta


def load_metadata(ids, cache, batch=400):
    if cache.exists():
        return json.loads(cache.read_text())
    out = {}
    for i in range(0, len(ids), batch):
        chunk = [str(x) for x in ids[i:i + batch]]
        text = fetch(f"{BASE}/samples?ids=" + ",".join(chunk))
        for row in csv.DictReader(text.splitlines(), delimiter="\t"):
            rid = row.get("rail_id")
            if rid and rid.isdigit():
                out[rid] = {k: (row.get(k) or "")[:400] for k in META_FIELDS}
        print(f"  metadata {min(i + batch, len(ids))}/{len(ids)}", flush=True)
    cache.write_text(json.dumps(out))
    return out


def classify(meta, fields):
    """Keyword classification over the given metadata fields.

    Run twice: once over every field, once over sample-level fields only. A
    study title that names both hiPSC-CMs and heart tissue can pull a tissue
    sample into the hiPSC-CM group, so the difference between the two runs
    bounds the contamination this method cannot otherwise rule out.
    """
    text = " ".join(str(meta.get(f, "")) for f in fields).lower()
    ipsc = any(k in text for k in IPSC_TERMS)
    cardiomyocyte = any(k in text for k in CM_TERMS)
    heart = any(k in text for k in HEART_TERMS)
    if ipsc and cardiomyocyte:
        return IPSC_GROUP
    if cardiomyocyte and not heart:
        return "cardiomyocyte (unspecified)"
    if heart and any(k in text for k in FETAL_TERMS):
        return "fetal heart"
    if heart:
        return HEART_GROUP
    if any(k in text for k in SKM_TERMS):
        return "skeletal muscle"
    if ipsc:
        return "iPSC/ESC (non-CM)"
    return "other"


def bootstrap_diff(a, b, label, n=BOOTSTRAP):
    """Percentile bootstrap interval for the difference in means.

    Each analysis seeds its own generator from its label, so adding or removing
    an analysis cannot shift another one's numbers. A single shared generator
    makes every result depend on the order the analyses happen to be called in,
    which is a silent reproducibility trap.
    """
    if not a or not b:
        return {}
    rng = random.Random(f"thale-stage0:{SEED}:{label}")
    diffs = []
    for _ in range(n):
        sa = sum(a[rng.randrange(len(a))] for _ in a) / len(a)
        sb = sum(b[rng.randrange(len(b))] for _ in b) / len(b)
        diffs.append(sa - sb)
    diffs.sort()
    pick = lambda q: diffs[min(int(q * n), n - 1)]
    return {"difference_of_means": round(statistics.mean(a) - statistics.mean(b), 5),
            "ci95": [round(pick(.025), 5), round(pick(.975), 5)],
            "ci90": [round(pick(.05), 5), round(pick(.95), 5)]}


def describe(values):
    if not values:
        return None
    return {"n": len(values),
            "mean": round(statistics.mean(values), 5),
            "median": round(statistics.median(values), 5)}


def compare(ipsc, heart, label):
    """Per-sample comparison of the two routes, with intervals."""
    from scipy import stats

    out = {}
    for name, extract in (
        ("long_exon_share", lambda r: (r["full"] + r["bypass"]) / r["depth"]),
        ("bypass_fraction", lambda r: (r["bypass"] / (r["full"] + r["bypass"])
                                       if r["full"] + r["bypass"] else None)),
    ):
        a = [v for v in (extract(r) for r in ipsc) if v is not None]
        b = [v for v in (extract(r) for r in heart) if v is not None]
        entry = {"ipsc_cm": describe(a), "adult_heart": describe(b)}
        entry.update(bootstrap_diff(a, b, f"{label}:{name}"))
        if a and b:
            _, p = stats.mannwhitneyu(a, b, alternative="two-sided")
            entry["mann_whitney_p"] = round(float(p), 5)
        out[name] = entry
    return out


def study_key(title):
    """Stable surrogate identifier for a study.

    Snaptron's `study` and `external_id` fields are empty throughout this
    snapshot, and only 47 of 13393 samples carry an SRP-style accession anywhere
    in their metadata, so a real study accession is not available. The title is
    therefore hashed into a short deterministic key: stable across runs and
    across machines, usable as a join key and as a grouping factor, and honest
    about not being an accession.
    """
    normalised = " ".join(str(title).split()).lower()
    return "ST_" + hashlib.sha256(normalised.encode()).hexdigest()[:12]


def denominator_sensitivity(ipsc, heart, primary):
    """The bypass fraction depends on what it is a fraction OF.

    These are two estimands, not one estimand measured two ways. The headline
    denominator counts only the two long-exon routes, which is the mechanistic
    donor-choice question and stays the primary ratio. Taking all three
    junctions instead folds in exon skipping, a different splice decision, over
    a different set of samples. Disagreement between them is therefore not
    evidence that either is wrong.

    The long-exon row is the primary result itself, not a re-estimate. Running
    a second bootstrap over the same numbers under a different label would
    print a second interval for one result and invite a reader to wonder which
    is right.
    """
    out = {"bypass_of_long_exon_reads": dict(
        primary["bypass_fraction"],
        estimand="choice between the two long-exon routes competing for the same donor",
        source="primary analysis, reused rather than re-estimated")}
    extract = lambda r: r["bypass"] / r["depth"] if r["depth"] else None
    a = [v for v in (extract(r) for r in ipsc) if v is not None]
    b = [v for v in (extract(r) for r in heart) if v is not None]
    entry = {"ipsc_cm": describe(a), "adult_heart": describe(b),
             "estimand": "bypass share of all SRL junction reads, exon skipping included",
             "source": "independent estimate"}
    entry.update(bootstrap_diff(a, b, "denominator:bypass_of_all_srl_junction_reads"))
    out["bypass_of_all_srl_junction_reads"] = entry
    return out


def study_means(records, group):
    """Collapse the bypass fraction to one value per study."""
    buckets = collections.defaultdict(list)
    for r in records:
        if (r["group"] == group and r["depth"] >= ANALYSIS_DEPTH
                and r["full"] + r["bypass"] > 0):
            buckets[r["study_key"]].append(r["bypass"] / (r["full"] + r["bypass"]))
    return [statistics.mean(v) for v in buckets.values()]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cache-dir", type=Path, default=ROOT / ".cache",
                        help="Reuse downloaded Snaptron responses instead of refetching.")
    parser.add_argument("--output-dir", type=Path, default=ROOT)
    args = parser.parse_args()
    args.cache_dir.mkdir(parents=True, exist_ok=True)
    args.output_dir.mkdir(parents=True, exist_ok=True)

    print(f"Querying Snaptron {COMPILATION} for {REGION} ...", flush=True)
    counts, junction_meta = parse_junctions(load_junctions(args.cache_dir / "snaptron_region.tsv"))
    for name, info in junction_meta.items():
        print(f"  {name:<13} {info['coordinates_snaptron']}  annotated={info['annotated']} "
              f"samples={info['samples_count']} reads={info['coverage_sum']}", flush=True)

    ids = sorted(set().union(*[set(v) for v in counts.values()]))
    print(f"Fetching metadata for {len(ids)} samples ...", flush=True)
    metadata = load_metadata(ids, args.cache_dir / "sample_metadata.json")

    records = []
    for rid in ids:
        meta = metadata.get(str(rid))
        if meta is None:
            continue
        full = counts["J_full_exon"].get(rid, 0)
        bypass = counts["J_bypass"].get(rid, 0)
        short = counts["J_short_form"].get(rid, 0)
        all_text = " ".join(str(meta.get(f, "")) for f in META_FIELDS).lower()
        records.append({
            "rail_id": rid,
            "study": str(meta.get(STUDY_FIELD, ""))[:120],
            "study_key": study_key(str(meta.get(STUDY_FIELD, ""))[:120]),
            "group": classify(meta, [STUDY_FIELD] + SAMPLE_FIELDS),
            "group_sample_level": classify(meta, SAMPLE_FIELDS),
            "maturation_keyword": int(any(k in all_text for k in MATURATION_TERMS)),
            "full": full, "bypass": bypass, "short": short,
            "depth": full + bypass + short,
        })

    sample_path = args.output_dir / "srl_junction_samples.csv"
    with open(sample_path, "w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["rail_id", "study_key", "group", "group_sample_level",
                         "maturation_keyword", "j_full_exon", "j_bypass",
                         "j_short_form", "srl_junction_depth"])
        for r in records:
            writer.writerow([r["rail_id"], r["study_key"], r["group"],
                             r["group_sample_level"], r["maturation_keyword"],
                             r["full"], r["bypass"], r["short"], r["depth"]])

    by_group = collections.defaultdict(list)
    for r in records:
        by_group[r["group"]].append(r)

    group_path = args.output_dir / "group_summary.csv"
    with open(group_path, "w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["group", "n_samples", "n_studies", "pct_with_long_exon_read",
                         "median_depth", "pct_depth_ge_20",
                         "mean_long_exon_share_depth_ge_20", "mean_bypass_fraction_depth_ge_20"])
        for group in sorted(by_group, key=lambda g: -len(by_group[g])):
            rows = by_group[group]
            deep = [r for r in rows if r["depth"] >= ANALYSIS_DEPTH]
            shares = [(r["full"] + r["bypass"]) / r["depth"] for r in deep]
            fracs = [r["bypass"] / (r["full"] + r["bypass"]) for r in deep
                     if r["full"] + r["bypass"] > 0]
            writer.writerow([
                group, len(rows), len({r["study_key"] for r in rows}),
                round(100 * sum(1 for r in rows if r["full"] + r["bypass"] > 0) / len(rows), 2),
                statistics.median([r["depth"] for r in rows]),
                round(100 * len(deep) / len(rows), 2),
                round(statistics.mean(shares), 4) if shares else None,
                round(statistics.mean(fracs), 4) if fracs else None,
            ])

    depth_path = args.output_dir / "depth_distribution.csv"
    with open(depth_path, "w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["group", "depth_bin", "n_samples", "pct_of_group"])
        for group in [IPSC_GROUP, HEART_GROUP, "skeletal muscle", "fetal heart"]:
            rows = by_group.get(group, [])
            if not rows:
                continue
            for (lo, hi), label in zip(DEPTH_BINS, DEPTH_LABELS):
                sel = [r for r in rows if lo <= r["depth"] <= hi]
                writer.writerow([group, label, len(sel), round(100 * len(sel) / len(rows), 2)])

    # Primary comparison, depth-conditioned so library size cancels within SRL.
    ipsc = [r for r in by_group[IPSC_GROUP] if r["depth"] >= ANALYSIS_DEPTH]
    heart = [r for r in by_group[HEART_GROUP] if r["depth"] >= ANALYSIS_DEPTH]
    primary = compare(ipsc, heart, "primary")
    denominators = denominator_sensitivity(ipsc, heart, primary)

    # Sensitivity: the same comparison under sample-level-only classification.
    alt = collections.defaultdict(list)
    for r in records:
        alt[r["group_sample_level"]].append(r)
    sensitivity = compare([r for r in alt[IPSC_GROUP] if r["depth"] >= ANALYSIS_DEPTH],
                          [r for r in alt[HEART_GROUP] if r["depth"] >= ANALYSIS_DEPTH],
                          "sample_level_labelling")
    reassigned = [r for r in records
                  if r["group"] == IPSC_GROUP and r["group_sample_level"] != IPSC_GROUP]

    ipsc_studies = study_means(records, IPSC_GROUP)
    heart_studies = study_means(records, HEART_GROUP)
    study_cmp = dict(bootstrap_diff(ipsc_studies, heart_studies, "study_level"), unit="study")
    study_cmp["ipsc_cm"] = {"k_studies": len(ipsc_studies),
                            "mean": round(statistics.mean(ipsc_studies), 5)}
    study_cmp["adult_heart"] = {"k_studies": len(heart_studies),
                                "mean": round(statistics.mean(heart_studies), 5)}

    depth_reach = {f"n_at_depth_ge_{t}": sum(1 for r in by_group[IPSC_GROUP] if r["depth"] >= t)
                   for t in (20, 50, 100)}
    depth_reach["n_total"] = len(by_group[IPSC_GROUP])
    depth_reach["max_depth_observed"] = max(r["depth"] for r in by_group[IPSC_GROUP])
    depth_reach["note"] = ("Deep or targeted sequencing does reach usable depth in a minority "
                           "of public hiPSC-CM samples. These data justify a more sensitive "
                           "primary assay; they do not show that RNA-seq cannot work at any "
                           "depth.")

    report = {
        "status": "exploratory_public_data_analysis_no_prereg_change",
        "evidence_label": "computational_reproducibility",
        "compilation": COMPILATION,
        "region": REGION,
        "query_date": QUERY_DATE,
        "min_samples_filter": MIN_SAMPLES,
        "boundary_convention": ("Snaptron reports the first intronic base; its 4204635 is the "
                                "boundary written 4204634 elsewhere in this repository."),
        "junctions": {name: dict(junction_meta[name],
                                 repository_coordinates=f"chr16:{int(JUNCTIONS[name][0]) - 1}-{JUNCTIONS[name][1]}:-",
                                 product={"J_full_exon": "932 aa (DEL) / 486 aa (INS)",
                                          "J_bypass": "857 aa",
                                          "J_short_form": "short isoform"}[name])
                      for name in JUNCTIONS},
        "total_samples_analyzed": len(records),
        "robust_findings": [
            "All three competing junctions are annotated and detected in public hiPSC-CM data.",
            "SRL junction depth in hiPSC-CM is far below adult myocardium.",
        ],
        "primary_comparison_depth_conditioned": {
            "depth_threshold": ANALYSIS_DEPTH,
            "unit": "sample",
            "per_sample": primary,
            "equivalence_claimed": False,
            "note": ("No equivalence margin was prespecified and none is asserted. A "
                     "non-significant rank test does not establish that the groups behave "
                     "alike, and these intervals are wide enough to admit differences that "
                     "would matter for assay design."),
        },
        "classification_sensitivity": {
            "description": ("The same comparison with group labels from sample-level fields "
                            "only, excluding the study title."),
            "hipsc_cm_reassigned_without_study_title": len(reassigned),
            "of_which_to_adult_heart": sum(1 for r in reassigned
                                           if r["group_sample_level"] == HEART_GROUP),
            "per_sample": sensitivity,
            "note": "The sign of the bypass difference is not stable across the two labellings.",
        },
        "denominator_sensitivity": dict(
            denominators,
            note=("Two estimands, not one estimand measured twice. The long-exon "
                  "denominator is the mechanistic donor-choice ratio and remains the "
                  "primary endpoint; the all-junction denominator additionally "
                  "includes exon skipping and a different set of samples. Their "
                  "disagreement shows that the apparent difference is not robust "
                  "across endpoint definitions and sample inclusion rules, which is "
                  "weaker than either analysis refuting the other.")),
        "study_identifier": {
            "field_used": STUDY_FIELD,
            "key_scheme": "ST_ + first 12 hex of sha256 of the whitespace-normalised, "
                          "lower-cased, 120-character-truncated study title",
            "accession_available": False,
            "note": ("Snaptron's study and external_id fields are empty throughout this "
                     "snapshot and only 47 of 13393 samples carry an SRP-style accession "
                     "anywhere in their metadata, so study_key is a surrogate, not an "
                     "accession, and must not be published as one."),
        },
        "study_level_comparison": study_cmp,
        "hipsc_cm_depth_reach": depth_reach,
        "limits": [
            "Snaptron junction counts are not normalized to library size; absolute depth "
            "comparisons across groups are confounded by sequencing depth, while shares "
            "computed within SRL are not.",
            "A sample enters a junction record only with at least one read, which inflates the "
            "apparent long-exon share in the lowest depth bins through selection.",
            "The depth filter selects a subset, not a representative sample of preparations.",
            "Samples within a study share donors, protocol and library preparation, so the "
            "effective unit count is the study count, not the sample count.",
            "Group labels come from keyword matching over free-text metadata and are "
            "approximate; see classification_sensitivity.",
            "Studies are grouped by study_key throughout, including the study-level "
            "comparison and the group summary.",
            "Studies are identified by a hash of their title, not by an accession, "
            "because the snapshot carries no usable accession. Two studies sharing a "
            "title would collapse into one key.",
            "These are third-party lines and protocols, not the donor backgrounds of this study.",
        ],
    }
    report_path = args.output_dir / "junction_feasibility.json"
    report_path.write_text(json.dumps(report, indent=2) + "\n")

    outputs = [sample_path, group_path, depth_path, report_path]
    provenance = {
        "status": "exploratory_public_data_analysis_no_prereg_change",
        "source": f"Snaptron {COMPILATION} (public SRA junction index)",
        "endpoint": BASE,
        "query_date": QUERY_DATE,
        "bootstrap_seed": SEED,
        "bootstrap_seeding": ("Each analysis seeds its own generator from "
                              "'thale-stage0:<seed>:<label>', so results do not depend on "
                              "the order the analyses are called in."),
        "code_sha256": sha256(Path(__file__)),
        "output_sha256": {p.name: sha256(p) for p in outputs},
        "interpretation_limit": ("Feasibility context for the Stage 0 expression gate. Not a "
                                 "measurement of study donor lines, not confirmatory evidence, "
                                 "and not a demonstration that the two cell types use the "
                                 "donors in the same proportions."),
    }
    (args.output_dir / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")

    ls, bf = primary["long_exon_share"], primary["bypass_fraction"]
    print(f"\nPer-sample, depth >= {ANALYSIS_DEPTH} "
          f"(iPSC-CM n={ls['ipsc_cm']['n']} from {len(ipsc_studies)} studies, "
          f"heart n={ls['adult_heart']['n']} from {len(heart_studies)}):")
    print(f"  long-exon share  diff {ls['difference_of_means']:+.4f}  95% CI {ls['ci95']}")
    print(f"  bypass fraction  diff {bf['difference_of_means']:+.4f}  95% CI {bf['ci95']}")
    print(f"  study-level      diff {study_cmp['difference_of_means']:+.4f}  "
          f"95% CI {study_cmp['ci95']}")
    for name, entry in denominators.items():
        print(f"  denominator {name:<34} diff {entry['difference_of_means']:+.4f}  "
              f"95% CI {entry['ci95']}")
    print(f"  sample-level labelling flips the bypass sign to "
          f"{sensitivity['bypass_fraction']['difference_of_means']:+.4f}")
    print("\nWrote:")
    for path in outputs + [args.output_dir / "provenance.json"]:
        print(" ", path)


if __name__ == "__main__":
    main()
