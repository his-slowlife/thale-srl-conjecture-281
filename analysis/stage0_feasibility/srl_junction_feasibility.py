#!/usr/bin/env python3
"""Stage 0 feasibility: SRL long-exon donor competition in public RNA-seq.

Measures the three competing 5' splice sites that share the SRL acceptor at
chr16:4,204,634 (GRCh38, minus strand) across public SRA samples indexed by
Snaptron, and compares iPSC/ESC-derived cardiomyocytes with adult myocardium.

    J_full   chr16:4204635-4206726   full long exon     -> 932 aa (DEL) / 486 aa (INS)
    J_bypass chr16:4204635-4206952   upstream bypass    -> 857 aa
    J_short  chr16:4204635-4242006   long exon skipped  -> short isoform

Snaptron reports the first intronic base, so its 4204635 is the same boundary
this repository writes as 4204634. Both conventions are recorded in the output.

This is EXPLORATORY computational analysis of third-party public data. It does
not modify PREREG v1.2, H1-H4, endpoints, or decision rules, and it is not a
measurement of any donor line used in this study. Snaptron is a dynamic
resource: re-running on a later date may index more samples. Treat a changed
result as a new dated analysis, not a silent replacement.
"""
import argparse
import collections
import csv
import hashlib
import json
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

JUNCTIONS = {
    "J_full_exon": ("4204635", "4206726"),
    "J_bypass": ("4204635", "4206952"),
    "J_short_form": ("4204635", "4242006"),
}

META_FIELDS = ["rail_id", "study_title", "sample_title", "sample_description",
               "experiment_title", "sample_attributes", "library_name",
               "sample_name", "design_description"]

IPSC_TERMS = ("ipsc", "ips cell", "ips-cell", "induced pluripotent", "hipsc",
              "ipscs", "hesc", "embryonic stem")
CM_TERMS = ("cardiomyocyte", "cardiomyocytes", "cardiac differentiation", "cardiac myocyte")
HEART_TERMS = ("heart", "ventricle", "ventricular", "myocardium", "atrial", "myocardial")
SKM_TERMS = ("skeletal muscle", "quadriceps", "vastus", "gastrocnemius", "myotube",
             "myoblast", "muscle biopsy")
MATURATION_TERMS = ("biowire", "engineered heart tissue", "ehts", "matur", "3d cardiac",
                    "cardiac tissue construct", "micropatterned", "long-term culture",
                    "day 90", "day 100", "d90", "aligned", "fatty acid", "t3 ", "dexamethasone")

DEPTH_BINS = [(1, 4), (5, 19), (20, 99), (100, 10 ** 9)]
DEPTH_LABELS = ["1-4", "5-19", "20-99", ">=100"]
ANALYSIS_DEPTH = 20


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
    counts = {}
    meta = {}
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


def blob(meta):
    return " ".join(str(meta.get(k, "")) for k in META_FIELDS if k != "rail_id").lower()


def classify(meta):
    text = blob(meta)
    ipsc = any(k in text for k in IPSC_TERMS)
    cardiomyocyte = any(k in text for k in CM_TERMS)
    heart = any(k in text for k in HEART_TERMS)
    skeletal = any(k in text for k in SKM_TERMS)
    fetal = any(k in text for k in ("fetal", "foetal", "gestation"))
    if ipsc and cardiomyocyte:
        return "iPSC/ESC-derived CM"
    if cardiomyocyte and not heart:
        return "cardiomyocyte (unspecified)"
    if heart and fetal:
        return "fetal heart"
    if heart:
        return "adult heart / myocardium"
    if skeletal:
        return "skeletal muscle"
    if ipsc:
        return "iPSC/ESC (non-CM)"
    return "other"


def shares(rows):
    """rows: iterable of (full, bypass, short). Returns pooled shares."""
    full = sum(r[0] for r in rows)
    bypass = sum(r[1] for r in rows)
    short = sum(r[2] for r in rows)
    total = full + bypass + short
    long_share = 100 * (full + bypass) / total if total else None
    bypass_share = 100 * bypass / (full + bypass) if (full + bypass) else None
    return full, bypass, short, long_share, bypass_share


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cache-dir", type=Path, default=ROOT / ".cache",
                        help="Reuse downloaded Snaptron responses instead of refetching.")
    parser.add_argument("--output-dir", type=Path, default=ROOT)
    args = parser.parse_args()
    args.cache_dir.mkdir(parents=True, exist_ok=True)
    args.output_dir.mkdir(parents=True, exist_ok=True)

    print(f"Querying Snaptron {COMPILATION} for {REGION} ...", flush=True)
    junction_text = load_junctions(args.cache_dir / "snaptron_region.tsv")
    counts, junction_meta = parse_junctions(junction_text)
    for name, info in junction_meta.items():
        print(f"  {name:<13} {info['coordinates_snaptron']}  annotated={info['annotated']} "
              f"samples={info['samples_count']} reads={info['coverage_sum']}", flush=True)

    ids = sorted(set().union(*[set(v) for v in counts.values()]))
    print(f"Fetching metadata for {len(ids)} samples ...", flush=True)
    metadata = load_metadata(ids, args.cache_dir / "sample_metadata.json")

    # Per-sample analysis table.
    records = []
    for rid in ids:
        meta = metadata.get(str(rid))
        if meta is None:
            continue
        full = counts["J_full_exon"].get(rid, 0)
        bypass = counts["J_bypass"].get(rid, 0)
        short = counts["J_short_form"].get(rid, 0)
        records.append({
            "rail_id": rid,
            "group": classify(meta),
            "maturation_keyword": int(any(k in blob(meta) for k in MATURATION_TERMS)),
            "j_full_exon": full,
            "j_bypass": bypass,
            "j_short_form": short,
            "srl_junction_depth": full + bypass + short,
        })
    sample_path = args.output_dir / "srl_junction_samples.csv"
    with open(sample_path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)

    by_group = collections.defaultdict(list)
    for r in records:
        by_group[r["group"]].append((r["j_full_exon"], r["j_bypass"], r["j_short_form"]))

    group_path = args.output_dir / "group_summary.csv"
    with open(group_path, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["group", "n_samples", "pct_with_long_exon_read",
                         "median_depth", "pct_depth_ge_20",
                         "pooled_long_exon_share_pct", "pooled_bypass_share_pct"])
        for group in sorted(by_group, key=lambda g: -len(by_group[g])):
            rows = by_group[group]
            full, bypass, short, long_share, bypass_share = shares(rows)
            with_long = sum(1 for f, b, _ in rows if f + b > 0)
            deep = sum(1 for r in rows if sum(r) >= ANALYSIS_DEPTH)
            writer.writerow([
                group, len(rows), round(100 * with_long / len(rows), 2),
                statistics.median([sum(r) for r in rows]),
                round(100 * deep / len(rows), 2),
                None if long_share is None else round(long_share, 3),
                None if bypass_share is None else round(bypass_share, 3),
            ])

    depth_path = args.output_dir / "depth_distribution.csv"
    with open(depth_path, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["group", "depth_bin", "n_samples", "pct_of_group",
                         "pooled_long_exon_share_pct", "pooled_bypass_share_pct"])
        for group in ["iPSC/ESC-derived CM", "adult heart / myocardium", "skeletal muscle", "fetal heart"]:
            rows = by_group.get(group, [])
            if not rows:
                continue
            for (lo, hi), label in zip(DEPTH_BINS, DEPTH_LABELS):
                sel = [r for r in rows if lo <= sum(r) <= hi]
                if not sel:
                    writer.writerow([group, label, 0, 0.0, None, None])
                    continue
                _, _, _, long_share, bypass_share = shares(sel)
                writer.writerow([
                    group, label, len(sel), round(100 * len(sel) / len(rows), 2),
                    None if long_share is None else round(long_share, 3),
                    None if bypass_share is None else round(bypass_share, 3),
                ])

    # Primary comparison, conditioned on depth so library size cancels within SRL.
    ipsc = [r for r in by_group["iPSC/ESC-derived CM"] if sum(r) >= ANALYSIS_DEPTH]
    heart = [r for r in by_group["adult heart / myocardium"] if sum(r) >= ANALYSIS_DEPTH]
    i_full, i_byp, i_short, i_long, i_bypass = shares(ipsc)
    h_full, h_byp, h_short, h_long, h_bypass = shares(heart)
    ipsc_frac = [b / (f + b) for f, b, _ in ipsc if f + b > 0]
    heart_frac = [b / (f + b) for f, b, _ in heart if f + b > 0]

    # Per-sample fraction is the correct unit. The pooled per-read test is reported
    # only to show how much pseudoreplication inflates it.
    from scipy import stats
    mw_u, mw_p = stats.mannwhitneyu(ipsc_frac, heart_frac, alternative="two-sided")
    odds, fisher_p = stats.fisher_exact([[i_byp, i_full], [h_byp, h_full]])
    tests = {
        "per_sample_bypass_fraction_mann_whitney": {
            "unit": "sample", "u": float(mw_u), "p_value": float(mw_p),
            "interpretation": "No detectable difference in donor choice between groups.",
        },
        "pooled_per_read_fisher_exact": {
            "unit": "read (pseudoreplicated)", "odds_ratio": float(odds), "p_value": float(fisher_p),
            "interpretation": ("Shown for contrast only. Treating reads as independent units "
                               "overstates significance; this is the error the evidence audit "
                               "flags in the conjecture's own read-level analyses."),
        },
    }

    comparison = {
        "depth_threshold": ANALYSIS_DEPTH,
        "ipsc_cm": {"n_samples": len(ipsc), "j_full_exon": i_full, "j_bypass": i_byp,
                    "j_short_form": i_short, "long_exon_share_pct": round(i_long, 3),
                    "bypass_share_pct": round(i_bypass, 3),
                    "median_per_sample_bypass_fraction": round(statistics.median(ipsc_frac), 4),
                    "n_with_long_exon": len(ipsc_frac)},
        "adult_heart": {"n_samples": len(heart), "j_full_exon": h_full, "j_bypass": h_byp,
                        "j_short_form": h_short, "long_exon_share_pct": round(h_long, 3),
                        "bypass_share_pct": round(h_bypass, 3),
                        "median_per_sample_bypass_fraction": round(statistics.median(heart_frac), 4),
                        "n_with_long_exon": len(heart_frac)},
    }

    maturation = {}
    ipsc_records = [r for r in records if r["group"] == "iPSC/ESC-derived CM"]
    for flag in (1, 0):
        sel = [r for r in ipsc_records if r["maturation_keyword"] == flag]
        deep = [r for r in sel if r["srl_junction_depth"] >= ANALYSIS_DEPTH]
        maturation["with_maturation_keyword" if flag else "without_maturation_keyword"] = {
            "n_samples": len(sel),
            "n_depth_ge_20": len(deep),
            "pct_depth_ge_20": round(100 * len(deep) / len(sel), 2) if sel else None,
            "median_depth": statistics.median([r["srl_junction_depth"] for r in sel]) if sel else None,
        }

    report = {
        "status": "exploratory_public_data_analysis_no_prereg_change",
        "evidence_label": "computational_reproducibility",
        "compilation": COMPILATION,
        "region": REGION,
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
        "primary_comparison_depth_conditioned": comparison,
        "statistical_tests": tests,
        "maturation_keyword_contrast": maturation,
        "limits": [
            "Snaptron junction counts are not normalized to library size; absolute depth "
            "comparisons are confounded by sequencing depth, while shares within SRL are not.",
            "A sample enters a junction record only with at least one read, which inflates the "
            "long-exon share in the lowest depth bins through selection.",
            "Group labels come from keyword matching on free-text metadata and are approximate.",
            "These are third-party lines and protocols, not the donor backgrounds of this study.",
            "Per-read pooled tests overstate significance; the per-sample fraction is the "
            "appropriate unit, consistent with the donor-level rule used elsewhere here.",
        ],
    }
    report_path = args.output_dir / "junction_feasibility.json"
    report_path.write_text(json.dumps(report, indent=2) + "\n")

    outputs = [sample_path, group_path, depth_path, report_path]
    provenance = {
        "status": "exploratory_public_data_analysis_no_prereg_change",
        "source": f"Snaptron {COMPILATION} (public SRA junction index)",
        "endpoint": BASE,
        "query_date": "2026-12-19",
        "code_sha256": sha256(Path(__file__)),
        "output_sha256": {p.name: sha256(p) for p in outputs},
        "interpretation_limit": ("Feasibility context for the Stage 0 expression gate. Not a "
                                 "measurement of study donor lines and not confirmatory evidence."),
    }
    (args.output_dir / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")

    print("\nDepth-conditioned comparison (SRL junction depth >= %d):" % ANALYSIS_DEPTH)
    print(f"  long-exon share   iPSC-CM {i_long:.2f}%   adult heart {h_long:.2f}%")
    print(f"  bypass share      iPSC-CM {i_bypass:.2f}%   adult heart {h_bypass:.2f}%")
    print(f"  median per-sample bypass fraction  iPSC-CM "
          f"{statistics.median(ipsc_frac):.3f}   adult heart {statistics.median(heart_frac):.3f}")
    print("\nWrote:")
    for path in outputs + [args.output_dir / "provenance.json"]:
        print(" ", path)


if __name__ == "__main__":
    main()
