#!/usr/bin/env python3
"""Reference-based SRL junction assay design; no laboratory performance claims."""
import hashlib
import json
from pathlib import Path

import primer3

from analysis.derive_srl_products import read_fasta, translate

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "analysis/prehost_design/rna"
SNAP = ROOT / "reference/snapshots"


def rc(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def fasta_write(path, records):
    path.write_text("".join(f">{name}\n" + "\n".join(seq[i:i+60] for i in range(0, len(seq), 60)) + "\n"
                    for name, seq in records))


def oligomer_stats(seq):
    tm = primer3.calc_tm(seq, mv_conc=50, dv_conc=1.5, dntp_conc=0.2, dna_conc=200)
    hairpin = primer3.calc_hairpin(seq, mv_conc=50, dv_conc=1.5, dntp_conc=0.2, dna_conc=200)
    homodimer = primer3.calc_homodimer(seq, mv_conc=50, dv_conc=1.5, dntp_conc=0.2, dna_conc=200)
    gc = 100 * sum(b in "GC" for b in seq) / len(seq)
    homopolymer = max(len(x) for x in __import__('re').findall(r"A+|C+|G+|T+", seq))
    return {"length": len(seq), "tm_C": round(tm, 2), "gc_percent": round(gc, 1),
            "max_homopolymer": homopolymer, "hairpin_tm_C": round(hairpin.tm, 2),
            "homodimer_tm_C": round(homodimer.tm, 2)}


def junction_probes(seq, boundary, route):
    rows = []
    for left in range(10, 16):
        for right in range(10, 16):
            probe = seq[boundary-left:boundary] + seq[boundary:boundary+right]
            if len(probe) != left + right:
                continue
            stats = oligomer_stats(probe)
            if not 63 <= stats["tm_C"] <= 72 or not 25 <= stats["gc_percent"] <= 70:
                continue
            if stats["max_homopolymer"] > 4 or stats["hairpin_tm_C"] > 45 or stats["homodimer_tm_C"] > 45:
                continue
            score = abs(stats["tm_C"] - 68) + .2 * abs(len(probe) - 24)
            rows.append({"route": route, "junction_bases_left": left, "junction_bases_right": right,
                         "probe_5_3": probe, "score": round(score, 3), **stats})
    return sorted(rows, key=lambda r: (r["score"], r["probe_5_3"]))


def common_pairs(templates, upstream, target, size_range):
    design = primer3.bindings.design_primers(
        seq_args={"SEQUENCE_ID": "SRL_upstream_bypass", "SEQUENCE_TEMPLATE": upstream,
                  "SEQUENCE_TARGET": [target - 25, 50]},
        global_args={"PRIMER_NUM_RETURN": 30, "PRIMER_OPT_SIZE": 21, "PRIMER_MIN_SIZE": 19,
                     "PRIMER_MAX_SIZE": 25, "PRIMER_OPT_TM": 60.0, "PRIMER_MIN_TM": 57.0,
                     "PRIMER_MAX_TM": 64.0, "PRIMER_MIN_GC": 30.0, "PRIMER_MAX_GC": 70.0,
                     "PRIMER_MAX_POLY_X": 4, "PRIMER_PRODUCT_SIZE_RANGE": [size_range],
                     "PRIMER_EXPLAIN_FLAG": 1})
    pairs = []
    for i in range(design.get("PRIMER_PAIR_NUM_RETURNED", 0)):
        left = design[f"PRIMER_LEFT_{i}_SEQUENCE"]
        right = design[f"PRIMER_RIGHT_{i}_SEQUENCE"]
        occurrences = {name: (seq.count(left), seq.count(rc(right))) for name, seq in templates.items()}
        if any(a != 1 or b != 1 for a, b in occurrences.values()):
            continue
        products = {}
        bindings = {}
        for name, seq in templates.items():
            start = seq.index(left)
            right_start = seq.index(rc(right), start)
            end = right_start + len(right)
            products[name] = end - start
            bindings[name] = (start, right_start, end)
        signature = "|".join(f"{name}:{bindings[name][0]}:{bindings[name][1]}:{products[name]}"
                             for name in sorted(bindings))
        size_signature = "|".join(str(products[name]) for name in sorted(products))
        row = {"rank": i + 1, "left_primer_5_3": left, "right_primer_and_rt_primer_5_3": right,
               "binding_architecture_id": hashlib.sha1(signature.encode()).hexdigest()[:12],
               "amplicon_size_signature": size_signature,
               "left_binding_upstream_0based": bindings["SRL_upstream_bypass_IVT"][0],
               "right_binding_upstream_0based": bindings["SRL_upstream_bypass_IVT"][1],
               "left_binding_full_DEL_0based": bindings["SRL_full_exon_DEL_IVT"][0],
               "right_binding_full_DEL_0based": bindings["SRL_full_exon_DEL_IVT"][1],
               "upstream_amplicon_bp": products["SRL_upstream_bypass_IVT"],
               "full_DEL_amplicon_bp": products["SRL_full_exon_DEL_IVT"],
               "reference_amplicon_bp": products["ENST00572111_INS_reference"],
               "primer3_pair_penalty": round(design[f"PRIMER_PAIR_{i}_PENALTY"], 4)}
        row.update({f"left_{k}": v for k, v in oligomer_stats(left).items()})
        row.update({f"right_{k}": v for k, v in oligomer_stats(right).items()})
        pairs.append(row)
    return pairs


def architecture_summary(rows):
    return {"rows": len(rows),
            "unique_exact_binding_architectures": len({r["binding_architecture_id"] for r in rows}),
            "unique_amplicon_size_signatures": len({r["amplicon_size_signature"] for r in rows}),
            "unique_left_primers": len({r["left_primer_5_3"] for r in rows}),
            "unique_right_primers": len({r["right_primer_and_rt_primer_5_3"] for r in rows})}


def route_pairs(seq, boundary, route, size_range=(90, 180)):
    """Separate short amplicons; route specificity is conferred by the probe."""
    design = primer3.bindings.design_primers(
        seq_args={"SEQUENCE_ID": route, "SEQUENCE_TEMPLATE": seq,
                  "SEQUENCE_TARGET": [boundary - 25, 50]},
        global_args={"PRIMER_NUM_RETURN": 50, "PRIMER_OPT_SIZE": 21, "PRIMER_MIN_SIZE": 19,
                     "PRIMER_MAX_SIZE": 25, "PRIMER_OPT_TM": 60.0, "PRIMER_MIN_TM": 57.0,
                     "PRIMER_MAX_TM": 64.0, "PRIMER_MIN_GC": 30.0, "PRIMER_MAX_GC": 70.0,
                     "PRIMER_MAX_POLY_X": 4, "PRIMER_PRODUCT_SIZE_RANGE": [list(size_range)],
                     "PRIMER_EXPLAIN_FLAG": 1})
    rows = []
    for i in range(design.get("PRIMER_PAIR_NUM_RETURNED", 0)):
        left = design[f"PRIMER_LEFT_{i}_SEQUENCE"]
        right = design[f"PRIMER_RIGHT_{i}_SEQUENCE"]
        if seq.count(left) != 1 or seq.count(rc(right)) != 1:
            continue
        start = seq.index(left)
        end = seq.index(rc(right), start) + len(right)
        row = {"route": route, "source_rank": i + 1, "left_primer_5_3": left,
               "right_primer_and_rt_primer_5_3": right, "amplicon_bp": end - start,
               "left_binding_0based": start, "right_binding_0based": end - len(right),
               "primer3_pair_penalty": round(design[f"PRIMER_PAIR_{i}_PENALTY"], 4)}
        row.update({f"left_{k}": v for k, v in oligomer_stats(left).items()})
        row.update({f"right_{k}": v for k, v in oligomer_stats(right).items()})
        rows.append(row)
    return rows


def single_probe_fit(pair, probe, seq, boundary):
    start = seq.index(pair["left_primer_5_3"])
    right = pair["right_primer_and_rt_primer_5_3"]
    end = seq.index(rc(right), start) + len(right)
    probe_start = boundary - probe["junction_bases_left"]
    probe_end = boundary + probe["junction_bases_right"]
    return start <= probe_start < probe_end <= end


def select_short_route(seq, boundary, route, probes):
    for pair in route_pairs(seq, boundary, route):
        if max(pair["left_hairpin_tm_C"], pair["right_hairpin_tm_C"],
               pair["left_homodimer_tm_C"], pair["right_homodimer_tm_C"]) >= 45:
            continue
        for probe in probes:
            if single_probe_fit(pair, probe, seq, boundary):
                return {**pair, "probe_5_3": probe["probe_5_3"],
                        "route_specificity_mechanism": "junction_probe; primers are not asserted allele- or route-specific",
                        "architecture_role": "short_alternative_for_same_IVT_mixture_comparison"}
    raise RuntimeError(f"No short route amplicon with a compatible probe: {route}")


def probes_fit(pair, full_probe, bypass_probe, full_del, upstream):
    for seq, probe, boundary in ((full_del, full_probe, 1446), (upstream, bypass_probe, 1220)):
        left = pair["left_primer_5_3"]
        right = pair["right_primer_and_rt_primer_5_3"]
        start = seq.index(left)
        end = seq.index(rc(right), start) + len(right)
        probe_start = boundary - probe["junction_bases_left"]
        probe_end = boundary + probe["junction_bases_right"]
        if not start <= probe_start < probe_end <= end:
            return False
    return True


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cdna = read_fasta(SNAP / "ENST00000572111.1.cdna.fasta")[0][1]
    assert len(cdna) == 5587
    full_del = cdna[:1418] + cdna[1419:]
    upstream = cdna[:1220] + cdna[1446:]
    templates = {"ENST00572111_INS_reference": cdna, "SRL_full_exon_DEL_IVT": full_del,
                 "SRL_upstream_bypass_IVT": upstream}
    assert (len(cdna), len(full_del), len(upstream)) == (5587, 5586, 5361)
    assert len(cdna) - len(upstream) == 226
    assert len(full_del) - len(upstream) == 225
    assert len(translate(full_del, 8)) == 932 and len(translate(upstream, 8)) == 857

    target = 1220
    dpcr_pairs = common_pairs(templates, upstream, target, [80, 180])
    rnaseq_pairs = common_pairs(templates, upstream, target, [250, 450])
    assert dpcr_pairs and rnaseq_pairs, "No common primer pair survived exact-match checks"

    full_probes = junction_probes(full_del, 1446, "full_exon")
    bypass_probes = junction_probes(upstream, 1220, "upstream_bypass")
    selected = []
    for fp in full_probes:
        fp["full_exon_DEL_occurrences"] = full_del.count(fp["probe_5_3"])
        fp["upstream_occurrences"] = upstream.count(fp["probe_5_3"])
        fp["INS_reference_occurrences"] = cdna.count(fp["probe_5_3"])
        if fp["full_exon_DEL_occurrences"] == fp["INS_reference_occurrences"] == 1 and fp["upstream_occurrences"] == 0:
            selected.append(fp)
    full_probes = selected[:10]
    selected = []
    for bp in bypass_probes:
        bp["full_exon_DEL_occurrences"] = full_del.count(bp["probe_5_3"])
        bp["upstream_occurrences"] = upstream.count(bp["probe_5_3"])
        bp["INS_reference_occurrences"] = cdna.count(bp["probe_5_3"])
        if bp["upstream_occurrences"] == 1 and bp["full_exon_DEL_occurrences"] == bp["INS_reference_occurrences"] == 0:
            selected.append(bp)
    bypass_probes = selected[:10]
    assert full_probes and bypass_probes

    dpcr_pair = next(pair for pair in dpcr_pairs
                     if max(pair["left_hairpin_tm_C"], pair["right_hairpin_tm_C"],
                            pair["left_homodimer_tm_C"], pair["right_homodimer_tm_C"]) < 45
                     and probes_fit(pair, full_probes[0], bypass_probes[0], full_del, upstream))
    rnaseq_pair = next(pair for pair in rnaseq_pairs
                       if max(pair["left_hairpin_tm_C"], pair["right_hairpin_tm_C"],
                              pair["left_homodimer_tm_C"], pair["right_homodimer_tm_C"]) < 45
                       and probes_fit(pair, full_probes[0], bypass_probes[0], full_del, upstream))
    short_routes = [select_short_route(full_del, 1446, "full_exon_DEL", full_probes),
                    select_short_route(upstream, 1220, "upstream_bypass", bypass_probes)]

    import csv
    for filename, rows in (("dpcr_common_primer_pairs.csv", dpcr_pairs),
                           ("targeted_rnaseq_common_primer_pairs.csv", rnaseq_pairs)):
        with (OUT / filename).open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader(); writer.writerows(rows)
    with (OUT / "short_route_amplicon_alternatives.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(short_routes[0]), lineterminator="\n")
        writer.writeheader(); writer.writerows(short_routes)
    with (OUT / "junction_probe_candidates.csv").open("w", newline="") as handle:
        rows = full_probes + bypass_probes
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader(); writer.writerows(rows)
    fasta_write(OUT / "allele_matched_ivt_templates.fasta",
                [("SRL_full_exon_DEL_IVT_length_5586", full_del),
                 ("SRL_upstream_bypass_IVT_length_5361", upstream)])
    fasta_write(OUT / "reference_transcript.fasta", [("ENST00000572111.1_INS_reference_length_5587", cdna)])

    report = {
        "status": "reference_based_two_route_long_transcript_candidates_not_laboratory_validated",
        "primary_scope": "Homozygous two-route H1 pilot: full-exon route versus upstream-bypass route. This is not a complete four-isoform or allele-specific RNA panel.",
        "expanded_panel_status": "INS/DEL allele-specific heterozygous ASE and a separate canonical 473 assay are optional expanded-panel work, not blockers for the primary homozygous two-route H1 pilot.",
        "transcript": "ENST00000572111.1",
        "template_lengths_nt": {"INS_reference": len(cdna), "full_exon_DEL": len(full_del), "upstream_bypass": len(upstream)},
        "length_differences_nt": {"INS_reference_minus_upstream": 226, "full_exon_DEL_minus_upstream": 225},
        "translation_lengths_aa": {"full_exon_DEL": 932, "upstream_bypass": 857},
        "common_primer_pairs_passing_exact_match": {"dpcr": len(dpcr_pairs), "targeted_rnaseq": len(rnaseq_pairs)},
        "candidate_architecture_deduplication": {"dpcr": architecture_summary(dpcr_pairs),
                                                  "targeted_rnaseq": architecture_summary(rnaseq_pairs)},
        "short_route_alternatives": {r["route"]: {"amplicon_bp": r["amplicon_bp"], "probe_5_3": r["probe_5_3"],
                                                   "route_specificity_mechanism": r["route_specificity_mechanism"]}
                                      for r in short_routes},
        "probe_candidates": {"full_exon": len(full_probes), "upstream_bypass": len(bypass_probes)},
        "recommended_screening_set": {"dpcr_primer_pair_rank": dpcr_pair["rank"],
                                      "dpcr_amplicons_bp": {"upstream": dpcr_pair["upstream_amplicon_bp"], "full_DEL": dpcr_pair["full_DEL_amplicon_bp"]},
                                      "targeted_rnaseq_primer_pair_rank": rnaseq_pair["rank"],
                                      "targeted_rnaseq_amplicons_bp": {"upstream": rnaseq_pair["upstream_amplicon_bp"], "full_DEL": rnaseq_pair["full_DEL_amplicon_bp"]},
                                      "full_exon_probe": full_probes[0]["probe_5_3"],
                                      "upstream_bypass_probe": bypass_probes[0]["probe_5_3"],
                                      "both_probes_inside_selected_amplicons": True,
                                      "selected_primer_secondary_structure_filter": "hairpin and homodimer Tm below 45 C"},
        "specificity_scope": "Exact occurrence in the three locked SRL templates only. No transcriptome-wide or genome-wide specificity claim.",
        "not_measured": ["LoD", "LoQ", "RT efficiency", "recovery", "probe cross-reactivity", "matrix effects", "donor-haplotype compatibility"],
        "ivt_production_note": "Sequences are reference payloads only. Cap, poly(A), promoter, purification and quantification designs require the selected production route."
    }
    specificity_path = OUT / "specificity/specificity_summary.json"
    if specificity_path.exists():
        specificity = json.loads(specificity_path.read_text())
        report["specificity_scope"] = "GENCODE v47 transcriptome and Ensembl 113 GRCh38 full-length BLAST near-match and primer-pair screen. Sequence screening only; no laboratory specificity claim."
        report["reference_wide_specificity"] = {"summary": "specificity/specificity_summary.json",
            "selected_assays": specificity["selected_assay_results"],
            "selected_probes": specificity.get("selected_probe_results", []),
            "alternative_SRL_transcripts": specificity["SRL_transcripts_with_oligo_hits"]}
    (OUT / "rna_design_summary.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
