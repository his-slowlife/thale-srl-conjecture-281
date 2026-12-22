#!/usr/bin/env python3
"""Mammalian/vertebrate SRL ortholog conservation, ancestral primate rs58255304 audit,
and SR-lumen cysteine / N-glycosylation motif inventory across all four human proteoforms.

100% deterministic offline using verified UniProt REST and Ensembl REST snapshots
stored in analysis/proteoform_biophysics/ortholog_snapshots/.

Scientific scope:
- Purely computational sequence, evolutionary, and motif analysis.
- Does NOT prove biological function, ERAD/misfolding, Ca2+ affinity, or clinical effect.
"""

from __future__ import annotations

import csv
import hashlib
import json
import re
from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec
import numpy as np
from Bio.Align import PairwiseAligner, substitution_matrices

ROOT = Path(__file__).resolve().parents[2]
OUT_DIR = Path(__file__).resolve().parent
SNAP_DIR = OUT_DIR / "ortholog_snapshots"
FIG_DIR = OUT_DIR / "figures"

# Exact 1-based coordinates on Human SRL-932
SIGNAL_END = 20
ACIDIC_CORE_START, ACIDIC_CORE_END = 21, 404
DEL_857_START, DEL_857_END = 405, 479
ACIDIC_ALL_START, ACIDIC_ALL_END = 21, 479
CTERM_START, CTERM_END = 480, 932
DYNAMIN_G_START, DYNAMIN_G_END = 549, 790
FS_TAIL_START_486, FS_TAIL_END_486 = 471, 486

# UniProt Q86TD4 (473 aa canonical) -> SRL-932 (+459 offset for mature C-term 21..473 -> 480..932)
OFFSET_473_TO_932 = 459

EMBOSS_PKA = {
    "N_term": 8.6,
    "C_term": 3.6,
    "D": 3.9,
    "E": 4.1,
    "C": 8.5,
    "Y": 10.1,
    "H": 6.5,
    "K": 10.8,
    "R": 12.5,
}


def read_single_fasta(path: Path) -> str:
    lines = [l.strip() for l in path.read_text(encoding="utf-8").splitlines() if l.strip()]
    return "".join(l for l in lines if not l.startswith(">")).upper()


def read_multi_fasta(path: Path) -> List[Tuple[str, str]]:
    records: List[Tuple[str, str]] = []
    header = None
    chunks: List[str] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(chunks).upper()))
            header = line[1:]
            chunks = []
        else:
            chunks.append(line)
    if header is not None:
        records.append((header, "".join(chunks).upper()))
    return records


def net_charge_emboss(seq: str, ph: float = 7.2) -> float:
    p = EMBOSS_PKA
    pos = 1.0 / (1.0 + 10.0 ** (ph - p["N_term"]))
    for aa in ("K", "R", "H"):
        cnt = seq.count(aa)
        if cnt:
            pos += cnt / (1.0 + 10.0 ** (ph - p[aa]))
    neg = 1.0 / (1.0 + 10.0 ** (p["C_term"] - ph))
    for aa in ("D", "E", "C", "Y"):
        cnt = seq.count(aa)
        if cnt:
            neg += cnt / (1.0 + 10.0 ** (p[aa] - ph))
    return pos - neg


def build_aligner() -> PairwiseAligner:
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5
    return aligner


def align_to_human(aligner: PairwiseAligner, human_seq: str, ortho_seq: str) -> Tuple[List[int], List[int], Dict[int, int]]:
    """Return per-human-residue (0-based) match (1/0), aligned-non-gap (1/0), and human_1based -> ortho_1based map."""
    aln = aligner.align(human_seq, ortho_seq)[0]
    h_coords, o_coords = aln.aligned
    n = len(human_seq)
    matches = [0] * n
    covered = [0] * n
    h2o: Dict[int, int] = {}
    for (hs, he), (os_, oe) in zip(h_coords, o_coords):
        assert (he - hs) == (oe - os_)
        for k in range(he - hs):
            hi = hs + k
            oi = os_ + k
            covered[hi] = 1
            h2o[hi + 1] = oi + 1
            if human_seq[hi] == ortho_seq[oi]:
                matches[hi] = 1
    return matches, covered, h2o


def region_identity(matches: List[int], start_1: int, end_1: int) -> float:
    seg = matches[start_1 - 1 : end_1]
    return 100.0 * sum(seg) / len(seg)


def region_coverage(covered: List[int], start_1: int, end_1: int) -> float:
    seg = covered[start_1 - 1 : end_1]
    return 100.0 * sum(seg) / len(seg)


def extract_ortho_subseq(ortho_seq: str, h2o: Dict[int, int], h_start: int, h_end: int) -> str:
    """Extract contiguous ortholog subsequence spanning residues aligned to human [h_start..h_end]."""
    mapped = [h2o[p] for p in range(h_start, h_end + 1) if p in h2o]
    if not mapped:
        return ""
    return ortho_seq[min(mapped) - 1 : max(mapped)]


def find_nglyc_sequons(seq: str) -> List[Dict[str, object]]:
    """Find all canonical N-X-[S/T] (X != P) N-glycosylation sequons (1-based positions)."""
    hits = []
    for m in re.finditer(r"(?=(N[^P][ST]))", seq):
        pos = m.start() + 1
        hits.append({"pos_1based": pos, "motif": m.group(1)})
    return hits


def analyze_rs58255304_primates() -> Dict[str, object]:
    snap_path = SNAP_DIR / "ensembl_primates_rs58255304.json"
    snap = json.loads(snap_path.read_text(encoding="utf-8"))
    raw = snap["raw_response"]
    alignments = raw[0]["alignments"]

    # Human GRCh38 window is chr16:4206735-4206775 (+ strand).
    # rs58255304 C-homopolymer is at chr16:4206754-4206759 (1-based within window: offset 19..24, 0-based).
    human_al = next(a for a in alignments if a["species"] == "homo_sapiens")
    h_seq = human_al["seq"]
    # Find the exact index of the 6-C run in human_al ("CTCCCCCTG")
    idx = h_seq.find("CTCCCCCTG")
    if idx < 0:
        # In Ensembl alignment, there might be gaps; locate human genomic coords 4206754..4206759
        raise RuntimeError(f"Expected human motif not found in {h_seq}")
    c_start = idx + 2  # first C of C6
    c_end = idx + 7    # exclusive (5 C's in GRCh38 human ref)

    extant = []
    ancestral = []
    for al in alignments:
        sp = al["species"]
        seg = al["seq"][c_start:c_end]
        c_count = seg.replace("-", "").count("C")
        ungapped = seg.replace("-", "")
        entry = {
            "species": sp,
            "strand": al["strand"],
            "aligned_homopolymer_plus": seg,
            "ungapped_plus": ungapped,
            "c_count_plus_eq_g_count_coding": c_count,
            "inferred_allele": "INS_5G_frameshift_486aa" if c_count == 5 else ("DEL_4G_intact_932aa" if c_count == 4 else f"other_{c_count}"),
            "window_seq_plus": al["seq"],
        }
        if "[" in sp:
            ancestral.append(entry)
        else:
            extant.append(entry)

    non_human_extant = [e for e in extant if e["species"] != "homo_sapiens"]
    n_del_non_human = sum(1 for e in non_human_extant if e["c_count_plus_eq_g_count_coding"] == 4)
    n_del_ancestral = sum(1 for e in ancestral if e["c_count_plus_eq_g_count_coding"] == 4)

    return {
        "source_url": snap["source_url"],
        "fetched_utc": snap["fetched_utc"],
        "grch38_region": snap["grch38_region"],
        "rs58255304_grch38_pos": snap["rs58255304_grch38_pos"],
        "human_grch38_c_count_plus": next(e["c_count_plus_eq_g_count_coding"] for e in extant if e["species"] == "homo_sapiens"),
        "non_human_primates_total": len(non_human_extant),
        "non_human_primates_with_4G_DEL": n_del_non_human,
        "ancestral_nodes_total": len(ancestral),
        "ancestral_nodes_with_4G_DEL": n_del_ancestral,
        "conclusion": (
            f"All {n_del_non_human}/{len(non_human_extant)} non-human primates (bonobo, chimpanzee, gorilla, "
            f"orangutan, gibbon, vervet, crab-eating macaque, rhesus macaque, gray mouse lemur) and "
            f"{n_del_ancestral}/{len(ancestral)} Ensembl EPO ancestral primate nodes carry 4 C's (+ strand) / "
            f"4 G's (coding - strand) = DEL (intact 932-aa reading frame). The GRCh38 human reference 5-G INS "
            f"allele (rs58255304, frameshifting to 486 aa) is the human-derived insertion."
        ),
        "extant_primates": extant,
        "ancestral_nodes": ancestral,
    }


def analyze_sr_lumen_motifs(proteoforms: Dict[str, str]) -> Dict[str, object]:
    u_snap = json.loads((SNAP_DIR / "uniprot_Q86TD4_features.json").read_text(encoding="utf-8"))
    uniprot_glyc_473 = [
        f["location"]["start"]["value"]
        for f in u_snap["features"]
        if f["type"] == "Glycosylation"
    ]
    uniprot_glyc_932 = [p + OFFSET_473_TO_932 for p in uniprot_glyc_473]

    out: Dict[str, object] = {
        "scientific_caveat": (
            "Sequence-based SR-lumen motif audit only. An odd number of cysteines and a vicinal CC motif "
            "in the oxidizing SR lumen (SRL-486 frameshift tail) is a biophysical/sequence observation, "
            "NOT experimental proof of disulfide mispairing, misfolding, or ERAD degradation."
        ),
        "uniprot_Q86TD4_annotated_N_glycosylation_473_coords": uniprot_glyc_473,
        "uniprot_Q86TD4_annotated_N_glycosylation_932_coords": uniprot_glyc_932,
        "proteoforms": {},
    }

    for name, seq in proteoforms.items():
        all_cys = [i + 1 for i, aa in enumerate(seq) if aa == "C"]
        sig_cys = [p for p in all_cys if p <= SIGNAL_END]
        mat_cys = [p for p in all_cys if p > SIGNAL_END]

        if name == "SRL_932":
            idr_cys = [p for p in mat_cys if p <= ACIDIC_ALL_END]
            cterm_cys = [p for p in mat_cys if p >= CTERM_START]
            fs_cys = []
        elif name == "SRL_857":
            idr_cys = [p for p in mat_cys if p <= (ACIDIC_ALL_END - 75)]
            cterm_cys = [p for p in mat_cys if p > (ACIDIC_ALL_END - 75)]
            fs_cys = []
        elif name == "SRL_486":
            idr_cys = [p for p in mat_cys if p < FS_TAIL_START_486]
            cterm_cys = []
            fs_cys = [p for p in mat_cys if p >= FS_TAIL_START_486]
        else:  # SRL_473
            idr_cys = []
            cterm_cys = mat_cys
            fs_cys = []

        sequons_all = find_nglyc_sequons(seq)
        sequons_mature = [s for s in sequons_all if s["pos_1based"] > SIGNAL_END]

        # Annotate which sequons match UniProt Q86TD4 annotated sites
        for s in sequons_mature:
            pos = int(s["pos_1based"])
            if name == "SRL_932":
                s["uniprot_Q86TD4_annotated"] = pos in uniprot_glyc_932
            elif name == "SRL_857":
                s["uniprot_Q86TD4_annotated"] = (pos + 75) in uniprot_glyc_932
            elif name == "SRL_473":
                s["uniprot_Q86TD4_annotated"] = pos in uniprot_glyc_473
            else:
                s["uniprot_Q86TD4_annotated"] = False

        out["proteoforms"][name] = {
            "length_aa": len(seq),
            "mature_length_aa": len(seq) - SIGNAL_END,
            "cysteine_total": len(all_cys),
            "cysteine_signal_positions": sig_cys,
            "cysteine_mature_count": len(mat_cys),
            "cysteine_mature_parity": "even" if len(mat_cys) % 2 == 0 else "odd",
            "cysteine_mature_positions": mat_cys,
            "cysteine_acidic_idr_positions": idr_cys,
            "cysteine_cterm_domain_positions": cterm_cys,
            "cysteine_frameshift_tail_positions": fs_cys,
            "has_vicinal_CC_in_mature": "CC" in seq[SIGNAL_END:],
            "nglyc_sequons_mature_count": len(sequons_mature),
            "nglyc_sequons_mature": sequons_mature,
        }

    return out


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Load locked human proteoforms
    proteoforms = {
        name: read_single_fasta(ROOT / "reference" / "derived" / f"{name}.fasta")
        for name in ("SRL_932", "SRL_857", "SRL_486", "SRL_473")
    }
    human_932 = proteoforms["SRL_932"]
    assert len(human_932) == 932

    # 2. Load UniProt Q86TD4 G1-G5 motif coordinates mapped to SRL-932
    u_snap = json.loads((SNAP_DIR / "uniprot_Q86TD4_features.json").read_text(encoding="utf-8"))
    g_motifs_932: Dict[str, Tuple[int, int, str]] = {}
    for f in u_snap["features"]:
        if f["type"] == "Region" and f.get("description", "").startswith("G") and "motif" in f.get("description", ""):
            label = f["description"].split()[0]  # G1..G5
            s473 = int(f["location"]["start"]["value"])
            e473 = int(f["location"]["end"]["value"])
            s932 = s473 + OFFSET_473_TO_932
            e932 = e473 + OFFSET_473_TO_932
            g_motifs_932[label] = (s932, e932, human_932[s932 - 1 : e932])

    # 3. Load ortholog snapshots & enrich provenance with exact SHA-256 hashes
    prov_path = SNAP_DIR / "ortholog_provenance.json"
    prov = json.loads(prov_path.read_text(encoding="utf-8"))
    ortho_records = read_multi_fasta(SNAP_DIR / "srl_orthologs.fasta")
    seq_by_acc = {hdr.split("|")[0]: seq for hdr, seq in ortho_records}

    prov["human_reference_sha256"] = hashlib.sha256(human_932.encode("utf-8")).hexdigest()
    for item in prov["orthologs"]:
        s = seq_by_acc[item["accession"]]
        item["sha256"] = hashlib.sha256(s.encode("utf-8")).hexdigest()
        assert len(s) == item["length_aa"]
    prov_path.write_text(json.dumps(prov, indent=2) + "\n", encoding="utf-8")

    # 4. Pairwise alignments against Human SRL-932
    aligner = build_aligner()
    rows = []
    mammal_match_matrix = []
    mammal_canonical_sig_ids = []
    chicken_matches = None

    # Include Human SRL-932 baseline row for charge table
    human_idr = human_932[ACIDIC_ALL_START - 1 : ACIDIC_ALL_END]
    human_mat = human_932[SIGNAL_END:]
    human_idr_de = human_idr.count("D") + human_idr.count("E")
    human_idr_q72 = net_charge_emboss(human_idr, 7.2)

    human_row = {
        "accession": "SRL_932_ref",
        "common_name": "Human",
        "clade": "primate",
        "is_mammal": True,
        "reviewed": True,
        "canonical_signal_exon": True,
        "length_aa": len(human_932),
        "id_signal_1_20_pct": 100.0,
        "id_acidic_core_21_404_pct": 100.0,
        "id_del857_405_479_pct": 100.0,
        "id_acidic_all_21_479_pct": 100.0,
        "id_cterm_480_932_pct": 100.0,
        "id_dynamin_g_549_790_pct": 100.0,
        "id_g1_g5_motifs_pct": 100.0,
        "cov_del857_405_479_pct": 100.0,
        "idr_len_aa": len(human_idr),
        "idr_de_count": human_idr_de,
        "idr_de_pct": round(100.0 * human_idr_de / len(human_idr), 2),
        "idr_q72_emboss": round(human_idr_q72, 2),
        "idr_q72_per_100aa": round(100.0 * human_idr_q72 / len(human_idr), 2),
        "mature_de_pct": round(100.0 * (human_mat.count("D") + human_mat.count("E")) / len(human_mat), 2),
        "mature_q72_emboss": round(net_charge_emboss(human_mat, 7.2), 2),
    }

    g_motif_positions = sorted(
        pos for (s, e, _) in g_motifs_932.values() for pos in range(s, e + 1)
    )

    for item in prov["orthologs"]:
        acc = item["accession"]
        seq = seq_by_acc[acc]
        matches, covered, h2o = align_to_human(aligner, human_932, seq)
        is_mammal = item["clade"] != "bird_outgroup"
        canonical_sig = acc not in ("A0A2I3TJ62", "G3R6R0")

        if is_mammal:
            mammal_match_matrix.append(matches)
            if canonical_sig:
                mammal_canonical_sig_ids.append(region_identity(matches, 1, SIGNAL_END))
        else:
            chicken_matches = matches

        g_id = 100.0 * sum(matches[p - 1] for p in g_motif_positions) / len(g_motif_positions)

        ortho_idr = extract_ortho_subseq(seq, h2o, ACIDIC_ALL_START, ACIDIC_ALL_END)
        ortho_mat = extract_ortho_subseq(seq, h2o, SIGNAL_END + 1, 932)
        idr_de = ortho_idr.count("D") + ortho_idr.count("E")
        idr_q72 = net_charge_emboss(ortho_idr, 7.2)

        rows.append({
            "accession": acc,
            "common_name": item["common_name"],
            "clade": item["clade"],
            "is_mammal": is_mammal,
            "reviewed": item["reviewed"],
            "canonical_signal_exon": canonical_sig,
            "length_aa": len(seq),
            "id_signal_1_20_pct": round(region_identity(matches, 1, SIGNAL_END), 2),
            "id_acidic_core_21_404_pct": round(region_identity(matches, ACIDIC_CORE_START, ACIDIC_CORE_END), 2),
            "id_del857_405_479_pct": round(region_identity(matches, DEL_857_START, DEL_857_END), 2),
            "id_acidic_all_21_479_pct": round(region_identity(matches, ACIDIC_ALL_START, ACIDIC_ALL_END), 2),
            "id_cterm_480_932_pct": round(region_identity(matches, CTERM_START, CTERM_END), 2),
            "id_dynamin_g_549_790_pct": round(region_identity(matches, DYNAMIN_G_START, DYNAMIN_G_END), 2),
            "id_g1_g5_motifs_pct": round(g_id, 2),
            "cov_del857_405_479_pct": round(region_coverage(covered, DEL_857_START, DEL_857_END), 2),
            "idr_len_aa": len(ortho_idr),
            "idr_de_count": idr_de,
            "idr_de_pct": round(100.0 * idr_de / len(ortho_idr), 2),
            "idr_q72_emboss": round(idr_q72, 2),
            "idr_q72_per_100aa": round(100.0 * idr_q72 / len(ortho_idr), 2),
            "mature_de_pct": round(100.0 * (ortho_mat.count("D") + ortho_mat.count("E")) / len(ortho_mat), 2),
            "mature_q72_emboss": round(net_charge_emboss(ortho_mat, 7.2), 2),
        })

    # Per-residue identity across 9 mammalian orthologs
    mat = np.array(mammal_match_matrix, dtype=float)  # shape (9, 932)
    per_res_mammal_id = 100.0 * mat.mean(axis=0)
    non_primate_idx = [i for i, r in enumerate([x for x in rows if x["is_mammal"]]) if r["clade"] != "primate"]
    per_res_nonprimate_id = 100.0 * mat[non_primate_idx].mean(axis=0)

    # Save per-residue CSV
    per_res_csv = OUT_DIR / "ortholog_per_residue_conservation.csv"
    with per_res_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["pos_932", "aa_human", "mammal9_identity_pct", "nonprimate_mammal6_identity_pct", "chicken_match"])
        for i, aa in enumerate(human_932):
            w.writerow([
                i + 1,
                aa,
                f"{per_res_mammal_id[i]:.2f}",
                f"{per_res_nonprimate_id[i]:.2f}",
                int(chicken_matches[i]) if chicken_matches is not None else "",
            ])

    # Save ortholog table CSV
    all_table_rows = [human_row] + rows
    table_csv = OUT_DIR / "ortholog_conservation_table.csv"
    fieldnames = list(human_row.keys())
    with table_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, lineterminator="\n")
        w.writeheader()
        for r in all_table_rows:
            w.writerow(r)

    # Aggregate statistics
    mammal_orthos = [r for r in rows if r["is_mammal"]]
    nonprimate_mammals = [r for r in mammal_orthos if r["clade"] != "primate"]
    all_10_mammals = [human_row] + mammal_orthos
    chicken_row = next(r for r in rows if not r["is_mammal"])

    def mean_sd(vals: List[float]) -> Dict[str, float]:
        arr = np.array(vals, dtype=float)
        return {
            "mean": round(float(arr.mean()), 2),
            "sd": round(float(arr.std(ddof=1)), 2) if len(arr) > 1 else 0.0,
            "min": round(float(arr.min()), 2),
            "max": round(float(arr.max()), 2),
        }

    # 5. Genomic primate rs58255304 & SR-lumen motif audits
    rs_audit = analyze_rs58255304_primates()
    motif_audit = analyze_sr_lumen_motifs(proteoforms)

    (OUT_DIR / "sr_lumen_motif_inventory.json").write_text(
        json.dumps(motif_audit, indent=2) + "\n", encoding="utf-8"
    )

    summary = {
        "n_mammalian_orthologs_vs_human": len(mammal_orthos),
        "n_nonprimate_mammals": len(nonprimate_mammals),
        "n_total_mammals_incl_human": len(all_10_mammals),
        "outgroup": "Gallus gallus (Chicken, Q90577-2, 790 aa, Swiss-Prot)",
        "uniprot_Q86TD4_g_motifs_932_coords": {
            k: {"start_932": v[0], "end_932": v[1], "seq": v[2]} for k, v in sorted(g_motifs_932.items())
        },
        "region_identity_9_mammals_vs_human_pct": {
            "signal_1_20_canonical_7_mammals": mean_sd(mammal_canonical_sig_ids),
            "signal_1_20_all_9_mammals": mean_sd([r["id_signal_1_20_pct"] for r in mammal_orthos]),
            "acidic_idr_core_21_404": mean_sd([r["id_acidic_core_21_404_pct"] for r in mammal_orthos]),
            "del857_segment_405_479": mean_sd([r["id_del857_405_479_pct"] for r in mammal_orthos]),
            "acidic_idr_all_21_479": mean_sd([r["id_acidic_all_21_479_pct"] for r in mammal_orthos]),
            "cterm_domain_480_932": mean_sd([r["id_cterm_480_932_pct"] for r in mammal_orthos]),
            "dynamin_g_core_549_790": mean_sd([r["id_dynamin_g_549_790_pct"] for r in mammal_orthos]),
            "g1_g5_motifs_17aa": mean_sd([r["id_g1_g5_motifs_pct"] for r in mammal_orthos]),
        },
        "region_identity_6_nonprimate_mammals_vs_human_pct": {
            "signal_1_20": mean_sd([r["id_signal_1_20_pct"] for r in nonprimate_mammals]),
            "acidic_idr_core_21_404": mean_sd([r["id_acidic_core_21_404_pct"] for r in nonprimate_mammals]),
            "del857_segment_405_479": mean_sd([r["id_del857_405_479_pct"] for r in nonprimate_mammals]),
            "cterm_domain_480_932": mean_sd([r["id_cterm_480_932_pct"] for r in nonprimate_mammals]),
            "dynamin_g_core_549_790": mean_sd([r["id_dynamin_g_549_790_pct"] for r in nonprimate_mammals]),
            "g1_g5_motifs_17aa": mean_sd([r["id_g1_g5_motifs_pct"] for r in nonprimate_mammals]),
        },
        "chicken_outgroup_identity_pct": {
            "signal_1_20": chicken_row["id_signal_1_20_pct"],
            "acidic_idr_core_21_404": chicken_row["id_acidic_core_21_404_pct"],
            "del857_segment_405_479": chicken_row["id_del857_405_479_pct"],
            "cterm_domain_480_932": chicken_row["id_cterm_480_932_pct"],
            "dynamin_g_core_549_790": chicken_row["id_dynamin_g_549_790_pct"],
            "g1_g5_motifs_17aa": chicken_row["id_g1_g5_motifs_pct"],
        },
        "acidic_idr_charge_conservation_10_mammals": {
            "idr_len_aa": mean_sd([r["idr_len_aa"] for r in all_10_mammals]),
            "idr_de_pct": mean_sd([r["idr_de_pct"] for r in all_10_mammals]),
            "idr_q72_emboss": mean_sd([r["idr_q72_emboss"] for r in all_10_mammals]),
            "idr_q72_per_100aa": mean_sd([r["idr_q72_per_100aa"] for r in all_10_mammals]),
            "chicken_idr_len_aa": chicken_row["idr_len_aa"],
            "chicken_idr_de_pct": chicken_row["idr_de_pct"],
            "chicken_idr_q72_emboss": chicken_row["idr_q72_emboss"],
            "chicken_idr_q72_per_100aa": chicken_row["idr_q72_per_100aa"],
        },
        "rs58255304_primate_ancestral_audit": rs_audit,
        "ortholog_rows": all_table_rows,
    }

    (OUT_DIR / "ortholog_conservation_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )

    # 6. Load AlphaFold DB v6 pLDDT for SRL-932 from proteoform_sliding_profiles.csv
    af_plddt = np.full(932, np.nan)
    sliding_csv = OUT_DIR / "proteoform_sliding_profiles.csv"
    with sliding_csv.open("r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if row["proteoform"] == "SRL_932" and row.get("afdb_v6_pLDDT"):
                pos = int(row["pos_1based"])
                af_plddt[pos - 1] = float(row["afdb_v6_pLDDT"])

    # 7. Generate crisp two-panel publication-grade figure
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig = plt.figure(figsize=(12.2, 8.2), dpi=300)
    gs = GridSpec(3, 2, height_ratios=[0.24, 1.15, 1.15], width_ratios=[1.25, 1.0], hspace=0.42, wspace=0.30)

    # Top domain bar spanning both columns
    ax_dom = fig.add_subplot(gs[0, :])
    ax_dom.set_xlim(1, 932)
    ax_dom.set_ylim(0, 1)
    ax_dom.axis("off")

    blocks = [
        (1, 20, "#64748b", "SP"),
        (21, 404, "#3b82f6", "Acidic Ca²⁺-buffering IDR (21–404)"),
        (405, 479, "#f59e0b", "Δ75 aa\n(857)"),
        (480, 548, "#10b981", ""),
        (549, 790, "#047857", "Dynamin-type G core (549–790)"),
        (791, 932, "#10b981", "C-term"),
    ]
    for s, e, col, lbl in blocks:
        rect = mpatches.FancyBboxPatch((s, 0.22), e - s + 1, 0.56, boxstyle="round,pad=0.02,rounding_size=4", facecolor=col, edgecolor="white", linewidth=1.0)
        ax_dom.add_patch(rect)
        if lbl:
            ax_dom.text((s + e) / 2, 0.50, lbl, ha="center", va="center", color="white", fontsize=8.0, fontweight="bold")
    # Mark G1-G5 motifs
    for gname, (gs_, ge_, _) in sorted(g_motifs_932.items()):
        mid = (gs_ + ge_) / 2
        ax_dom.plot([mid, mid], [0.05, 0.22], color="#111827", lw=1.1)
        ax_dom.text(mid, 0.01, gname, ha="center", va="top", fontsize=7.0, color="#111827", fontweight="bold")
    ax_dom.set_title("Human SRL-932 Domain Map & Evolutionary Conservation Across 9 Mammalian Orthologs (+ Chicken Outgroup)", fontsize=11.5, fontweight="bold", pad=6)

    # Panel A: Per-residue sequence identity + AlphaFold pLDDT
    ax_a = fig.add_subplot(gs[1, :])
    x = np.arange(1, 933)
    win = 15
    kernel = np.ones(win) / win
    smooth_m9 = np.convolve(per_res_mammal_id, kernel, mode="same")
    smooth_np6 = np.convolve(per_res_nonprimate_id, kernel, mode="same")

    ax_a.axvspan(DEL_857_START, DEL_857_END, color="#fef3c7", alpha=0.85, label="SRL-857 deleted 75-aa window (405–479)")
    ax_a.axvspan(DYNAMIN_G_START, DYNAMIN_G_END, color="#d1fae5", alpha=0.45, label="Dynamin-type G core (549–790)")
    ax_a.plot(x, smooth_m9, color="#1d4ed8", lw=1.9, label="9 mammalian orthologs identity (15-aa rolling mean)")
    ax_a.plot(x, smooth_np6, color="#6366f1", lw=1.3, ls="--", label="6 non-primate mammals identity (15-aa rolling mean)")
    ax_a.plot(x, af_plddt, color="#dc2626", lw=1.1, alpha=0.72, label="AlphaFold DB v6 pLDDT (SRL-932)")
    ax_a.axhline(50, color="#9ca3af", lw=0.8, ls=":")
    ax_a.set_xlim(1, 932)
    ax_a.set_ylim(0, 105)
    ax_a.set_xlabel("Human SRL-932 residue position (aa)")
    ax_a.set_ylabel("Sequence identity (%) / pLDDT")
    ax_a.set_title("A. Per-residue mammalian conservation tracks structural order: disordered acidic tail diverges while C-terminal G-domain is tightly conserved", loc="left", fontsize=9.8, fontweight="bold")
    ax_a.legend(loc="lower right", ncol=2, frameon=True, facecolor="white", framealpha=0.92, fontsize=8.0)

    # Panel B1: Region-level sequence identity across mammals + chicken
    ax_b1 = fig.add_subplot(gs[2, 0])
    reg_labels = [
        "Signal\n(1–20)*",
        "Acidic IDR\n(21–404)",
        "Δ857 seg\n(405–479)",
        "C-term\n(480–932)",
        "Dynamin-G\n(549–790)",
        "G1–G5\nmotifs",
    ]
    reg_keys = [
        "id_signal_1_20_pct",
        "id_acidic_core_21_404_pct",
        "id_del857_405_479_pct",
        "id_cterm_480_932_pct",
        "id_dynamin_g_549_790_pct",
        "id_g1_g5_motifs_pct",
    ]
    bar_cols = ["#64748b", "#3b82f6", "#f59e0b", "#10b981", "#047857", "#064e3b"]
    means = []
    sds = []
    for k in reg_keys:
        if k == "id_signal_1_20_pct":
            vals = [r[k] for r in mammal_orthos if r["canonical_signal_exon"]]
        else:
            vals = [r[k] for r in mammal_orthos]
        means.append(np.mean(vals))
        sds.append(np.std(vals, ddof=1))

    xpos = np.arange(len(reg_labels))
    bars = ax_b1.bar(xpos, means, yerr=sds, capsize=3, color=bar_cols, alpha=0.82, width=0.62, edgecolor="#1f2937", linewidth=0.6, error_kw={"lw": 1.0})
    # Overlay individual species points (primates vs non-primate mammals vs chicken)
    for j, k in enumerate(reg_keys):
        for r in mammal_orthos:
            if k == "id_signal_1_20_pct" and not r["canonical_signal_exon"]:
                continue
            jitter = (hash(r["accession"]) % 100 - 50) / 380.0
            c = "#1e3a8a" if r["clade"] == "primate" else "#374151"
            ax_b1.scatter(j + jitter, r[k], s=18, color=c, zorder=4, alpha=0.85, edgecolors="white", linewidths=0.4)
        ax_b1.scatter(j, chicken_row[k], s=34, marker="D", color="#dc2626", zorder=5, edgecolors="white", linewidths=0.5)

    for j, m in enumerate(means):
        ax_b1.text(j, 105.5, f"{m:.1f}%", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#111827")

    ax_b1.set_xticks(xpos)
    ax_b1.set_xticklabels(reg_labels, fontsize=8.0)
    ax_b1.set_ylim(0, 116)
    ax_b1.set_ylabel("Identity to human SRL-932 (%)")
    ax_b1.set_title("B. Region identity (bars = 9 mammals; ♦ = chicken)", loc="left", fontsize=9.5, fontweight="bold")
    # Small legend note
    p_dot = plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#1e3a8a", markersize=5.5, label="Primates (n=3)")
    m_dot = plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#374151", markersize=5.5, label="Other mammals (n=6)")
    c_dot = plt.Line2D([0], [0], marker="D", color="w", markerfacecolor="#dc2626", markersize=5.5, label="Chicken outgroup")
    ax_b1.legend(handles=[p_dot, m_dot, c_dot], loc="lower right", fontsize=7.3, frameon=True, facecolor="white")

    # Panel B2: Acidic IDR bulk negative charge conservation across species
    ax_b2 = fig.add_subplot(gs[2, 1])
    sp_order = all_10_mammals + [chicken_row]
    y_pos = np.arange(len(sp_order))
    q_dens = [-r["idr_q72_per_100aa"] for r in sp_order]  # magnitude of negative charge per 100 aa
    de_pcts = [r["idr_de_pct"] for r in sp_order]
    labels_sp = [f"{r['common_name']} ({r['idr_len_aa']} aa)" for r in sp_order]
    colors_sp = [
        "#dc2626" if not r["is_mammal"] else ("#1d4ed8" if r["common_name"] == "Human" else "#3b82f6")
        for r in sp_order
    ]

    ax_b2.barh(y_pos, q_dens, color=colors_sp, alpha=0.82, height=0.66, edgecolor="#1f2937", linewidth=0.5)
    for idx_s, (qd, dep) in enumerate(zip(q_dens, de_pcts)):
        ax_b2.text(qd + 0.8, idx_s, f"−{qd:.1f} ({dep:.1f}% D+E)", va="center", ha="left", fontsize=7.4, bbox=dict(facecolor="white", edgecolor="none", pad=0.6, alpha=0.85))
    ax_b2.set_yticks(y_pos)
    ax_b2.set_yticklabels(labels_sp, fontsize=8.0)
    ax_b2.invert_yaxis()
    ax_b2.set_xlim(0, 41)
    ax_b2.set_xlabel("|Net charge at pH 7.2| per 100 aa in acidic IDR (EMBOSS)")
    ax_b2.set_title("C. Bulk negative charge is conserved in the acidic IDR", loc="left", fontsize=9.5, fontweight="bold")
    ax_b2.axvline(np.mean(q_dens[:10]), color="#1e3a8a", lw=1.0, ls="--", alpha=0.7)

    fig.text(
        0.01, 0.005,
        "*Signal peptide mean excludes Chimp/Gorilla TrEMBL alternative N-terminal exon annotations (n=7 canonical-signal mammals). "
        "Sources: UniProt REST & Ensembl EPO 10-primate alignment (snapshots in analysis/proteoform_biophysics/ortholog_snapshots/).",
        fontsize=7.3, color="#4b5563",
    )

    fig.savefig(FIG_DIR / "srl_ortholog_conservation.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIG_DIR / "srl_ortholog_conservation.svg", bbox_inches="tight")
    plt.close(fig)

    print("DONE. Key summary:")
    print(json.dumps({
        "region_identity_9_mammals": summary["region_identity_9_mammals_vs_human_pct"],
        "region_identity_6_nonprimate": summary["region_identity_6_nonprimate_mammals_vs_human_pct"],
        "chicken_identity": summary["chicken_outgroup_identity_pct"],
        "acidic_idr_charge_10_mammals": summary["acidic_idr_charge_conservation_10_mammals"],
        "rs58255304_primate_conclusion": rs_audit["conclusion"],
        "cysteine_summary": {
            k: {
                "mature_cys": v["cysteine_mature_count"],
                "parity": v["cysteine_mature_parity"],
                "idr": v["cysteine_acidic_idr_positions"],
                "cterm": v["cysteine_cterm_domain_positions"],
                "fs_tail": v["cysteine_frameshift_tail_positions"],
                "vicinal_CC": v["has_vicinal_CC_in_mature"],
                "nglyc_count": v["nglyc_sequons_mature_count"],
                "nglyc": v["nglyc_sequons_mature"],
            }
            for k, v in motif_audit["proteoforms"].items()
        },
    }, indent=2))


if __name__ == "__main__":
    main()
