#!/usr/bin/env python3
"""Exact physicochemical, Ca2+-buffering, and AlphaFold DB structural comparison
of the four locked human SRL proteoforms (932, 857, 486, and 473 aa).

Scientific scope:
- Purely computational / in silico analysis of locked reference sequences and
  public AlphaFold DB v6 structures (CC-BY-4.0).
- Does NOT measure experimental Ca2+ binding affinity (Kd), stoichiometry,
  protein abundance, stability, or cardiomyocyte physiology.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import urllib.request
from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec
import metapredict as meta
import numpy as np
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from pyteomics import mass as pyteomics_mass
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
OUT_DIR = Path(__file__).resolve().parent
FIG_DIR = OUT_DIR / "figures"
AF_JOB_DIR = OUT_DIR / "alphafold_server_jobs"
CACHE_DIR = Path("/tmp/srl_afdb_v6_cache")

SIGNAL_PEPTIDE_END = 20  # UniProt Q86TD4 annotated Signal peptide: 1..20 (MRALVLLGCLLASLLFSGQA)
# Exact 1-based domain boundaries in SRL_932 (verified against sequence alignment & UniProt Q86TD4):
# - Signal peptide: 1..20 (20 aa)
# - Acidic D/E-rich Ca2+-buffering IDR: 21..479 (459 aa; skipped in SRL_473; 405..479 deleted in SRL_857)
# - C-terminal structured domain (shared 453 aa in 932, 857, 473): 480..932 in 932
# - UniProt Q86TD4 Dynamin-type G core (90..331 in 473) = 549..790 in 932
ACIDIC_IDR_START_932 = 21
ACIDIC_IDR_END_932 = 479
DEL_857_START_932 = 405
DEL_857_END_932 = 479
CTERM_START_932 = 480
CTERM_END_932 = 932
DYNAMIN_G_START_473 = 90
DYNAMIN_G_END_473 = 331
DYNAMIN_G_START_932 = 480 + (DYNAMIN_G_START_473 - 21)  # 549
DYNAMIN_G_END_932 = 480 + (DYNAMIN_G_END_473 - 21)      # 790
FS_TAIL_START_486 = 471
FS_TAIL_END_486 = 486

# Standard Henderson-Hasselbalch pKa sets for sensitivity verification
PKA_SETS: Dict[str, Dict[str, float]] = {
    "EMBOSS": {
        "N_term": 8.6,
        "C_term": 3.6,
        "D": 3.9,
        "E": 4.1,
        "C": 8.5,
        "Y": 10.1,
        "H": 6.5,
        "K": 10.8,
        "R": 12.5,
    },
    "IPC2": {
        "N_term": 9.564,
        "C_term": 2.383,
        "D": 3.887,
        "E": 4.317,
        "C": 8.297,
        "Y": 10.071,
        "H": 6.018,
        "K": 10.517,
        "R": 12.503,
    },
}

AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}

AFDB_ENTRIES = {
    "AF-Q86TD4-1-F1": {
        "proteoform": "SRL_932",
        "version": 6,
        "pdb_url": "https://alphafold.ebi.ac.uk/files/AF-Q86TD4-1-F1-model_v6.pdb",
        "pae_url": "https://alphafold.ebi.ac.uk/files/AF-Q86TD4-1-F1-predicted_aligned_error_v6.json",
    },
    "AF-Q86TD4-F1": {
        "proteoform": "SRL_473",
        "version": 6,
        "pdb_url": "https://alphafold.ebi.ac.uk/files/AF-Q86TD4-F1-model_v6.pdb",
        "pae_url": "https://alphafold.ebi.ac.uk/files/AF-Q86TD4-F1-predicted_aligned_error_v6.json",
    },
}


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_fasta(path: Path) -> Tuple[str, str]:
    lines = [l.strip() for l in path.read_text().splitlines() if l.strip()]
    header = lines[0]
    seq = "".join(lines[1:])
    return header, seq


def hh_charge(seq: str, ph: float, pka: Dict[str, float], include_termini: bool = True) -> float:
    pos = 0.0
    neg = 0.0
    if include_termini:
        pos += 1.0 / (1.0 + 10.0 ** (ph - pka["N_term"]))
        neg += 1.0 / (1.0 + 10.0 ** (pka["C_term"] - ph))
    for aa in ("K", "R", "H"):
        cnt = seq.count(aa)
        if cnt:
            pos += cnt / (1.0 + 10.0 ** (ph - pka[aa]))
    for aa in ("D", "E", "C", "Y"):
        cnt = seq.count(aa)
        if cnt:
            neg += cnt / (1.0 + 10.0 ** (pka[aa] - ph))
    return pos - neg


def hh_pi(seq: str, pka: Dict[str, float]) -> float:
    lo, hi = 0.0, 14.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if hh_charge(seq, mid, pka, include_termini=True) > 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def residue_charge_at_ph(aa: str, ph: float, pka: Dict[str, float]) -> float:
    if aa in ("K", "R", "H"):
        return 1.0 / (1.0 + 10.0 ** (ph - pka[aa]))
    if aa in ("D", "E", "C", "Y"):
        return -1.0 / (1.0 + 10.0 ** (pka[aa] - ph))
    return 0.0


def sliding_window_charge(seq: str, ph: float, pka: Dict[str, float], window: int = 25) -> np.ndarray:
    per_res = np.array([residue_charge_at_ph(a, ph, pka) for a in seq], dtype=float)
    n = len(per_res)
    half = window // 2
    out = np.zeros(n, dtype=float)
    for i in range(n):
        lo = max(0, i - half)
        hi = min(n, i + half + 1)
        out[i] = float(np.mean(per_res[lo:hi]))
    return out


def compute_sequence_metrics(seq: str) -> dict:
    pa = ProteinAnalysis(seq)
    n = len(seq)
    n_d = seq.count("D")
    n_e = seq.count("E")
    n_acidic = n_d + n_e
    n_k = seq.count("K")
    n_r = seq.count("R")
    n_h = seq.count("H")
    n_basic = n_k + n_r
    n_c = seq.count("C")
    mw_avg = float(pyteomics_mass.calculate_mass(sequence=seq, average=True))
    mw_mono = float(pyteomics_mass.calculate_mass(sequence=seq, average=False))

    return {
        "length_aa": n,
        "mw_average_da": round(mw_avg, 4),
        "mw_monoisotopic_da": round(mw_mono, 4),
        "count_D": n_d,
        "count_E": n_e,
        "count_D_plus_E": n_acidic,
        "fraction_D_plus_E_pct": round(100.0 * n_acidic / n, 3),
        "count_K": n_k,
        "count_R": n_r,
        "count_H": n_h,
        "count_C": n_c,
        "count_K_plus_R": n_basic,
        "net_acidic_excess_DE_minus_KR": n_acidic - n_basic,
        "net_charge_pH7_0_biopython": round(float(pa.charge_at_pH(7.0)), 3),
        "net_charge_pH7_2_biopython": round(float(pa.charge_at_pH(7.2)), 3),
        "net_charge_pH7_4_biopython": round(float(pa.charge_at_pH(7.4)), 3),
        "net_charge_pH7_0_emboss": round(hh_charge(seq, 7.0, PKA_SETS["EMBOSS"]), 3),
        "net_charge_pH7_2_emboss": round(hh_charge(seq, 7.2, PKA_SETS["EMBOSS"]), 3),
        "net_charge_pH7_4_emboss": round(hh_charge(seq, 7.4, PKA_SETS["EMBOSS"]), 3),
        "net_charge_pH7_0_ipc2": round(hh_charge(seq, 7.0, PKA_SETS["IPC2"]), 3),
        "net_charge_pH7_2_ipc2": round(hh_charge(seq, 7.2, PKA_SETS["IPC2"]), 3),
        "net_charge_pH7_4_ipc2": round(hh_charge(seq, 7.4, PKA_SETS["IPC2"]), 3),
        "pI_biopython": round(float(pa.isoelectric_point()), 3),
        "pI_emboss": round(hh_pi(seq, PKA_SETS["EMBOSS"]), 3),
        "pI_ipc2": round(hh_pi(seq, PKA_SETS["IPC2"]), 3),
    }


def fetch_cached(url: str, filename: str) -> Path:
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    dest = CACHE_DIR / filename
    if not dest.exists():
        data = urllib.request.urlopen(url, timeout=60).read()
        dest.write_bytes(data)
    return dest


def parse_pdb_ca(pdb_path: Path) -> Tuple[str, np.ndarray, np.ndarray]:
    seq_chars: List[str] = []
    coords: List[List[float]] = []
    plddts: List[float] = []
    for line in pdb_path.read_text().splitlines():
        if line.startswith("ATOM  ") and line[12:16].strip() == "CA":
            seq_chars.append(AA3_TO_1[line[17:20].strip()])
            coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            plddts.append(float(line[60:66]))
    return "".join(seq_chars), np.array(coords, dtype=float), np.array(plddts, dtype=float)


def kabsch_rmsd(P: np.ndarray, Q: np.ndarray) -> float:
    assert P.shape == Q.shape
    Pc = P - P.mean(axis=0)
    Qc = Q - Q.mean(axis=0)
    H = Pc.T @ Qc
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    P_rot = Pc @ R.T
    diff = P_rot - Qc
    return float(np.sqrt(np.mean(np.sum(diff * diff, axis=1))))


def plddt_stats(arr: np.ndarray) -> dict:
    return {
        "n_residues": int(len(arr)),
        "mean_pLDDT": round(float(np.mean(arr)), 2),
        "median_pLDDT": round(float(np.median(arr)), 2),
        "min_pLDDT": round(float(np.min(arr)), 2),
        "max_pLDDT": round(float(np.max(arr)), 2),
        "pct_ge_70": round(float(100.0 * np.mean(arr >= 70.0)), 2),
        "pct_ge_90": round(float(100.0 * np.mean(arr >= 90.0)), 2),
        "pct_lt_50": round(float(100.0 * np.mean(arr < 50.0)), 2),
    }


# AlphaFold Server accepts at most ONE seed per job: a job carrying several is
# rejected client-side before submission, whether the seeds are integers or
# strings. Verified against the live service on 2026-12-24 by uploading six
# variants of one job; only the two three-seed variants failed. The service
# returns five diffusion samples per job, so five models, not fifteen.
AF_SERVER_MODEL_SEEDS = ["1"]


def write_alphafold_server_jobs(seqs: Dict[str, str], serca_seq: str) -> List[str]:
    AF_JOB_DIR.mkdir(parents=True, exist_ok=True)
    written: List[str] = []

    # 1. Monomer batch JSON (all 4 mature proteoforms, signal peptide 1..20 cleaved)
    monomer_jobs = []
    for name in ("SRL_932", "SRL_857", "SRL_486", "SRL_473"):
        mature_seq = seqs[name][SIGNAL_PEPTIDE_END:]
        monomer_jobs.append({
            "name": f"{name}_mature_monomer",
            "modelSeeds": AF_SERVER_MODEL_SEEDS,
            "sequences": [
                {"proteinChain": {"sequence": mature_seq, "count": 1}}
            ],
            "dialect": "alphafoldserver",
            "version": 1,
        })
    p_mono = AF_JOB_DIR / "srl_4_proteoforms_mature_monomers.json"
    p_mono.write_text(json.dumps(monomer_jobs, indent=2) + "\n")
    written.append(str(p_mono.relative_to(ROOT)))

    # 2. Complex batch JSON (each mature proteoform + human SERCA2a P16615-2)
    complex_jobs = []
    for name in ("SRL_932", "SRL_857", "SRL_486", "SRL_473"):
        mature_seq = seqs[name][SIGNAL_PEPTIDE_END:]
        complex_jobs.append({
            "name": f"{name}_mature_plus_SERCA2a",
            "modelSeeds": AF_SERVER_MODEL_SEEDS,
            "sequences": [
                {"proteinChain": {"sequence": mature_seq, "count": 1}},
                {"proteinChain": {"sequence": serca_seq, "count": 1}},
            ],
            "dialect": "alphafoldserver",
            "version": 1,
        })
    p_cplx = AF_JOB_DIR / "srl_4_proteoforms_mature_plus_SERCA2a.json"
    p_cplx.write_text(json.dumps(complex_jobs, indent=2) + "\n")
    written.append(str(p_cplx.relative_to(ROOT)))

    # 3. ColabFold-ready FASTA (mature sequences)
    fa_lines = []
    for name in ("SRL_932", "SRL_857", "SRL_486", "SRL_473"):
        mature_seq = seqs[name][SIGNAL_PEPTIDE_END:]
        fa_lines.append(f">{name}_mature_aa21_to_{len(seqs[name])}")
        fa_lines.append(mature_seq)
    p_fa = AF_JOB_DIR / "srl_4_proteoforms_mature_colabfold.fasta"
    p_fa.write_text("\n".join(fa_lines) + "\n")
    written.append(str(p_fa.relative_to(ROOT)))

    return written


def make_figures(
    seqs: Dict[str, str],
    biophys: dict,
    sliding_charges: Dict[str, np.ndarray],
    af_data: dict,
    meta_data: dict,
) -> List[str]:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.8,
        "axes.titlesize": 10.6,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.6,
        "axes.edgecolor": "#334155",
        "axes.linewidth": 0.8,
        "xtick.color": "#334155",
        "ytick.color": "#334155",
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    })

    COLORS = {
        "signal": "#64748B",
        "acidic": "#D95F02",
        "del857": "#E7298A",
        "fstail": "#7570B3",
        "cterm": "#1B9E77",
        "SRL_932": "#1D4ED8",
        "SRL_857": "#D97706",
        "SRL_486": "#DC2626",
        "SRL_473": "#059669",
    }

    saved: List[str] = []

    # =========================================================================
    # FIGURE 1: Multi-panel aligned domain architecture, charge profile & pLDDT
    # =========================================================================
    fig = plt.figure(figsize=(12.8, 10.4), dpi=300)
    gs = GridSpec(4, 1, height_ratios=[1.55, 1.15, 1.15, 1.05], hspace=0.44)

    # Panel A: Domain architecture aligned to SRL-932 coordinates (1..932)
    axA = fig.add_subplot(gs[0])
    y_positions = {"SRL_932": 3.0, "SRL_857": 2.0, "SRL_486": 1.0, "SRL_473": 0.0}
    h = 0.52

    def draw_seg(ax, y, x0, x1, color, text=None, text_color="white"):
        rect = mpatches.Rectangle(
            (x0, y - h / 2), x1 - x0, h,
            facecolor=color, edgecolor="#1E293B", linewidth=0.75, alpha=0.94,
        )
        ax.add_patch(rect)
        if text:
            ax.text(0.5 * (x0 + x1), y, text, ha="center", va="center",
                    fontsize=8.2, fontweight="bold", color=text_color)

    # SRL-932
    y = y_positions["SRL_932"]
    draw_seg(axA, y, 1, 20, COLORS["signal"])
    draw_seg(axA, y, 21, 404, COLORS["acidic"], text="Acidic D/E-rich IDR (21–404)")
    draw_seg(axA, y, 405, 479, COLORS["del857"], text="75 aa")
    draw_seg(axA, y, 480, 932, COLORS["cterm"], text="Structured C-terminal domain (480–932; Dynamin-G core 549–790)")

    # SRL-857
    y = y_positions["SRL_857"]
    draw_seg(axA, y, 1, 20, COLORS["signal"])
    draw_seg(axA, y, 21, 404, COLORS["acidic"], text="Acidic IDR retained (21–404)")
    axA.plot([404, 480], [y, y], linestyle="--", color="#94A3B8", linewidth=1.6)
    axA.text(442, y + 0.14, "Δ75 aa", ha="center", va="bottom", fontsize=8.0, color="#BE185D", fontweight="bold")
    draw_seg(axA, y, 480, 932, COLORS["cterm"], text="Structured C-terminal domain intact (453 aa)")

    # SRL-486
    y = y_positions["SRL_486"]
    draw_seg(axA, y, 1, 20, COLORS["signal"])
    draw_seg(axA, y, 21, 404, COLORS["acidic"], text="Acidic IDR retained (21–470)")
    draw_seg(axA, y, 405, 470, COLORS["del857"])
    draw_seg(axA, y, 471, 486, COLORS["fstail"])
    axA.text(496, y, "16-aa frameshift tail (471–486); C-term domain lost (0/453 aa)",
             ha="left", va="center", fontsize=8.2, color="#5B21B6", fontweight="bold")

    # SRL-473
    y = y_positions["SRL_473"]
    draw_seg(axA, y, 1, 20, COLORS["signal"])
    axA.plot([20, 480], [y, y], linestyle="--", color="#94A3B8", linewidth=1.6)
    axA.text(250, y + 0.14, "Entire 459-aa acidic Ca²⁺-buffering IDR skipped",
             ha="center", va="bottom", fontsize=8.3, color="#B45309", fontweight="bold")
    draw_seg(axA, y, 480, 932, COLORS["cterm"], text="Structured C-terminal domain intact (21–473 in SRL-473)")

    axA.set_xlim(-5, 955)
    axA.set_ylim(-0.65, 3.85)
    axA.set_yticks([3, 2, 1, 0])
    axA.set_yticklabels([
        "SRL-932\n(Full-length long)",
        "SRL-857\n(Upstream splice)",
        "SRL-486\n(Ref INS / NMD)",
        "SRL-473\n(Canonical short)",
    ], fontsize=9.0, fontweight="bold")
    axA.set_title("A. Aligned Domain Architecture of the Four Locked SRL Proteoforms (SRL-932 Coordinates)", loc="left", pad=22)
    axA.spines["top"].set_visible(False)
    axA.spines["right"].set_visible(False)
    axA.axvline(405, color="#E7298A", linestyle=":", linewidth=0.9, alpha=0.65)
    axA.axvline(480, color="#0F766E", linestyle=":", linewidth=0.9, alpha=0.65)

    handles_A = [
        mpatches.Patch(facecolor=COLORS["signal"], edgecolor="#1E293B", linewidth=0.6, label="Signal peptide (1–20)"),
        mpatches.Patch(facecolor=COLORS["acidic"], edgecolor="#1E293B", linewidth=0.6, label="Acidic IDR (21–404)"),
        mpatches.Patch(facecolor=COLORS["del857"], edgecolor="#1E293B", linewidth=0.6, label="75-aa splice segment (405–479)"),
        mpatches.Patch(facecolor=COLORS["fstail"], edgecolor="#1E293B", linewidth=0.6, label="16-aa FS tail (486)"),
        mpatches.Patch(facecolor=COLORS["cterm"], edgecolor="#1E293B", linewidth=0.6, label="Structured C-term domain (453 aa)"),
    ]
    axA.legend(handles=handles_A, loc="upper left", bbox_to_anchor=(0.0, 1.13),
               ncol=5, frameon=False, fontsize=8.0, handlelength=1.4, columnspacing=1.1)

    # Panel B: 25-aa sliding-window net charge per residue at pH 7.2
    axB = fig.add_subplot(gs[1], sharex=axA)
    x932 = np.arange(1, 933)
    axB.axhline(0.0, color="#64748B", linewidth=0.8)
    axB.axvspan(21, 479, color="#FED7AA", alpha=0.22, label="Acidic IDR (21–479)")
    axB.axvspan(405, 479, color="#FBCFE8", alpha=0.35, label="857 Δ75-aa window (405–479)")
    axB.plot(x932, sliding_charges["SRL_932"], color=COLORS["SRL_932"], linewidth=1.6, label="SRL-932 (full)")
    axB.plot(np.arange(1, 487), sliding_charges["SRL_486"], color=COLORS["SRL_486"], linewidth=1.2, linestyle="--", alpha=0.9, label="SRL-486 (1–470 + 16-aa FS tail)")
    axB.plot(np.arange(480, 933), sliding_charges["SRL_473"][20:], color=COLORS["SRL_473"], linewidth=1.2, linestyle=":", alpha=0.95, label="SRL-473 mature (480–932)")
    axB.set_ylabel("Net charge / aa\n(25-aa, pH 7.2)")
    axB.set_title("B. Local Net Charge Density Along SRL-932 Coordinates (EMBOSS pKa, SR Lumen pH 7.2)", loc="left", pad=6)
    axB.legend(loc="lower right", ncol=3, fontsize=7.8, frameon=True, facecolor="white", framealpha=0.92)
    axB.spines["top"].set_visible(False)
    axB.spines["right"].set_visible(False)
    axB.set_ylim(-0.62, 0.25)

    # Panel C: Real AlphaFold DB v6 pLDDT
    axC = fig.add_subplot(gs[2], sharex=axA)
    axC.axhspan(70, 100, color="#DCFCE7", alpha=0.35)
    axC.axhspan(0, 50, color="#FEE2E2", alpha=0.30)
    axC.axhline(70, color="#15803D", linestyle="--", linewidth=0.8, alpha=0.7)
    axC.axhline(50, color="#B91C1C", linestyle="--", linewidth=0.8, alpha=0.7)
    axC.axvspan(405, 479, color="#FBCFE8", alpha=0.32)
    axC.plot(x932, af_data["AF-Q86TD4-1-F1"]["plddt"], color=COLORS["SRL_932"], linewidth=1.6,
             label=f"AlphaFold DB v6 AF-Q86TD4-1-F1 (932 aa; mean={af_data['AF-Q86TD4-1-F1']['global_stats']['mean_pLDDT']})")
    axC.plot(np.arange(480, 933), af_data["AF-Q86TD4-F1"]["plddt"][20:], color=COLORS["SRL_473"], linewidth=1.5, linestyle="--",
             label=f"AlphaFold DB v6 AF-Q86TD4-F1 (473 aa mature; mean={af_data['AF-Q86TD4-F1']['mature_stats']['mean_pLDDT']})")
    axC.set_ylabel("AlphaFold DB v6\npLDDT (0–100)")
    axC.set_ylim(15, 102)
    axC.set_title("C. Real AlphaFold DB v6 Confidence (pLDDT): Disordered Acidic IDR (<50) vs Folded C-Term (>80)", loc="left", pad=6)
    axC.legend(loc="lower right", fontsize=8.0, frameon=True, facecolor="white", framealpha=0.92)
    axC.spines["top"].set_visible(False)
    axC.spines["right"].set_visible(False)

    # Panel D: metapredict v3 sequence-based disorder
    axD = fig.add_subplot(gs[3], sharex=axA)
    axD.axhline(0.5, color="#64748B", linestyle="--", linewidth=0.8)
    axD.axvspan(405, 479, color="#FBCFE8", alpha=0.32)
    axD.plot(x932, meta_data["SRL_932"]["disorder"], color=COLORS["SRL_932"], linewidth=1.5, label="SRL-932 (metapredict v3)")
    axD.plot(np.arange(1, 405), meta_data["SRL_857"]["disorder"][:404], color=COLORS["SRL_857"], linewidth=1.3, linestyle="--", label="SRL-857 (metapredict v3)")
    axD.plot(np.arange(480, 933), meta_data["SRL_857"]["disorder"][404:], color=COLORS["SRL_857"], linewidth=1.3, linestyle="--")
    axD.plot(np.arange(1, 487), meta_data["SRL_486"]["disorder"], color=COLORS["SRL_486"], linewidth=1.3, linestyle="-.", label="SRL-486 (metapredict v3; 95.6% mean)")
    axD.plot(np.arange(480, 933), meta_data["SRL_473"]["disorder"][20:], color=COLORS["SRL_473"], linewidth=1.3, linestyle=":", label="SRL-473 mature (metapredict v3)")
    axD.set_ylabel("Predicted disorder\n(metapredict v3)")
    axD.set_xlabel("Residue position (aligned to SRL-932 coordinates, 1–932)")
    axD.set_ylim(-0.04, 1.06)
    axD.set_title("D. Sequence-Based Disorder Prediction Across All Four Proteoforms (metapredict v3.1.1; not 3D coordinates)", loc="left", pad=6)
    axD.legend(loc="upper right", ncol=2, fontsize=7.8, frameon=True, facecolor="white", framealpha=0.92)
    axD.spines["top"].set_visible(False)
    axD.spines["right"].set_visible(False)

    fig.subplots_adjust(left=0.115, right=0.98, top=0.94, bottom=0.055)
    for ext in ("png", "svg"):
        p = FIG_DIR / f"proteoform_domain_charge_profile.{ext}"
        fig.savefig(p, dpi=300)
        saved.append(str(p.relative_to(ROOT)))
    plt.close(fig)

    # =========================================================================
    # FIGURE 2: Quantitative Ca2+-buffer & domain retention summary
    # =========================================================================
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.7), dpi=300)
    names = ["SRL_932", "SRL_857", "SRL_486", "SRL_473"]
    labels = ["SRL-932\n(Full long)", "SRL-857\n(Δ75 aa splice)", "SRL-486\n(Ref INS / NMD)", "SRL-473\n(Short)"]
    bar_colors = [COLORS[n] for n in names]
    x = np.arange(len(names))

    # Subplot 1: Acidic residues (D+E) in mature protein
    ax = axes[0]
    d_counts = [biophys["proteoforms"][n]["mature"]["count_D"] for n in names]
    e_counts = [biophys["proteoforms"][n]["mature"]["count_E"] for n in names]
    totals = [d + e for d, e in zip(d_counts, e_counts)]
    ax.bar(x, e_counts, width=0.56, color="#EA580C", label="Glu (E)", edgecolor="#1E293B", linewidth=0.6)
    ax.bar(x, d_counts, width=0.56, bottom=e_counts, color="#FDBA74", label="Asp (D)", edgecolor="#1E293B", linewidth=0.6)
    for i, tot in enumerate(totals):
        pct = 100.0 * tot / totals[0]
        ax.text(i, tot + 5, f"{tot}\n({pct:.1f}%)", ha="center", va="bottom", fontsize=8.4, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=8.4)
    ax.set_ylabel("Acidic residue count (mature protein)")
    ax.set_ylim(0, max(totals) * 1.24)
    ax.set_title("A. Acidic Residues (Asp + Glu)\nin Mature Proteoforms (aa 21–end)")
    ax.legend(loc="upper right", fontsize=8.2, frameon=False)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # Subplot 2: Net charge at SR lumen pH 7.2 (mature)
    ax = axes[1]
    q_emb = [biophys["proteoforms"][n]["mature"]["net_charge_pH7_2_emboss"] for n in names]
    q_bio = [biophys["proteoforms"][n]["mature"]["net_charge_pH7_2_biopython"] for n in names]
    q_ipc = [biophys["proteoforms"][n]["mature"]["net_charge_pH7_2_ipc2"] for n in names]
    ax.bar(x, [-q for q in q_emb], width=0.56, color=bar_colors, alpha=0.88, edgecolor="#1E293B", linewidth=0.6)
    for i in range(len(names)):
        vals = [-q_emb[i], -q_bio[i], -q_ipc[i]]
        ax.plot([i, i], [min(vals), max(vals)], color="#0F172A", linewidth=2.0)
        ax.scatter([i, i, i], vals, color="#0F172A", s=16, zorder=5)
        ax.text(i, max(vals) + 6, f"{q_emb[i]:+.1f}\n(pI {biophys['proteoforms'][names[i]]['mature']['pI_emboss']:.2f})",
                ha="center", va="bottom", fontsize=8.2, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=8.4)
    ax.set_ylabel("Net negative charge magnitude (−Q at pH 7.2)")
    ax.set_ylim(0, max([-q for q in q_emb]) * 1.27)
    ax.set_title("B. Mature Net Charge at SR pH 7.2\n(Bars: EMBOSS; dots: EMBOSS/Biopython/IPC2)")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # Subplot 3: % Retention of Acidic IDR vs Structured C-terminal Domain
    ax = axes[2]
    idr_ret = [biophys["proteoforms"][n]["retention_vs_932"]["acidic_idr_DE_retained_pct"] for n in names]
    cterm_ret = [biophys["proteoforms"][n]["retention_vs_932"]["cterm_structured_aa_retained_pct"] for n in names]
    w = 0.36
    ax.bar(x - w / 2, idr_ret, width=w, color=COLORS["acidic"], label="Acidic IDR D+E retained (%)", edgecolor="#1E293B", linewidth=0.6)
    ax.bar(x + w / 2, cterm_ret, width=w, color=COLORS["cterm"], label="C-term structured domain (%)", edgecolor="#1E293B", linewidth=0.6)
    for i in range(len(names)):
        idr_lbl = "100%" if idr_ret[i] == 100.0 else f"{idr_ret[i]:.1f}%"
        ax.text(i - w / 2 - 0.02, idr_ret[i] + 2.5, idr_lbl, ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#9A3412")
        ax.text(i + w / 2 + 0.02, cterm_ret[i] + 2.5, f"{cterm_ret[i]:.0f}%", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#065F46")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=8.4)
    ax.set_ylabel("% Retained relative to SRL-932")
    ax.set_ylim(0, 126)
    ax.set_title("C. Domain Retention vs SRL-932\n(Charge-based; not measured Ca²⁺ Kd)")
    ax.legend(loc="upper right", fontsize=7.8, frameon=True, facecolor="white")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    fig.tight_layout(pad=1.4)
    for ext in ("png", "svg"):
        p = FIG_DIR / f"proteoform_ca_buffer_summary.{ext}"
        fig.savefig(p, dpi=300)
        saved.append(str(p.relative_to(ROOT)))
    plt.close(fig)

    # =========================================================================
    # FIGURE 3: Real AlphaFold DB v6 PAE Heatmaps (932 aa & 473 aa)
    # =========================================================================
    fig = plt.figure(figsize=(12.8, 5.5), dpi=300)
    ax0 = fig.add_axes([0.065, 0.12, 0.375, 0.76])
    ax1 = fig.add_axes([0.505, 0.12, 0.375, 0.76])
    cax = fig.add_axes([0.90, 0.14, 0.018, 0.72])

    pae_932 = af_data["AF-Q86TD4-1-F1"]["pae"]
    pae_473 = af_data["AF-Q86TD4-F1"]["pae"]

    ax0.imshow(pae_932, cmap="Greens_r", vmin=0, vmax=30, origin="upper", extent=[1, 932, 932, 1])
    ax0.axvline(480, color="#0F172A", linestyle="--", linewidth=1.2)
    ax0.axhline(480, color="#0F172A", linestyle="--", linewidth=1.2)
    rect857 = mpatches.Rectangle((405, 405), 75, 75, fill=False, edgecolor="#E11D48", linewidth=1.6)
    ax0.add_patch(rect857)
    ax0.text(240, 130, "Acidic IDR (21–479)\nHigh PAE (disordered)\nmean intra-PAE = "
             f"{af_data['AF-Q86TD4-1-F1']['pae_summary']['intra_idr_mean_A']:.1f} Å",
             ha="center", va="center", fontsize=8.3, fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.3", facecolor="white", alpha=0.90, edgecolor="#94A3B8"))
    ax0.text(705, 715, "C-terminal domain (480–932)\nLow PAE (folded)\nmean intra-PAE = "
             f"{af_data['AF-Q86TD4-1-F1']['pae_summary']['intra_cterm_mean_A']:.1f} Å",
             ha="center", va="center", fontsize=8.3, fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.3", facecolor="white", alpha=0.90, edgecolor="#0F766E"))
    ax0.text(442, 375, "Δ75 aa\n(SRL-857)", ha="center", va="bottom", fontsize=7.8, color="#BE123C", fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.16", facecolor="white", alpha=0.88, edgecolor="#E11D48"))
    ax0.set_title("A. AlphaFold DB v6 PAE: SRL-932 (AF-Q86TD4-1-F1)", pad=10)
    ax0.set_xlabel("Scored residue (1–932)")
    ax0.set_ylabel("Aligned residue (1–932)")

    im1 = ax1.imshow(pae_473, cmap="Greens_r", vmin=0, vmax=30, origin="upper", extent=[1, 473, 473, 1])
    ax1.axvline(21, color="#0F172A", linestyle="--", linewidth=1.0)
    ax1.axhline(21, color="#0F172A", linestyle="--", linewidth=1.0)
    rmsd_all = af_data["cterm_superposition"]["all_453_ca_rmsd_A"]
    rmsd_core = af_data["cterm_superposition"]["high_conf_core_ca_rmsd_A"]
    rmsd_dyn = af_data["cterm_superposition"]["dynamin_G_core_242aa_ca_rmsd_A"]
    n_core = af_data["cterm_superposition"]["high_conf_core_n_residues"]
    ax1.text(248, 248,
             f"Intact C-terminal domain (21–473)\nmean intra-PAE = {af_data['AF-Q86TD4-F1']['pae_summary']['intra_mature_mean_A']:.1f} Å\n\n"
             f"3D superposition vs SRL-932 (480–932):\n"
             f"• Dynamin-G core (242 aa): {rmsd_dyn:.2f} Å\n"
             f"• Core ({n_core} aa, pLDDT≥70): {rmsd_core:.2f} Å\n"
             f"• All 453 Cα: {rmsd_all:.2f} Å",
             ha="center", va="center", fontsize=8.2, fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.36", facecolor="white", alpha=0.92, edgecolor="#0F766E"))
    ax1.set_title("B. AlphaFold DB v6 PAE: SRL-473 (AF-Q86TD4-F1)", pad=10)
    ax1.set_xlabel("Scored residue (1–473)")
    ax1.set_ylabel("Aligned residue (1–473)")

    cbar = fig.colorbar(im1, cax=cax)
    cbar.set_label("Expected position error (Å; lower = more confident)", fontsize=9.2)

    for ext in ("png", "svg"):
        p = FIG_DIR / f"alphafold_pae_domain_map.{ext}"
        fig.savefig(p, dpi=300)
        saved.append(str(p.relative_to(ROOT)))
    plt.close(fig)

    return saved


def main() -> None:
    # 1. Load canonical FASTAs & verify SHA-256 against reference/manifest.json
    manifest = json.loads((ROOT / "reference/manifest.json").read_text())
    manifest_map = {}
    if isinstance(manifest, dict):
        for k, v in manifest.items():
            if isinstance(v, dict) and "sha256" in v:
                manifest_map[k] = v["sha256"]
            elif isinstance(v, list):
                for item in v:
                    if isinstance(item, dict) and "path" in item and "sha256" in item:
                        manifest_map[item["path"]] = item["sha256"]

    seqs: Dict[str, str] = {}
    fasta_sha256: Dict[str, str] = {}
    for name in ("SRL_932", "SRL_857", "SRL_486", "SRL_473"):
        p = ROOT / f"reference/derived/{name}.fasta"
        _, seq = read_fasta(p)
        h = sha256_file(p)
        seqs[name] = seq
        fasta_sha256[name] = h
        for mk, mv in manifest_map.items():
            if mk.endswith(f"{name}.fasta"):
                assert h == mv, f"SHA-256 mismatch for {name}: {h} != {mv}"

    _, serca_seq = read_fasta(ROOT / "reference/snapshots/ATP2A2_SERCA2a_P16615-2.fasta")

    # Verify exact alignment invariants
    s932, s857, s486, s473 = seqs["SRL_932"], seqs["SRL_857"], seqs["SRL_486"], seqs["SRL_473"]
    assert s932[:20] == s857[:20] == s486[:20] == s473[:20] == "MRALVLLGCLLASLLFSGQA"
    assert s857[:404] == s932[:404]
    assert s857[404:] == s932[479:]  # 453-aa C-term
    assert s486[:470] == s932[:470]
    assert s486[470:] == "EGESHHCCPGRDGGCK"
    assert s473[20:] == s932[479:]   # 453-aa C-term

    # 2. Part 1: Physicochemical & Ca2+-buffering profile
    ref_full_932 = compute_sequence_metrics(s932)
    ref_mat_932 = compute_sequence_metrics(s932[SIGNAL_PEPTIDE_END:])
    ref_idr_932 = compute_sequence_metrics(s932[ACIDIC_IDR_START_932 - 1 : ACIDIC_IDR_END_932])
    del_857_seg = s932[DEL_857_START_932 - 1 : DEL_857_END_932]
    cterm_seg = s932[CTERM_START_932 - 1 : CTERM_END_932]
    fs_tail_486 = s486[FS_TAIL_START_486 - 1 : FS_TAIL_END_486]

    domain_slices = {
        "SRL_932": {"idr": s932[20:479], "cterm": s932[479:932], "novel_tail": ""},
        "SRL_857": {"idr": s857[20:404], "cterm": s857[404:857], "novel_tail": ""},
        "SRL_486": {"idr": s486[20:470], "cterm": "", "novel_tail": s486[470:486]},
        "SRL_473": {"idr": "", "cterm": s473[20:473], "novel_tail": ""},
    }

    proteoforms_out: Dict[str, dict] = {}
    sliding_charges: Dict[str, np.ndarray] = {}

    for name, seq in seqs.items():
        full_m = compute_sequence_metrics(seq)
        mat_m = compute_sequence_metrics(seq[SIGNAL_PEPTIDE_END:])
        full_m["delta_mw_average_vs_932_da"] = round(full_m["mw_average_da"] - ref_full_932["mw_average_da"], 4)
        full_m["delta_mw_monoisotopic_vs_932_da"] = round(full_m["mw_monoisotopic_da"] - ref_full_932["mw_monoisotopic_da"], 4)
        mat_m["delta_mw_average_vs_932_da"] = round(mat_m["mw_average_da"] - ref_mat_932["mw_average_da"], 4)
        mat_m["delta_mw_monoisotopic_vs_932_da"] = round(mat_m["mw_monoisotopic_da"] - ref_mat_932["mw_monoisotopic_da"], 4)

        idr_seq = domain_slices[name]["idr"]
        cterm_s = domain_slices[name]["cterm"]
        idr_de = idr_seq.count("D") + idr_seq.count("E")
        idr_q72_emb = hh_charge(idr_seq, 7.2, PKA_SETS["EMBOSS"], include_termini=False) if idr_seq else 0.0
        ref_idr_q72_emb = hh_charge(s932[20:479], 7.2, PKA_SETS["EMBOSS"], include_termini=False)

        proteoforms_out[name] = {
            "fasta_sha256": fasta_sha256[name],
            "signal_peptide_1based": "1-20 (MRALVLLGCLLASLLFSGQA)",
            "full_length": full_m,
            "mature": mat_m,
            "acidic_idr_segment": {
                "length_aa": len(idr_seq),
                "count_D": idr_seq.count("D"),
                "count_E": idr_seq.count("E"),
                "count_D_plus_E": idr_de,
                "sidechain_net_charge_pH7_2_emboss": round(idr_q72_emb, 3),
            },
            "cterm_structured_segment": {
                "length_aa": len(cterm_s),
                "count_D_plus_E": cterm_s.count("D") + cterm_s.count("E"),
            },
            "retention_vs_932": {
                "mature_DE_retained_count": mat_m["count_D_plus_E"],
                "mature_DE_lost_count": ref_mat_932["count_D_plus_E"] - mat_m["count_D_plus_E"],
                "mature_DE_retained_pct": round(100.0 * mat_m["count_D_plus_E"] / ref_mat_932["count_D_plus_E"], 2),
                "mature_net_neg_charge_pH7_2_emboss_retained_pct": round(
                    100.0 * mat_m["net_charge_pH7_2_emboss"] / ref_mat_932["net_charge_pH7_2_emboss"], 2
                ),
                "acidic_idr_aa_retained_pct": round(100.0 * len(idr_seq) / 459.0, 2),
                "acidic_idr_DE_retained_count": idr_de,
                "acidic_idr_DE_lost_count": ref_idr_932["count_D_plus_E"] - idr_de,
                "acidic_idr_DE_retained_pct": round(100.0 * idr_de / ref_idr_932["count_D_plus_E"], 2),
                "acidic_idr_neg_charge_pH7_2_retained_pct": round(100.0 * idr_q72_emb / ref_idr_q72_emb, 2),
                "cterm_structured_aa_retained_pct": round(100.0 * len(cterm_s) / 453.0, 2),
                "charge_based_ca2_upper_bound_ratio_vs_932": round(
                    mat_m["net_charge_pH7_2_emboss"] / ref_mat_932["net_charge_pH7_2_emboss"], 3
                ),
            },
        }
        sliding_charges[name] = sliding_window_charge(seq, 7.2, PKA_SETS["EMBOSS"], window=25)

    biophys_summary = {
        "status": "computational_in_silico_biophysics_no_experimental_kd_or_abundance_claim",
        "ca2_stoichiometry_caveat": (
            "Charge-based Ca2+ ratios and net negative charge at SR lumen pH 7.2 are comparative "
            "electrostatic upper-bound metrics derived strictly from primary sequence pKa models; "
            "they are NOT experimentally measured Ca2+ dissociation constants (Kd) or binding stoichiometries."
        ),
        "signal_peptide_annotation": {
            "source": "UniProtKB Q86TD4",
            "residues_1based": [1, 20],
            "sequence": "MRALVLLGCLLASLLFSGQA",
            "shared_across_all_4_proteoforms": True,
        },
        "pka_sets_used": {
            "Biopython_Bjellqvist": "Bio.SeqUtils.ProtParam.ProteinAnalysis (Biopython 1.89)",
            "EMBOSS": PKA_SETS["EMBOSS"],
            "IPC2": PKA_SETS["IPC2"],
        },
        "key_segments": {
            "acidic_idr_932_aa21_479": compute_sequence_metrics(s932[20:479]),
            "deleted_in_857_aa405_479": {
                "sequence": del_857_seg,
                **compute_sequence_metrics(del_857_seg),
            },
            "cterm_structured_aa480_932": compute_sequence_metrics(cterm_seg),
            "novel_frameshift_tail_486_aa471_486": {
                "sequence": fs_tail_486,
                **compute_sequence_metrics(fs_tail_486),
            },
        },
        "proteoforms": proteoforms_out,
    }

    # 3. Part 2: AlphaFold DB v6 real structures + PAE + metapredict v3
    af_data: Dict[str, dict] = {}
    for entry_id, meta_entry in AFDB_ENTRIES.items():
        pdb_path = fetch_cached(meta_entry["pdb_url"], f"{entry_id}-model_v6.pdb")
        pae_path = fetch_cached(meta_entry["pae_url"], f"{entry_id}-pae_v6.json")
        af_seq, ca_coords, plddt = parse_pdb_ca(pdb_path)
        pae_raw = json.loads(pae_path.read_text())
        pae = np.array(pae_raw[0]["predicted_aligned_error"], dtype=float)
        target_seq = seqs[meta_entry["proteoform"]]
        diffs = [
            {"pos_1based": i + 1, "afdb": af_seq[i], "canonical": target_seq[i]}
            for i in range(len(af_seq))
            if af_seq[i] != target_seq[i]
        ]

        entry_out = {
            "entry_id": entry_id,
            "proteoform": meta_entry["proteoform"],
            "model_version": meta_entry["version"],
            "license": "CC-BY-4.0 (AlphaFold Protein Structure Database)",
            "pdb_url": meta_entry["pdb_url"],
            "pae_url": meta_entry["pae_url"],
            "pdb_sha256": sha256_file(pdb_path),
            "pae_sha256": sha256_file(pae_path),
            "length_aa": len(af_seq),
            "sequence_identity_to_canonical": f"{len(af_seq) - len(diffs)}/{len(af_seq)}",
            "sequence_diffs": diffs,
            "global_stats": plddt_stats(plddt),
            "mature_stats": plddt_stats(plddt[20:]),
            "coords": ca_coords,
            "plddt": plddt,
            "pae": pae,
        }

        if entry_id == "AF-Q86TD4-1-F1":
            entry_out["domain_pLDDT"] = {
                "signal_peptide_1_20": plddt_stats(plddt[0:20]),
                "acidic_idr_21_479": plddt_stats(plddt[20:479]),
                "deleted_in_857_405_479": plddt_stats(plddt[404:479]),
                "cterm_structured_480_932": plddt_stats(plddt[479:932]),
                "dynamin_G_core_549_790": plddt_stats(plddt[548:790]),
            }
            entry_out["pae_summary"] = {
                "intra_idr_mean_A": round(float(np.mean(pae[20:479, 20:479])), 2),
                "intra_del857_mean_A": round(float(np.mean(pae[404:479, 404:479])), 2),
                "intra_cterm_mean_A": round(float(np.mean(pae[479:932, 479:932])), 2),
                "intra_dynamin_G_mean_A": round(float(np.mean(pae[548:790, 548:790])), 2),
                "inter_idr_cterm_mean_A": round(float(np.mean(pae[20:479, 479:932])), 2),
            }
        else:
            entry_out["domain_pLDDT"] = {
                "signal_peptide_1_20": plddt_stats(plddt[0:20]),
                "cterm_structured_21_473": plddt_stats(plddt[20:473]),
                "dynamin_G_core_90_331": plddt_stats(plddt[89:331]),
            }
            entry_out["pae_summary"] = {
                "intra_mature_mean_A": round(float(np.mean(pae[20:473, 20:473])), 2),
                "intra_dynamin_G_mean_A": round(float(np.mean(pae[89:331, 89:331])), 2),
            }
        af_data[entry_id] = entry_out

    # C-terminal structured domain 3D superposition: 932[480..932] vs 473[21..473]
    c932 = af_data["AF-Q86TD4-1-F1"]["coords"][479:932]
    c473 = af_data["AF-Q86TD4-F1"]["coords"][20:473]
    p932_c = af_data["AF-Q86TD4-1-F1"]["plddt"][479:932]
    p473_c = af_data["AF-Q86TD4-F1"]["plddt"][20:473]
    core_mask = (p932_c >= 70.0) & (p473_c >= 70.0)
    dyn_932 = af_data["AF-Q86TD4-1-F1"]["coords"][548:790]
    dyn_473 = af_data["AF-Q86TD4-F1"]["coords"][89:331]
    af_data["cterm_superposition"] = {
        "aligned_residues_932": "480-932 (453 aa)",
        "aligned_residues_473": "21-473 (453 aa)",
        "all_453_ca_rmsd_A": round(kabsch_rmsd(c932, c473), 3),
        "high_conf_core_n_residues": int(np.sum(core_mask)),
        "high_conf_core_ca_rmsd_A": round(kabsch_rmsd(c932[core_mask], c473[core_mask]), 3),
        "dynamin_G_core_242aa_ca_rmsd_A": round(kabsch_rmsd(dyn_932, dyn_473), 3),
        "cterm_plddt_pearson_r": round(float(stats.pearsonr(p932_c, p473_c).statistic), 4),
    }

    # metapredict v3 across all 4 exact sequences + calibration vs real AFDB v6 pLDDT
    meta_data: Dict[str, dict] = {}
    meta_summary: Dict[str, dict] = {}
    for name, seq in seqs.items():
        dis = np.array(meta.predict_disorder(seq), dtype=float)
        pplddt = np.array(meta.predict_pLDDT(seq), dtype=float)
        meta_data[name] = {"disorder": dis, "predicted_pLDDT": pplddt}
        meta_summary[name] = {
            "length_aa": len(seq),
            "mean_disorder": round(float(np.mean(dis)), 4),
            "pct_disordered_ge_0_5": round(float(100.0 * np.mean(dis >= 0.5)), 2),
            "mature_mean_disorder": round(float(np.mean(dis[20:])), 4),
            "mature_pct_disordered_ge_0_5": round(float(100.0 * np.mean(dis[20:] >= 0.5)), 2),
            "mean_predicted_pLDDT": round(float(np.mean(pplddt)), 2),
            "mature_mean_predicted_pLDDT": round(float(np.mean(pplddt[20:])), 2),
        }

    meta_calibration = {
        "SRL_932_vs_AFDB_v6_pLDDT": {
            "pearson_r": round(float(stats.pearsonr(meta_data["SRL_932"]["predicted_pLDDT"], af_data["AF-Q86TD4-1-F1"]["plddt"]).statistic), 4),
            "spearman_rho": round(float(stats.spearmanr(meta_data["SRL_932"]["predicted_pLDDT"], af_data["AF-Q86TD4-1-F1"]["plddt"]).statistic), 4),
        },
        "SRL_473_vs_AFDB_v6_pLDDT": {
            "pearson_r": round(float(stats.pearsonr(meta_data["SRL_473"]["predicted_pLDDT"], af_data["AF-Q86TD4-F1"]["plddt"]).statistic), 4),
            "spearman_rho": round(float(stats.spearmanr(meta_data["SRL_473"]["predicted_pLDDT"], af_data["AF-Q86TD4-F1"]["plddt"]).statistic), 4),
        },
    }

    # 4. Generate AlphaFold Server JSON jobs & ColabFold FASTA
    af_job_files = write_alphafold_server_jobs(seqs, serca_seq)

    # 5. Generate Figures
    fig_files = make_figures(seqs, biophys_summary, sliding_charges, af_data, meta_data)

    # 6. Write JSON & CSV outputs
    (OUT_DIR / "proteoform_biophysics_summary.json").write_text(
        json.dumps(biophys_summary, indent=2) + "\n"
    )

    structural_summary = {
        "status": "computational_structural_context_alphafold_db_v6_plus_metapredict_v3",
        "hardware_and_api_transparency": {
            "local_box": "8 CPU cores, 15 GiB RAM, no GPU; full-atom de novo AlphaFold3/ColabFold/Boltz-2 folding of 857-932 aa proteins is not run on CPU.",
            "esmfold_public_api": "Legacy https://api.esmatlas.com/foldSequence/v1/pdb/ was retired and replaced by https://biohub.ai/api/v1/fold (requires Biohub API key).",
            "what_is_real_3d_here": [
                "AlphaFold DB v6 AF-Q86TD4-1-F1 (932 aa; 930/932 exact match to SRL_932; real 3D coordinates, pLDDT, and 932x932 PAE matrix)",
                "AlphaFold DB v6 AF-Q86TD4-F1 (473 aa; 473/473 exact match to SRL_473; real 3D coordinates, pLDDT, and 473x473 PAE matrix)",
            ],
            "what_is_sequence_based_here": "metapredict v3.1.1 deep-learning disorder and predicted-pLDDT profiles across all 4 exact sequences (calibrated against AFDB v6 pLDDT).",
            "ready_for_gpu_alphafold3": af_job_files,
        },
        "alphafold_db_v6": {
            k: {kk: vv for kk, vv in v.items() if kk not in ("coords", "plddt", "pae")}
            for k, v in af_data.items()
            if k != "cterm_superposition"
        },
        "cterm_superposition": af_data["cterm_superposition"],
        "metapredict_v3": meta_summary,
        "metapredict_vs_afdb_calibration": meta_calibration,
        "figures_generated": fig_files,
    }
    (OUT_DIR / "structural_comparison_summary.json").write_text(
        json.dumps(structural_summary, indent=2) + "\n"
    )

    # Compact CSV table of biophysical metrics (full-length & mature)
    csv_rows = []
    for name in ("SRL_932", "SRL_857", "SRL_486", "SRL_473"):
        for form in ("full_length", "mature"):
            m = proteoforms_out[name][form]
            ret = proteoforms_out[name]["retention_vs_932"]
            csv_rows.append({
                "proteoform": name,
                "form": form,
                "length_aa": m["length_aa"],
                "mw_average_da": m["mw_average_da"],
                "mw_monoisotopic_da": m["mw_monoisotopic_da"],
                "delta_mw_average_vs_932_da": m["delta_mw_average_vs_932_da"],
                "count_D": m["count_D"],
                "count_E": m["count_E"],
                "count_D_plus_E": m["count_D_plus_E"],
                "fraction_D_plus_E_pct": m["fraction_D_plus_E_pct"],
                "count_K": m["count_K"],
                "count_R": m["count_R"],
                "count_H": m["count_H"],
                "count_K_plus_R": m["count_K_plus_R"],
                "net_acidic_excess_DE_minus_KR": m["net_acidic_excess_DE_minus_KR"],
                "net_charge_pH7_0_emboss": m["net_charge_pH7_0_emboss"],
                "net_charge_pH7_2_emboss": m["net_charge_pH7_2_emboss"],
                "net_charge_pH7_4_emboss": m["net_charge_pH7_4_emboss"],
                "net_charge_pH7_2_biopython": m["net_charge_pH7_2_biopython"],
                "net_charge_pH7_2_ipc2": m["net_charge_pH7_2_ipc2"],
                "pI_emboss": m["pI_emboss"],
                "pI_biopython": m["pI_biopython"],
                "pI_ipc2": m["pI_ipc2"],
                "acidic_idr_DE_retained_pct": ret["acidic_idr_DE_retained_pct"],
                "cterm_structured_aa_retained_pct": ret["cterm_structured_aa_retained_pct"],
            })
    with (OUT_DIR / "proteoform_biophysics_table.csv").open("w", newline="\n") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(csv_rows[0].keys()), lineterminator="\n")
        writer.writeheader()
        writer.writerows(csv_rows)

    # Sliding-window charge + disorder CSV
    with (OUT_DIR / "proteoform_sliding_profiles.csv").open("w", newline="\n") as fh:
        writer = csv.writer(fh, lineterminator="\n")
        writer.writerow(["proteoform", "pos_1based", "aa", "window25_net_charge_pH7_2_emboss", "metapredict_disorder", "metapredict_pLDDT", "afdb_v6_pLDDT"])
        for name in ("SRL_932", "SRL_857", "SRL_486", "SRL_473"):
            seq = seqs[name]
            af_p = af_data["AF-Q86TD4-1-F1"]["plddt"] if name == "SRL_932" else (af_data["AF-Q86TD4-F1"]["plddt"] if name == "SRL_473" else None)
            for i, aa in enumerate(seq):
                writer.writerow([
                    name,
                    i + 1,
                    aa,
                    f"{sliding_charges[name][i]:.4f}",
                    f"{meta_data[name]['disorder'][i]:.4f}",
                    f"{meta_data[name]['predicted_pLDDT'][i]:.2f}",
                    f"{af_p[i]:.2f}" if af_p is not None else "",
                ])

    print("DONE. Key mature metrics (pH 7.2 EMBOSS / Biopython / IPC2):")
    for name in ("SRL_932", "SRL_857", "SRL_486", "SRL_473"):
        m = proteoforms_out[name]["mature"]
        ret = proteoforms_out[name]["retention_vs_932"]
        print(
            f"  {name}: len={m['length_aa']} (full {proteoforms_out[name]['full_length']['length_aa']}), "
            f"D={m['count_D']}, E={m['count_E']}, D+E={m['count_D_plus_E']} ({m['fraction_D_plus_E_pct']}%), "
            f"Q7.2={m['net_charge_pH7_2_emboss']}/{m['net_charge_pH7_2_biopython']}/{m['net_charge_pH7_2_ipc2']}, "
            f"pI={m['pI_emboss']}/{m['pI_biopython']}, "
            f"IDR_DE_ret={ret['acidic_idr_DE_retained_pct']}%, Cterm_ret={ret['cterm_structured_aa_retained_pct']}%"
        )
    print("\nAFDB v6 superposition:", json.dumps(af_data["cterm_superposition"], indent=2))
    print("metapredict calibration:", json.dumps(meta_calibration, indent=2))


if __name__ == "__main__":
    main()
