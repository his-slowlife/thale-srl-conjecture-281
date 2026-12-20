#!/usr/bin/env python3
"""Generate the two repository-entry figures from locked sequence/table inputs."""
import argparse
import csv
import hashlib
import json
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "analysis/figures"
RUN_DATE = "2026-12-20"
COLORS = {
    "ink": "#18313B", "teal": "#2F6F73", "light_teal": "#8FB8B5",
    "gold": "#C58B3A", "maroon": "#8D4C5C", "gray": "#78858A",
    "pale": "#EEF4F3", "white": "#FFFFFF",
}


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def configure_font(font_dir):
    matplotlib.rcParams.update({
        "font.family": "serif", "font.size": 11, "text.color": COLORS["ink"],
        "axes.labelcolor": COLORS["ink"], "axes.edgecolor": COLORS["ink"],
        "xtick.color": COLORS["ink"], "ytick.color": COLORS["ink"],
        "svg.fonttype": "none", "svg.hashsalt": "thale-srl-281",
        "figure.facecolor": "white", "axes.facecolor": "white",
    })
    if font_dir:
        for name in ["CormorantGaramond-Regular.ttf", "CormorantGaramond-Bold.ttf"]:
            path = font_dir / name
            if not path.is_file():
                raise FileNotFoundError(path)
            font_manager.fontManager.addfont(path)
        matplotlib.rcParams["font.family"] = "Cormorant Garamond"
        return "Cormorant Garamond (local static 400/700 instances)"
    return "Matplotlib serif fallback; pass --font-dir for Cormorant Garamond"


def wrap_embedded_pngs(path, width=76):
    """Keep base64 payloads valid while avoiding very long SVG lines."""
    text = path.read_text()
    pattern = r'(data:image/png;base64,\n)([^\"]+)'

    def wrapped(match):
        payload = match.group(2)
        return match.group(1) + "\n".join(
            payload[i:i + width] for i in range(0, len(payload), width)
        )

    path.write_text(re.sub(pattern, wrapped, text))


def save(fig, stem, png_dir=None):
    OUT.mkdir(parents=True, exist_ok=True)
    svg = OUT / f"{stem}.svg"
    fig.savefig(svg, format="svg", bbox_inches="tight", metadata={"Date": RUN_DATE})
    wrap_embedded_pngs(svg)
    if png_dir:
        png_dir.mkdir(parents=True, exist_ok=True)
        fig.savefig(png_dir / f"{stem}.png", dpi=220, bbox_inches="tight",
                    metadata={"CreationTime": None})
    plt.close(fig)
    return svg


def proteoform_figure(png_dir=None):
    fig = plt.figure(figsize=(13.5, 9.2))
    grid = fig.add_gridspec(2, 1, height_ratios=[1.05, 1.65], hspace=.34)
    locus = fig.add_subplot(grid[0])
    locus.set_xlim(4206500, 4208300)
    locus.set_ylim(-1.0, 2.3)
    locus.axis("off")
    locus.set_title("SRL long exon and competing donor sites (GRCh38, minus strand)",
                    fontsize=17, fontweight="bold", color=COLORS["ink"], pad=12)
    locus.plot([4206727, 4208104], [0, 0], color=COLORS["teal"], lw=15,
               solid_capstyle="butt")
    locus.text(4207415, .35, "long exon  chr16:4206727–4208104", ha="center",
               fontsize=12, color=COLORS["ink"])
    sites = [
        (4206727, "full-exon donor\n4206727  (−27)", COLORS["teal"], 1.55),
        (4206755, "rs58255304\nNC_000016.10:g.4206759del", COLORS["maroon"], 1.05),
        (4206953, "upstream donor\n4206953  (+199)", COLORS["gold"], 1.55),
    ]
    for x, label, color, y in sites:
        locus.plot([x, x], [-.35, .65], color=color, lw=2)
        locus.scatter([x], [0], s=55, color=color, zorder=4, edgecolor="white", linewidth=.8)
        locus.text(x, y, label, ha="center", va="center", fontsize=11, color=color)
    locus.annotate("DEL: full-exon route", xy=(4206727, -.05), xytext=(4207850, -.72),
                   arrowprops={"arrowstyle": "->", "color": COLORS["teal"], "lw": 1.8},
                   color=COLORS["teal"], fontsize=11, ha="center")
    locus.annotate("INS/reference: upstream bypass route", xy=(4206953, -.05),
                   xytext=(4206600, -.72),
                   arrowprops={"arrowstyle": "->", "color": COLORS["gold"], "lw": 1.8},
                   color=COLORS["gold"], fontsize=11, ha="left")
    locus.annotate("", xy=(4206600, 1.95), xytext=(4208200, 1.95),
                   arrowprops={"arrowstyle": "->", "color": COLORS["gray"], "lw": 1.4})
    locus.text(4207400, 2.08, "transcription 5′→3′ (minus strand)",
               ha="center", fontsize=10, color=COLORS["gray"])

    ax = fig.add_subplot(grid[1])
    products = [
        ("SRL 932 aa", 932, COLORS["teal"], "DEL full-exon long form", [(461, 471), (472, 492)]),
        ("SRL 857 aa", 857, COLORS["gold"], "Upstream-splice long form; matches NP_001422369.1", [(383, 408)]),
        ("SRL 486 aa", 486, COLORS["maroon"], "INS/reference premature-stop reconstruction", [(461, 481)]),
        ("SRL 473 aa", 473, COLORS["gray"], "Canonical short isoform; distinct transcriptional route", [(3, 33)]),
    ]
    y = np.arange(len(products))[::-1]
    for yi, (name, length, color, description, peptides) in zip(y, products):
        ax.barh(yi, length, height=.52, color=color, alpha=.92)
        ax.text(length + 18, yi + .08, name, va="center", fontsize=14,
                fontweight="bold", color=color)
        ax.text(length + 18, yi - .18, description, va="center", fontsize=10.5,
                color=COLORS["ink"])
        for peptide_index, (start, end) in enumerate(peptides):
            ax.plot([start, start], [yi - .34, yi + .34], color=COLORS["ink"], lw=1.4)
            if name == "SRL 932 aa" and peptide_index == 0:
                ax.text(start - 12, yi + .41, f"{start}–{end}", ha="right", fontsize=9,
                        color=COLORS["ink"])
            elif name == "SRL 932 aa":
                ax.text(end + 12, yi + .41, f"{start}–{end}", ha="left", fontsize=9,
                        color=COLORS["ink"])
            else:
                ax.text(start, yi + .41, f"{start}–{end}", ha="center", fontsize=9,
                        color=COLORS["ink"])
    ax.set_xlim(0, 1220)
    ax.set_ylim(-.85, 3.85)
    ax.set_yticks([])
    ax.set_xlabel("Amino-acid position; bars are proportional to reconstructed product length", fontsize=12)
    ax.set_title("Four sequence-locked products and diagnostic peptide positions",
                 fontsize=17, fontweight="bold", color=COLORS["ink"], pad=12)
    ax.spines[["left", "right", "top"]].set_visible(False)
    ax.grid(axis="x", color="#DCE5E4", lw=.8)
    ax.set_axisbelow(True)
    fig.suptitle("SRL rs58255304: splice-route hypothesis and proteoform map",
                 fontsize=23, fontweight="bold", color=COLORS["ink"], y=.995)
    fig.text(.5, .012,
             "Sequence reconstructions and assay targets — not measured expression, abundance, stability, or biological confirmation.",
             ha="center", fontsize=11, color=COLORS["maroon"])
    return save(fig, "srl_locus_proteoforms", png_dir)


def read_power(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def matrix(rows, design):
    effects = ["reduction_20", "reduction_35", "reduction_50"]
    sds = [.10, .15, .20, .25]
    return np.array([[100 * float(next(r for r in rows if r["design"] == design
                                      and r["effect"] == effect
                                      and float(r["sd_grid_value"]) == sd)["rejection_rate"])
                      for sd in sds] for effect in effects])


def power_figure(h1_rows, h3_rows, png_dir=None):
    fig, axes = plt.subplots(2, 2, figsize=(12.8, 9.0), sharex=True, sharey=True)
    cmap = LinearSegmentedColormap.from_list("thale_power", ["#F3E8E7", "#F5F3E9", "#8FB8B5", "#2F6F73"])
    panels = [
        (axes[0, 0], h1_rows, "c3", "H1/H2 · 3 clones · t(8)"),
        (axes[0, 1], h1_rows, "c4", "H1/H2 · 4 clones · t(12)"),
        (axes[1, 0], h3_rows, "c3", "H3 paired · 3 clones · t(8)"),
        (axes[1, 1], h3_rows, "c4", "H3 paired · 4 clones · t(12)"),
    ]
    for ax, rows, design, title in panels:
        values = matrix(rows, design)
        ax.pcolormesh(np.arange(-.5, 4.5), np.arange(-.5, 3.5), values,
                      vmin=0, vmax=100, cmap=cmap)
        ax.set_title(title, fontsize=15, fontweight="bold", color=COLORS["ink"], pad=10)
        ax.set_xticks(range(4), ["0.10", "0.15", "0.20", "0.25"])
        ax.set_yticks(range(3), ["20%", "35%", "50%"])
        for i in range(3):
            for j in range(4):
                value = values[i, j]
                ax.text(j, i, f"{value:.1f}%", ha="center", va="center",
                        fontsize=13, fontweight="bold",
                        color="white" if value >= 60 else COLORS["ink"])
        ax.set_xlabel("SD grid value" if rows is h1_rows else "Response SD grid value", fontsize=11)
        ax.set_ylabel("Reduction", fontsize=11)
        ax.set_xticks(np.arange(-.5, 4, 1), minor=True)
        ax.set_yticks(np.arange(-.5, 3, 1), minor=True)
        ax.grid(which="minor", color="white", linewidth=2)
        ax.tick_params(which="minor", bottom=False, left=False)
    fig.suptitle("Power is a design assumption to calibrate — not a fixed promise",
                 fontsize=22, fontweight="bold", color=COLORS["ink"], y=.995)
    fig.text(.5, .02,
             "64 scenarios; 20,000 simulations per scenario. Exploratory normal-component planning; not final-layout calibration or empirical variance.",
             ha="center", fontsize=11, color=COLORS["maroon"])
    fig.subplots_adjust(hspace=.34, wspace=.20, top=.88, bottom=.10)
    return save(fig, "power_sensitivity_v3_heatmap", png_dir)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--font-dir", type=Path)
    parser.add_argument("--png-dir", type=Path, help="Optional QA-only PNG output; SVGs are the repository artifacts")
    args = parser.parse_args()
    font_description = configure_font(args.font_dir)
    h1_path = ROOT / "analysis/power_sensitivity_v3/h1h2_sensitivity.csv"
    h3_path = ROOT / "analysis/power_sensitivity_v3/h3_paired_sensitivity.csv"
    outputs = [
        proteoform_figure(args.png_dir),
        power_figure(read_power(h1_path), read_power(h3_path), args.png_dir),
    ]
    provenance = {
        "status": "generated_scientific_display_assets_no_new_results",
        "run_date": RUN_DATE,
        "font": font_description,
        "code_sha256": sha256(Path(__file__)),
        "source_sha256": {
            "analysis/diagnostic_peptides.tsv": sha256(ROOT / "analysis/diagnostic_peptides.tsv"),
            "analysis/power_sensitivity_v3/h1h2_sensitivity.csv": sha256(h1_path),
            "analysis/power_sensitivity_v3/h3_paired_sensitivity.csv": sha256(h3_path),
        },
        "output_sha256": {f"analysis/figures/{p.name}": sha256(p) for p in outputs},
        "interpretation_limit": "Display assets only; sequence maps are not expression measurements and power is not final-layout calibration.",
    }
    (OUT / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    print("Generated:")
    for output in outputs:
        print(output)


if __name__ == "__main__":
    main()
