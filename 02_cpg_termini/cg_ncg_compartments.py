#!/usr/bin/env python3
"""CG/NCG ratio by genomic compartment: Figure 1C, Figure S1 and Figure S3.

Per CpG, CG counts termini whose fragmentation leaves a 5'-CG end (forward starts at
the C, forward ends just before it, reverse starts just after the G, reverse ends at
the G) and NCG those one base further out (5'-NCG). Each sample's ratio pools all CpGs
of a compartment; its 95% interval comes from resampling CpGs with replacement (2,000
replicates). CpGs in both a CR1 element and a CpG island are left out of those two
compartments; the whole genome keeps every CpG. The two snakeskin libraries are
extractions of one shed: they are shown separately and pooled in Fig S3, pooled in Fig 1C.

Fig 1C: ratios by compartment, down / flight / snakeskin.
Fig S1: CR1 elements vs CpG islands paired within each feather, the per-feather
        difference, and the Hodges-Lehmann estimate with its exact 96.9% interval and
        exact two-sided Wilcoxon signed-rank p (n = 6; smallest attainable p = 0.031).
Fig S3: one row per sample, one marker per compartment.

Input: TSV with columns sample, group (down|flight|snakeskin), compartment
(whole_genome|CR1|CpG_island), fragkon (path from parse_termini.py).

usage: cg_ncg_compartments.py samples.tsv --out-dir results
"""
import argparse
import zlib
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations_with_replacement
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from scipy.stats import wilcoxon

CG = ["forStartC", "forEnd5", "revStart8", "revEndG"]
NCG = ["forStart5", "forEnd4", "revStart9", "revEnd8"]
REGIONS = {"whole_genome": "Whole Genome", "CR1": "CR1 Elements", "CpG_island": "CpG Islands"}
COLOUR = {"down": "#ED7D31", "flight": "#4472C4", "snakeskin": "black"}
LABEL = {"down": "Down", "flight": "Flight", "snakeskin": "Snakeskin"}
MARKER = {"whole_genome": "o", "CR1": "s", "CpG_island": "^"}
N_BOOT = 2000
POOLED = "Snakeskin pooled"


def cpg_counts(path, exclude=()):
    """Per-CpG (cg, ncg) pairs of a fragkon file, as {pair: number of CpGs}."""
    parts = []
    for chunk in pd.read_csv(path, sep="\t", usecols=["CpGID"] + CG + NCG, chunksize=2_000_000):
        if len(exclude):
            chunk = chunk[~chunk["CpGID"].isin(exclude)]
        parts.append(pd.DataFrame({"cg": chunk[CG].sum(axis=1),
                                   "ncg": chunk[NCG].sum(axis=1)}).value_counts())
    return pd.concat(parts).groupby(level=["cg", "ncg"]).sum()


def library_counts(files):
    """{compartment: cpg_counts} for one library ({compartment: fragkon path})."""
    ids = [set(pd.read_csv(files[r], sep="\t", usecols=["CpGID"])["CpGID"])
           for r in ("CR1", "CpG_island")]
    both = ids[0] & ids[1]
    return {r: cpg_counts(files[r], both if r != "whole_genome" else ()) for r in REGIONS}


def bootstrap(counts, seed):
    """CG/NCG and its CpG-bootstrap replicates. Drawing N CpGs with replacement is a
    multinomial over the distinct (cg, ncg) pairs, so the bootstrap is exact."""
    pairs = np.array(counts.index.tolist(), dtype=float)
    mult = counts.to_numpy(dtype=np.int64)
    n = mult.sum()
    draws = np.random.default_rng(seed).multinomial(n, mult / n, size=N_BOOT)
    return (pairs[:, 0] @ mult) / (pairs[:, 1] @ mult), (draws @ pairs[:, 0]) / (draws @ pairs[:, 1])


def sample_ratios(sheet, threads):
    """Ratio and interval per sample and compartment, plus CR1 - CpG island per feather."""
    libs = {k: dict(zip(d["compartment"], d["fragkon"]))
            for k, d in sheet.groupby(["group", "sample"], sort=False)}
    with ProcessPoolExecutor(threads) as ex:
        counts = dict(zip(libs, ex.map(library_counts, libs.values())))
    snake = [c for (g, _), c in counts.items() if g == "snakeskin"]
    counts["snakeskin", POOLED] = {r: pd.concat([c[r] for c in snake]).groupby(level=[0, 1]).sum()
                                   for r in REGIONS}
    rows = []
    for (group, sample), by_region in counts.items():
        boots = {}
        for region, c in by_region.items():
            ratio, boot = boots[region] = bootstrap(c, zlib.crc32(f"{sample} {region}".encode()))
            rows.append((group, sample, region, ratio, *np.percentile(boot, [2.5, 97.5]), c.sum()))
        if group != "snakeskin":
            (cr1, b1), (isl, b2) = boots["CR1"], boots["CpG_island"]
            rows.append((group, sample, "CR1_minus_island", cr1 - isl,
                         *np.percentile(b1 - b2, [2.5, 97.5]), np.nan))
    return pd.DataFrame(rows, columns=["group", "sample", "region", "ratio", "lo", "hi", "n_cpg"])


def paired_test(res):
    """Hodges-Lehmann CR1 - CpG island difference over the feathers, its exact signed-rank
    interval (the range of the Walsh averages) and the exact two-sided signed-rank p."""
    d = res.loc[res["region"] == "CR1_minus_island", "ratio"].to_numpy()
    walsh = [(a + b) / 2 for a, b in combinations_with_replacement(d, 2)]
    return np.median(walsh), min(walsh), max(walsh), wilcoxon(d, method="exact").pvalue


def save(fig, stem, **kw):
    for ext in (".png", ".svg"):
        fig.savefig(stem.with_suffix(ext), dpi=300, **kw)
    plt.close(fig)


def figure_1c(res, out):
    """Down, flight and pooled snakeskin slots per compartment."""
    res = res[res["region"].isin(REGIONS) & ((res["group"] != "snakeskin") | (res["sample"] == POOLED))]
    fig, ax = plt.subplots(figsize=(7.2, 7.4))
    width, gap, group_gap = 0.35, 0.10, 0.45
    slot = {}
    x = 1.0
    for region in REGIONS:
        for k, group in enumerate(COLOUR):
            slot[region, group] = x + k * (width + gap)
        x = slot[region, "snakeskin"] + width + group_gap
    for (region, group), sub in res.sort_values("sample").groupby(["region", "group"]):
        xs = slot[region, group] + (np.linspace(-0.10, 0.10, len(sub)) if len(sub) > 1 else np.zeros(1))
        ax.errorbar(xs, sub.ratio, yerr=[sub.ratio - sub.lo, sub.hi - sub.ratio], fmt="none",
                    ecolor=COLOUR[group], elinewidth=1.2, capsize=3, zorder=4)
        ax.scatter(xs, sub.ratio, color=COLOUR[group], s=95, edgecolor="black", linewidth=0.5,
                   zorder=5)
    span = res.hi.max() - res.lo.min()
    ax.axhline(1.0, color="gray", linestyle="--", linewidth=1, alpha=0.7)
    ax.set_xticks([slot[r, "flight"] for r in REGIONS], list(REGIONS.values()), fontsize=14)
    ax.set_ylabel("CG/NCG Ratio", fontsize=14)
    ax.tick_params(axis="y", labelsize=13)
    ax.set_xlim(slot["whole_genome", "down"] - 0.5, slot["CpG_island", "snakeskin"] + 0.5)
    ax.set_ylim(res.lo.min() - 0.08 * span, res.hi.max() + 0.05 * span)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(handles=[Line2D([], [], linestyle="none", marker="o", markersize=11,
                              markerfacecolor=c, markeredgecolor="black", markeredgewidth=0.5,
                              label=LABEL[g]) for g, c in COLOUR.items()],
              loc="upper left", frameon=False, fontsize=14)
    fig.tight_layout()
    save(fig, out)


def figure_s1(res, test, out):
    """A: CR1 and CpG island ratios, one line per bird. B: their difference per bird."""
    feathers = res[res["group"] != "snakeskin"]
    samples = sorted(feathers["sample"].unique())
    sets = {"CR1": "CR1\nelements", "CpG_island": "CpG\nislands"}
    mk = dict(mec="black", mew=0.5, ms=7, capsize=0, elinewidth=1.3)
    fig, (a, b) = plt.subplots(1, 2, figsize=(8.5, 4.8))
    for k, s in enumerate(samples):
        sub = feathers[feathers["sample"] == s].set_index("region").loc[list(sets)]
        col = COLOUR[sub["group"].iloc[0]]
        xs = [i + (k - (len(samples) - 1) / 2) * 0.035 for i in range(len(sets))]
        a.plot(xs, sub.ratio, color=col, lw=1.2, alpha=0.55, zorder=2)
        a.errorbar(xs, sub.ratio, yerr=[sub.ratio - sub.lo, sub.hi - sub.ratio], fmt="o",
                   color=col, zorder=3, **mk)
    y = -1.0
    for r in feathers[feathers["region"] == "CR1"].sort_values("ratio").itertuples():
        y = max(r.ratio, y + 0.055)                       # keep neighbouring labels apart
        a.text(-0.17, y, r.sample, color=COLOUR[r.group], ha="right", va="center", fontsize=9)
    a.axhline(1, color="gray", ls="--", lw=0.9, zorder=1)
    a.set_xticks(range(len(sets)), list(sets.values()), fontsize=11)
    a.set(xlim=(-0.4, 1.3), ylim=(0.8, 2.6), yticks=[1.0, 1.5, 2.0, 2.5])
    a.set_ylabel("CG/NCG ratio", fontsize=11)
    a.legend(handles=[Line2D([], [], marker="o", color=COLOUR[g], mec="black", mew=0.5, ms=7,
                             label=f"{LABEL[g]} feather") for g in ("down", "flight")],
             frameon=False, fontsize=10, loc="upper right")

    d = feathers[feathers["region"] == "CR1_minus_island"].sort_values("sample")
    for k, r in enumerate(d.itertuples()):
        b.errorbar([r.ratio], [len(d) - k], xerr=[[r.ratio - r.lo], [r.hi - r.ratio]], fmt="o",
                   color=COLOUR[r.group], **mk)
    hl, lo, hi, p = test
    b.errorbar([hl], [-0.1], xerr=[[hl - lo], [hi - hl]], fmt="D", color="black", ms=7, lw=1.6)
    b.text((lo + hi) / 2, -0.4, f"{hl:.2f} [{lo:.2f}, {hi:.2f}], P = {p:.3f}",
           ha="center", va="top", fontsize=9)
    b.axhline(0.45, color="#bbbbbb", lw=0.8)
    b.axvline(0, color="gray", ls="--", lw=0.9)
    b.set_yticks(list(range(len(d), 0, -1)) + [-0.1], list(d["sample"]) + ["All birds"], fontsize=10)
    b.tick_params(axis="y", length=0)
    b.set(xlim=(-0.08, 1.75), xticks=[0, 0.5, 1.0, 1.5], ylim=(-1.0, len(d) + 0.5))
    b.set_xlabel("Difference in CG/NCG ratio\n(CR1 elements − CpG islands)", fontsize=11)
    for ax in (a, b):
        ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(w_pad=2.5, rect=(0, 0, 1, 0.95))
    for ax, letter in ((a, "A"), (b, "B")):
        left = ax.get_tightbbox().transformed(fig.transFigure.inverted()).x0
        fig.text(left, 0.985, letter, ha="left", va="top", fontsize=16)
    save(fig, out)


def figure_s3(res, out):
    res = res[res["region"].isin(REGIONS)]
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.linewidth": 0.8, "xtick.major.width": 0.8,
                         "ytick.major.width": 0.8, "savefig.dpi": 300})
    rank = {"down": 0, "flight": 1, "snakeskin": 2}
    rows = sorted({(rank[g], s, g) for g, s in zip(res.group, res["sample"])})
    y_of = {s: len(rows) - 1 - i for i, (_, s, _) in enumerate(rows)}
    fig, ax = plt.subplots(figsize=(8.0, 0.62 * len(rows) + 2.6), layout="constrained")
    for r in res.itertuples():
        y = y_of[r.sample]
        ax.plot([r.lo, r.hi], [y, y], color=COLOUR[r.group], lw=1.2, alpha=0.9, zorder=2,
                solid_capstyle="butt")
        ax.scatter([r.ratio], [y], marker=MARKER[r.region], s=70, color=COLOUR[r.group],
                   edgecolors="white", linewidths=0.6, zorder=3)
    for i in range(1, len(rows)):
        if rows[i][2] != rows[i - 1][2]:
            ax.axhline(len(rows) - 0.5 - i, color="#333333", lw=1.4, zorder=1)
    ax.set_yticks([y_of[s] for _, s, _ in rows], [s for _, s, _ in rows], fontsize=11)
    ax.set_xlabel("CG/NCG ratio", fontsize=13)
    ax.set_ylim(-0.6, len(rows) - 0.4)
    ax.tick_params(labelsize=11)
    ax.grid(axis="x", lw=0.4, color="#e8e8e8")
    ax.set_axisbelow(True)
    ax.set_title("CG/NCG by genomic compartment\nbars = 95% bootstrap interval over CpGs",
                 fontsize=13)
    handles = ([Line2D([], [], marker=MARKER[r], color="#555555", lw=0, markersize=8, label=n)
                for r, n in REGIONS.items()]
               + [Line2D([], [], marker="o", color=COLOUR[g], lw=0, markersize=8,
                         label=f"{LABEL[g]} feather" if g != "snakeskin" else LABEL[g])
                  for g in COLOUR])
    ax.legend(handles=handles, loc="center left", bbox_to_anchor=(1.02, 0.5), frameon=False,
              fontsize=10)
    save(fig, out, bbox_inches="tight")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("samples")
    ap.add_argument("--out-dir", default="results")
    ap.add_argument("--threads", type=int, default=4)
    args = ap.parse_args()
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)

    res = sample_ratios(pd.read_csv(args.samples, sep="\t"), args.threads)
    res.to_csv(out / "cg_ncg_by_compartment.tsv", sep="\t", index=False, float_format="%.6f")
    test = paired_test(res)
    print("CR1 - CpG islands over {} feathers: {:.3f} [{:.3f}, {:.3f}], p = {:.4g}".format(
        (res["region"] == "CR1_minus_island").sum(), *test))
    figure_1c(res, out / "figure_1c_cg_ncg_by_compartment")
    figure_s1(res, test, out / "figure_s1_cr1_vs_islands_paired")
    figure_s3(res, out / "figure_s3_cg_ncg_per_sample")


if __name__ == "__main__":
    main()
