#!/usr/bin/env python3
"""Figure S4: TSS coverage in each feather, and promoter coverage vs follicle expression.

Genes, septiles, TSSs and depth are those of Figure 2B (septiles.py), for +/-5 kb and
one feather at a time.
  A: depth in the highest and lowest septiles over the mean depth 4-5 kb either side of
     the TSS (51-bp running mean).
  B: the same ratio at the coverage peak (the 100 bp centred on the maximum of the
     highest septile, all feathers summed) for every septile.
  C: promoter fragment midpoints summed over the six feathers vs mean follicle FPKM,
     as percentiles (both from 04_gsea/gsea.py).

usage: tss_enrichment.py --gtf Gallus_gallus.GRCg6a.104.gtf \\
           --fpkm GSE146956_expression_all_genes.fpkm.txt --bams SCS_*.rmdup.bam \\
           --gsea-dir ../04_gsea/gsea_out --out-dir .
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from septiles import COLOURS, N_BINS, load_genes, septiles, tss_depth

HALF, FLANK, CHUNKS = 5000, 1000, 8


def smooth(profile):
    return profile.rolling(51, center=True).mean()


def bird_profiles(bams, genes, threads):
    """Mean depth by position, for each (bird, septile)."""
    parts = np.array_split(np.arange(len(genes)), CHUNKS)
    jobs = [(bam, genes.iloc[p]) for bam in bams for p in parts]
    with ProcessPoolExecutor(threads) as ex:
        depth = list(ex.map(tss_depth, *zip(*jobs), [HALF] * len(jobs)))
    out = {}
    for i, bam in enumerate(bams):
        d = np.vstack(depth[i * CHUNKS:(i + 1) * CHUNKS])
        ok = ~np.isnan(d[:, 0])
        for q in range(1, N_BINS + 1):
            out[Path(bam).name.split(".")[0].removeprefix("SCS_"), q] = d[ok & (genes["septile"] == q)].mean(axis=0)
    return pd.DataFrame(out, index=pd.RangeIndex(-HALF, HALF, name="pos"))


def plot(prof, flank, enrich, genes, out):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.titlesize": 12,
                         "axes.labelsize": 11, "axes.spines.top": False, "axes.spines.right": False})
    birds = list(enrich.index)
    fig = plt.figure(figsize=(13, 9.4), layout="constrained")
    top, bottom = fig.subfigures(2, 1, height_ratios=[1.15, 1])
    axes = top.subplots(2, 3, sharex=True, sharey=True)
    for ax, s in zip(axes.flat, birds):
        for q, name in ((N_BINS, "highest"), (1, "lowest")):
            ax.plot(prof.index, smooth(prof[s, q]) / flank[s, q], color=COLOURS[q - 1], lw=1.6,
                    label=f"S{q} ({name} expression)")
        ax.axhline(1, color="#888888", lw=0.8, ls="--")
        ax.set(title=s, xlim=(-HALF, HALF))
        ax.text(0.98, 0.95, f"Peak ÷ flank\nS{N_BINS} {enrich.at[s, N_BINS]:.2f}\nS1 {enrich.at[s, 1]:.2f}",
                transform=ax.transAxes, ha="right", va="top")
    axes[0, 0].legend(frameon=False, fontsize=9, loc="upper left", handlelength=1.2)
    for ax in axes[:, 0]:
        ax.set_ylabel("Depth ÷ distal flank")
    for ax in axes[1]:
        ax.set_xlabel("Position relative to TSS (bp)")

    b, c = bottom.subplots(1, 2)
    for i, s in enumerate(birds):
        b.plot(enrich.columns, enrich.loc[s], marker="os^"[i % 3], ms=6, lw=1.3, label=s,
               color="#ED7D31" if s.startswith("DF") else "#4472C4")
    b.axhline(1, color="#888888", lw=0.8, ls="--")
    b.legend(frameon=False, ncol=2)
    b.set(xlabel="Expression septile", ylabel="Peak ÷ distal flank", ylim=(0.7, 4.2))
    b.set_xticks(enrich.columns, [f"S{q}" for q in enrich.columns])
    hexes = c.hexbin(genes["fpkm"].rank(pct=True) * 100, genes["midpoints"].rank(pct=True) * 100,
                     gridsize=32, cmap="Greys", linewidths=0.1)
    c.set(xlabel="Follicle FPKM (percentile)", ylabel="Promoter midpoint count (percentile)",
          xlim=(0, 100), ylim=(0, 100),
          title=f"All six birds pooled, {len(genes):,} genes\nSpearman ρ = "
                f"{spearmanr(genes['fpkm'], genes['midpoints']).statistic:.2f}")
    bottom.colorbar(hexes, ax=c, label="Genes")
    for f, x, letter in ((top, 0.003, "A"), (bottom, 0.003, "B"), (bottom, 0.5, "C")):
        f.text(x, 0.995, letter, fontsize=16, va="top")
    for ext in (".png", ".svg"):
        fig.savefig(out.with_suffix(ext), dpi=300)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--gtf", required=True)
    p.add_argument("--fpkm", required=True)
    p.add_argument("--bams", nargs="+", required=True)
    p.add_argument("--gsea-dir", required=True, type=Path)
    p.add_argument("--out-dir", default=".", type=Path)
    p.add_argument("--threads", type=int, default=6)
    args = p.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    genes, sex = load_genes(args.gtf)
    septile = {g: i for i, s in enumerate(septiles(args.fpkm, sex), 1) for g in s.index}
    genes = genes[genes["gene"].isin(septile)].sort_values(["chrom", "tss"])
    genes = genes.assign(septile=genes["gene"].map(septile)).reset_index(drop=True)
    prof = bird_profiles(sorted(args.bams), genes, args.threads)

    pooled = prof.T.groupby(level=1).sum().T[N_BINS]
    peak = int(smooth(pooled).loc[-1000:999].idxmax())
    flank = (prof.loc[:-HALF + FLANK - 1].mean() + prof.loc[HALF - FLANK:].mean()) / 2
    enrich = (prof.loc[peak - 50:peak + 49].mean() / flank).unstack()
    print(f"peak at {peak:+d} bp\n{enrich.round(2).to_string()}")
    enrich.to_csv(args.out_dir / "tss_peak_over_flank.tsv", sep="\t", float_format="%.4f")

    counts = pd.read_csv(args.gsea_dir / "promoter_counts.tsv", sep="\t", index_col="gene").sum(axis=1)
    fpkm = pd.read_csv(args.gsea_dir / "ranking_fpkm.tsv", sep="\t", index_col="gene")["score"]
    both = pd.DataFrame({"midpoints": counts, "fpkm": fpkm}).dropna()
    plot(prof, flank, enrich, both, args.out_dir / "figure_s4")


if __name__ == "__main__":
    main()
