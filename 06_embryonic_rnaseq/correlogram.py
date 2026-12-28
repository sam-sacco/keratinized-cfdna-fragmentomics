#!/usr/bin/env python3
"""Figure S7: Spearman correlation of the feather promoter-coverage rankings (down,
flight) with embryonic chicken skin RNA-seq (Liang et al., GEO GSE136224).

Each RNA-seq replicate (GEO coverage bigWigs, galGal4) scores a gene as its coverage
averaged over the union of its RefSeq exons (UCSC galGal4 refGene). Replicates are turned
into percentile ranks and averaged per tissue; genes with no coverage in any replicate of
a tissue are dropped from it. Genes are matched to the feather rankings by symbol and
restricted to those present in both rankings and all five tissues.

95% intervals come from resampling 1-Mb genomic blocks of genes with replacement (2,000
replicates), using the same blocks for both rankings and all tissues; intervals for the E14
filament - E14 leg scale difference in rho use the same replicates.

usage: correlogram.py --refgene refGene.txt.gz --down ranking_down.tsv \
                      --flight ranking_flight.tsv [--bigwigs DIR] [--out-dir .]
"""
import argparse
import gzip
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyBigWig
from scipy.stats import rankdata

HERE = Path(__file__).resolve().parent
BLOCK, N_BOOT, SEED = 1_000_000, 2000, 1
TISSUE = {"E7 dorsal back skin epidermis": "E7 dorsal epidermis",       # plotting order
          "E9 dorsal back skin epidermis": "E9 dorsal epidermis",
          "E14 non-keratinized feather filament": "E14 feather filament",
          "E9 leg scale epidermis": "E9 leg scale epidermis",
          "E14 leg scale skin": "E14 leg scale skin"}


def merged_exons(path):
    """Gene symbol -> (chrom, merged exon intervals); a gene on several contigs keeps the
    contig carrying most of its transcripts."""
    per = defaultdict(lambda: defaultdict(list))
    with gzip.open(path, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            starts = map(int, f[9].rstrip(",").split(","))
            ends = map(int, f[10].rstrip(",").split(","))
            per[f[12]][f[2]].append(list(zip(starts, ends)))
    out = {}
    for gene, by_chrom in per.items():
        chrom = max(by_chrom, key=lambda c: len(by_chrom[c]))
        iv = sorted(x for tx in by_chrom[chrom] for x in tx)
        merged = [list(iv[0])]
        for s, e in iv[1:]:
            if s <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        out[gene] = (chrom, merged)
    return out


def gene_expression(bw_path, genes):
    """Mean coverage over each gene's merged exons."""
    bw = pyBigWig.open(str(bw_path))
    chroms = bw.chroms()
    vals = {}
    for gene, (chrom, exons) in genes.items():
        if chrom not in chroms:
            continue
        tot = cov = 0.0
        for s, e in exons:
            e = min(e, chroms[chrom])
            if e > s:
                cov += (bw.stats(chrom, s, e, type="mean")[0] or 0.0) * (e - s)
                tot += e - s
        if tot:
            vals[gene] = cov / tot
    bw.close()
    return pd.Series(vals)


def tissue_ranks(samples, bigwigs, genes):
    """Gene x tissue: replicate percentile ranks averaged; NaN where no replicate has coverage."""
    reps = defaultdict(list)
    for r in samples.itertuples():
        reps[TISSUE[r.source]].append(gene_expression(bigwigs / r.url.rsplit("/", 1)[1], genes))
    rank = {t: pd.concat([e.rank(pct=True) for e in v], axis=1).mean(axis=1) for t, v in reps.items()}
    covered = {t: pd.concat([e > 0 for e in v], axis=1).fillna(False).any(axis=1) for t, v in reps.items()}
    return pd.DataFrame(rank).where(pd.DataFrame(covered))[list(TISSUE.values())]


def bootstrap(table, block):
    """Bootstrap rho (replicate x feather x tissue), resampling blocks of genes. `table`
    holds the two feather rankings, then the tissues; ranks are redone in each replicate."""
    values, rng = table.to_numpy(), np.random.default_rng(SEED)
    members = [np.flatnonzero(block == b) for b in np.unique(block)]
    out = []
    for _ in range(N_BOOT):
        rows = np.concatenate([members[i] for i in rng.integers(len(members), size=len(members))])
        out.append(np.corrcoef(rankdata(values[rows], axis=0), rowvar=False)[:2, 2:])
    return np.array(out)


def plot(rho, lo, hi, n, out):
    fig, ax = plt.subplots(figsize=(9, 3.3), constrained_layout=True)
    im = ax.imshow(rho, cmap="viridis", vmin=0, vmax=rho.values.max())
    for i, f in enumerate(rho.index):
        best = rho.loc[f].idxmax()
        for j, c in enumerate(rho.columns):
            colour = "black" if rho.iat[i, j] > 0.6 * rho.values.max() else "white"
            ax.text(j, i - 0.08, f"{rho.iat[i, j]:.2f}", ha="center", va="center", fontsize=13,
                    color=colour, fontweight="bold" if c == best else "normal")
            ax.text(j, i + 0.17, f"({lo[i, j]:.2f}–{hi[i, j]:.2f})", ha="center", va="center",
                    fontsize=9.5, color=colour)
    ax.set_xticks(range(rho.shape[1]), [c.replace(" epidermis", "\nepidermis")
                                        .replace(" skin", "\nskin").replace(" filament", "\nfilament")
                                        for c in rho.columns], fontsize=10)
    ax.set_yticks(range(len(rho)), rho.index, fontsize=12)
    ax.set_ylabel("Feather promoter coverage", fontsize=12)
    ax.set_title(f"Spearman ρ (95% CI), feather cfDNA vs reference RNA-seq  (n = {n:,} genes)")
    for s in ax.spines.values():
        s.set_visible(False)
    fig.colorbar(im, ax=ax, shrink=0.9, label="Spearman ρ")
    for ext in (".png", ".svg"):
        fig.savefig(out.with_suffix(ext), dpi=200)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--refgene", required=True, help="UCSC galGal4 refGene.txt.gz")
    p.add_argument("--down", required=True, help="down feather ranking (gene, score)")
    p.add_argument("--flight", required=True, help="flight feather ranking (gene, score)")
    p.add_argument("--samples", default=HERE / "samples.tsv", type=Path)
    p.add_argument("--bigwigs", default=Path("."), type=Path,
                   help="folder holding the bigWigs named in samples.tsv")
    p.add_argument("--out-dir", default=".", type=Path)
    a = p.parse_args()

    samples = pd.read_csv(a.samples, sep="\t", header=None, names=["gsm", "source", "url"])
    exons = merged_exons(a.refgene)
    ref = tissue_ranks(samples, a.bigwigs, exons).dropna()
    feathers = {f: pd.read_csv(path, sep="\t").set_index("gene")["score"]
                for f, path in (("Down", a.down), ("Flight", a.flight))}
    genes = ref.index.intersection(feathers["Down"].index)
    rho = pd.DataFrame({c: {f: ref.loc[genes, c].corr(r.loc[genes], method="spearman")
                            for f, r in feathers.items()} for c in ref.columns})
    a.out_dir.mkdir(parents=True, exist_ok=True)
    rho.to_csv(a.out_dir / "correlogram_feathers_vs_rnaseq.tsv", sep="\t", float_format="%.4f")
    print(f"{len(genes):,} genes\n{rho.round(3).to_string()}")
    block = np.array([f"{exons[g][0]}:{exons[g][1][0][0] // BLOCK}" for g in genes])
    boot = bootstrap(pd.concat([r.loc[genes] for r in feathers.values()] + [ref.loc[genes]], axis=1), block)
    lo, hi = np.percentile(boot, [2.5, 97.5], axis=0)
    fil, leg = (ref.columns.get_loc(c) for c in ("E14 feather filament", "E14 leg scale skin"))
    for i, f in enumerate(rho.index):
        ci = np.percentile(boot[:, i, fil] - boot[:, i, leg], [2.5, 97.5])
        print(f"{f}: E14 filament - E14 leg scale = {rho.iat[i, fil] - rho.iat[i, leg]:.3f} "
              f"[{ci[0]:.3f}, {ci[1]:.3f}]")
    plot(rho, lo, hi, len(genes), a.out_dir / "figure_s7_correlogram")


if __name__ == "__main__":
    main()
