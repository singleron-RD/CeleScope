#!/usr/bin/env python
import argparse
import gzip
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import pysam


def resolve_contig(chrom, refs):
    if chrom in refs:
        return chrom
    if chrom.startswith("chr") and chrom[3:] in refs:
        return chrom[3:]
    if ("chr" + chrom) in refs:
        return "chr" + chrom
    upper = chrom.upper()
    if upper == "CHRM" and "MT" in refs:
        return "MT"
    if upper == "CHRMT" and "M" in refs:
        return "M"
    return None


def load_bed(bed):
    sites = []
    with open(bed) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if (
                not line
                or line.startswith("#")
                or line.startswith("track")
                or line.startswith("browser")
            ):
                continue
            fields = line.split("\t")
            chrom, start, end = fields[0], int(fields[1]), int(fields[2])
            name = (
                fields[3]
                if len(fields) > 3 and fields[3]
                else f"{chrom}:{start + 1}-{end}"
            )
            strand = fields[5] if len(fields) > 5 and fields[5] in "+-" else "."
            sites.append(
                {
                    "chrom": chrom,
                    "start": start,
                    "end": end,
                    "name": name,
                    "strand": strand,
                }
            )
    return sites


def load_barcodes(barcodes_file):
    opener = gzip.open if barcodes_file.endswith(".gz") else open
    barcodes = set()
    with opener(barcodes_file, "rt") as fh:
        for line in fh:
            bc = line.split("\t")[0].strip()
            if bc and not bc.startswith("#"):
                barcodes.add(bc)
    return barcodes


def main():
    ap = argparse.ArgumentParser(
        description="Per-cell per-hotspot read/UMI counts on a single-cell BAM"
    )
    ap.add_argument(
        "-b", "--bam", required=True, help="input single-cell BAM (sorted, indexed)"
    )
    ap.add_argument(
        "-d",
        "--bed",
        required=True,
        help="hotspot BED (chrom, start, end, name, score, strand); strand ignored",
    )
    ap.add_argument(
        "-o", "--outdir", default=None, help="output directory, default: current dir"
    )
    ap.add_argument(
        "-p", "--prefix", default=None, help="output prefix, default: BAM basename"
    )
    ap.add_argument(
        "--barcodes_file",
        required=True,
        help="cell barcode list (one barcode per line, .gz supported). "
        "Only reads whose CB is in this list are counted; "
        "the number of barcodes is used as the denominator for "
        "pct_cells and mean_reads / mean_umi",
    )
    ap.add_argument("--cb_tag", default="CB", help="cell barcode tag (default CB)")
    ap.add_argument("--ub_tag", default="UB", help="UMI tag (default UB)")
    ap.add_argument(
        "--min_mapq", type=int, default=0, help="minimum mapping quality (default 0)"
    )
    args = ap.parse_args()

    prefix = args.prefix or os.path.basename(args.bam)
    if prefix.endswith(".bam"):
        prefix = prefix[:-4]
    outdir = args.outdir or os.getcwd()
    os.makedirs(outdir, exist_ok=True)
    base = os.path.join(outdir, prefix)

    sites = load_bed(args.bed)
    barcodes = load_barcodes(args.barcodes_file)
    total_cells = len(barcodes)
    if total_cells <= 0:
        raise ValueError(f"no barcode found in {args.barcodes_file}")
    print(f"barcodes_file: {args.barcodes_file}\ttotal_cells={total_cells}")
    af = pysam.AlignmentFile(args.bam, "rb", check_sq=False)

    read_counts = {}
    umi_counts = {}
    for site in sites:
        name = site["name"]
        rmap, umap = {}, {}
        contig = resolve_contig(site["chrom"], af.references)
        if contig is not None:
            for read in af.fetch(contig, site["start"], site["end"]):
                if (
                    read.is_unmapped
                    or read.is_secondary
                    or read.is_supplementary
                    or read.mapping_quality < args.min_mapq
                ):
                    continue
                if not read.has_tag(args.cb_tag):
                    continue
                cb = read.get_tag(args.cb_tag)
                if cb not in barcodes:
                    continue
                rmap[cb] = rmap.get(cb, 0) + 1
                if read.has_tag(args.ub_tag):
                    umap.setdefault(cb, set()).add(read.get_tag(args.ub_tag))
        else:
            print(f"WARNING: contig {site['chrom']} not found in BAM header, skipped")
        read_counts[name] = rmap
        umi_counts[name] = {cb: len(u) for cb, u in umap.items()}
        print(
            f"{name}\tcells_with_reads={len(rmap)}\tcells_with_umi={len(umi_counts[name])}"
        )

    cells = sorted(barcodes)
    names = [s["name"] for s in sites]

    reads_df = pd.DataFrame(
        [[read_counts[n].get(cb, 0) for n in names] for cb in cells],
        index=pd.Index(cells, name="cell"),
        columns=names,
    )
    umi_df = pd.DataFrame(
        [[umi_counts[n].get(cb, 0) for n in names] for cb in cells],
        index=pd.Index(cells, name="cell"),
        columns=names,
    )

    reads_df.index.name = "cell"
    reads_df.to_csv(base + "_hotspot_reads.tsv", sep="\t")
    umi_df.index.name = "cell"
    umi_df.to_csv(base + "_hotspot_umi.tsv", sep="\t")

    stats = pd.DataFrame(
        {
            "hotspot": names,
            "n_cells_with_coverage": [int((reads_df[n] > 0).sum()) for n in names],
            "pct_cells": [(reads_df[n] > 0).sum() / total_cells * 100 for n in names],
            "mean_reads": [reads_df[n].sum() / total_cells for n in names],
            "total_reads": [int(reads_df[n].sum()) for n in names],
            "mean_umi": [umi_df[n].sum() / total_cells for n in names],
            "total_umi": [int(umi_df[n].sum()) for n in names],
        }
    )
    for col in ("pct_cells", "mean_reads", "mean_umi"):
        stats[col] = stats[col].map(lambda v: f"{v:.3f}")
    stats.to_csv(base + "_hotspot_stats.tsv", sep="\t", index=False)
    print(stats.to_string(index=False))

    fig, axes = plt.subplots(
        2, 1, figsize=(max(6, len(names) * 0.6 + 2), 9), sharex=True
    )
    for ax, df, color, label in [
        (axes[0], reads_df, "#377eb8", "reads"),
        (axes[1], umi_df, "#e41a1c", "UMIs"),
    ]:
        ax.boxplot(
            [df[n].values for n in names],
            positions=range(len(names)),
            widths=0.6,
            showfliers=False,
            patch_artist=True,
            boxprops=dict(facecolor=color, alpha=0.55, edgecolor=color),
            medianprops=dict(color="black", linewidth=1.2),
            whiskerprops=dict(color=color),
            capprops=dict(color=color),
        )
        ax.set_ylabel(f"per-cell {label}")
        ax.set_title(
            f"per-cell {label} distribution per hotspot (total cells = {total_cells})"
        )
        ax.set_ylim(bottom=0)
        ax.margins(y=0.08)
        ax.grid(axis="y", linestyle=":", linewidth=0.6, alpha=0.6)
    axes[1].set_xticks(range(len(names)))
    axes[1].set_xticklabels(
        [f"{n}\n{(reads_df[n] > 0).sum() / total_cells * 100:.1f}%" for n in names],
        rotation=45,
        ha="right",
        fontsize=8,
    )
    axes[1].set_xlabel("hotspot")
    fig.tight_layout()
    fig.savefig(base + "_hotspot_boxplot.png", dpi=150)
    fig.savefig(base + "_hotspot_boxplot.pdf")
    plt.close(fig)
    af.close()


if __name__ == "__main__":
    main()
