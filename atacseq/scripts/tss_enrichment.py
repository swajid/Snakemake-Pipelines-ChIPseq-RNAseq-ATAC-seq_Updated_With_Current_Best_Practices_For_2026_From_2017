#!/usr/bin/env python3
import csv
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pyBigWig

if len(sys.argv) != 9:
    raise SystemExit(
        "usage: tss_enrichment.py <bigwig> <tss.bed> <metrics.tsv> <profile.tsv> <plot.png> "
        "<flank_bp> <edge_bins> <center_window_bp>"
    )

bw_path = Path(sys.argv[1])
tss_path = Path(sys.argv[2])
metrics_path = Path(sys.argv[3])
profile_path = Path(sys.argv[4])
plot_path = Path(sys.argv[5])
flank = int(sys.argv[6])
edge_bins = int(sys.argv[7])
center_window = int(sys.argv[8])

bw = pyBigWig.open(str(bw_path))
chroms = bw.chroms()

profiles = []
n_used = 0

with tss_path.open() as handle:
    for line in handle:
        if not line.strip() or line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        chrom = fields[0]
        start = int(fields[1])
        end = int(fields[2])
        strand = fields[5] if len(fields) >= 6 else "+"

        if chrom not in chroms:
            continue

        tss = start if strand == "+" else end - 1
        left = max(0, tss - flank)
        right = min(chroms[chrom], tss + flank + 1)
        arr = np.array(bw.values(chrom, left, right, numpy=True))
        arr = np.nan_to_num(arr, nan=0.0)

        expected = 2 * flank + 1
        if len(arr) < expected:
            pad_left = max(0, flank - (tss - left))
            pad_right = max(0, flank - (right - tss - 1))
            arr = np.pad(arr, (pad_left, pad_right), mode="constant", constant_values=0)
            arr = arr[:expected]

        if strand == "-":
            arr = arr[::-1]

        profiles.append(arr)
        n_used += 1

bw.close()

if n_used == 0:
    raise SystemExit("No usable TSS entries overlapped chromosomes in the bigWig.")

mat = np.vstack(profiles)
mean_profile = mat.mean(axis=0)
background = np.mean(np.r_[mean_profile[:edge_bins], mean_profile[-edge_bins:]])
background = background if background > 0 else 1.0
norm_profile = mean_profile / background

center = flank
center_slice = norm_profile[center - center_window:center + center_window + 1]
tss_enrichment = float(center_slice.max())

positions = np.arange(-flank, flank + 1)

with metrics_path.open("w", newline="") as fout:
    writer = csv.writer(fout, delimiter="\t")
    writer.writerow(["metric", "value"])
    writer.writerow(["tss_enrichment", f"{tss_enrichment:.6f}"])
    writer.writerow(["n_tss_used", n_used])
    writer.writerow(["background_mean", f"{background:.6f}"])

with profile_path.open("w", newline="") as fout:
    writer = csv.writer(fout, delimiter="\t")
    writer.writerow(["position", "mean_signal", "normalized_signal"])
    for pos, raw, norm in zip(positions, mean_profile, norm_profile):
        writer.writerow([int(pos), float(raw), float(norm)])

plt.figure(figsize=(8, 4))
plt.plot(positions, norm_profile)
plt.axvline(0, linestyle="--")
plt.xlabel("Distance from TSS (bp)")
plt.ylabel("Normalized mean signal")
plt.title("TSS enrichment profile")
plt.tight_layout()
plt.savefig(plot_path, dpi=150)
