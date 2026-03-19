#!/usr/bin/env python3
import csv
import sys
from pathlib import Path

if len(sys.argv) != 4:
    raise SystemExit("usage: bed_to_saf.py <input.bed> <output.saf> <prefix>")

bed_path = Path(sys.argv[1])
out_path = Path(sys.argv[2])
prefix = sys.argv[3]

with bed_path.open() as fin, out_path.open("w", newline="") as fout:
    writer = csv.writer(fout, delimiter="\t")
    writer.writerow(["GeneID", "Chr", "Start", "End", "Strand"])
    i = 0
    for line in fin:
        if not line.strip() or line.startswith("#"):
            continue
        parts = line.rstrip("\n").split("\t")
        chrom = parts[0]
        start0 = int(parts[1])
        end = int(parts[2])
        i += 1
        writer.writerow([f"{prefix}_{i}", chrom, start0 + 1, end, "."])
