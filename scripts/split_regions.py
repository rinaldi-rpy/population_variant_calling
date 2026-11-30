#!/usr/bin/env python3
"""Split a genome (.fai) into fixed-size regions and group them into N
contiguous chunk files with roughly equal total length.

Regions keep the .fai order, so concatenating the per-chunk VCFs in chunk
order gives a sorted VCF.

usage: split_regions.py <ref.fa.fai> <region_size> <out_prefix> <n_chunks>
writes <out_prefix>0000.txt ... one "chrom:start-end" region per line
"""
import sys


def main(fai, region_size, out_prefix, n_chunks):
    regions = []  # (region_string, length)
    with open(fai) as fh:
        for line in fh:
            chrom, length = line.split("\t")[:2]
            length = int(length)
            for start in range(0, length, region_size):
                end = min(start + region_size, length)
                regions.append((f"{chrom}:{start}-{end}", end - start))

    if len(regions) < n_chunks:
        sys.exit(f"Only {len(regions)} regions but NUM_CHUNKS={n_chunks}; "
                 f"lower NUM_CHUNKS in config.yaml")

    total = sum(length for _, length in regions)
    target = total / n_chunks
    chunks = [[] for _ in range(n_chunks)]
    idx, filled = 0, 0
    for i, (region, length) in enumerate(regions):
        remaining_regions = len(regions) - i
        remaining_chunks = n_chunks - idx
        # move on when this chunk is full, but never leave a later chunk empty
        if chunks[idx] and idx < n_chunks - 1 and (
                filled >= target * (idx + 1) or remaining_regions <= remaining_chunks - 1):
            idx += 1
        chunks[idx].append(region)
        filled += length

    for i, chunk in enumerate(chunks):
        with open(f"{out_prefix}{i:04d}.txt", "w") as out:
            out.write("\n".join(chunk) + "\n")


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]), sys.argv[3], int(sys.argv[4]))
