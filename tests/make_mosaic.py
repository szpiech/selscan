#!/usr/bin/env python3
"""Make a large phased data set from the example haplotypes, for benchmarks.

Each haplotype is a mosaic of segments copied from random rows of
example/example.hap; segment lengths are geometric with mean 200 loci. When
more loci are asked for than the example has, its loci are repeated with
increasing positions. The same arguments give identical files.

  make_mosaic.py --haps 2000 --loci 20000 --seed 1 --out PREFIX

writes PREFIX.thap and PREFIX.map. Uses the standard library only.
"""
import argparse
import math
import os
import random

EXAMPLE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "example")
MEAN_SEGMENT = 200


def main():
    ap = argparse.ArgumentParser(description="Make a mosaic data set from example/example.hap.")
    ap.add_argument("--haps", type=int, required=True)
    ap.add_argument("--loci", type=int, required=True)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", required=True, metavar="PREFIX")
    args = ap.parse_args()
    if args.haps < 1 or args.loci < 1:
        ap.error("--haps and --loci must be positive")

    with open(os.path.join(EXAMPLE, "example.hap")) as f:
        founders = ["".join(line.split()) for line in f if line.strip()]
    with open(os.path.join(EXAMPLE, "example.map")) as f:
        sites = [line.split() for line in f if line.strip()]
    n = len(sites)
    copies = args.loci // n + 1
    founders = [(row * copies)[:args.loci] for row in founders]

    rng = random.Random(args.seed)
    log_stay = math.log(1 - 1 / MEAN_SEGMENT)
    rows = []
    for _ in range(args.haps):
        parts, at = [], 0
        while at < args.loci:
            length = 1 + int(math.log(1 - rng.random()) / log_stay)
            founder = founders[int(rng.random() * len(founders))]
            parts.append(founder[at:at + length])
            at += length
        rows.append("".join(parts))

    with open(args.out + ".thap", "w", newline="\n") as f:
        for site in zip(*rows):
            f.write(" ".join(site) + "\n")

    # the next copy starts one mean spacing after the last one ends
    cm = [float(s[2]) for s in sites]
    bp = [int(s[3]) for s in sites]
    bp_period = bp[-1] - bp[0] + max(1, (bp[-1] - bp[0]) // (n - 1))
    cm_period = (cm[-1] - cm[0]) * n / (n - 1)
    with open(args.out + ".map", "w", newline="\n") as f:
        for l in range(args.loci):
            c, i = divmod(l, n)
            f.write("%s L%d %.12g %d\n" % (sites[i][0], l, cm[i] + c * cm_period, bp[i] + c * bp_period))


if __name__ == "__main__":
    main()
