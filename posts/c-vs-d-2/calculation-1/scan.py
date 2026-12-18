#!/usr/bin/env python3
"""Scan the exact weights b(gamma), a2(gamma) on a log-gamma grid for a list of K.

Usage: python scan.py K [K ...] [--lo 0.003] [--hi 0.3] [--pts N] [--s 1] [--tag name]
Writes outputs/scan_<tag>_K<K>.csv with columns
    gamma, sign_b, log_abs_b, log_a2      (natural logs; b = B/sqrt((4K)!), a2 = A2/(4K)!)
"""
from __future__ import annotations

import argparse
import csv
import math
import os
import time
from fractions import Fraction
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from exact_engine import compute


def _one(args):
    K, g, s, nmax_pad = args
    kw = {}
    if nmax_pad is not None:
        kw["nmax"] = 4 * K + nmax_pad
    r = compute(K, Fraction(g), s_list=(Fraction(s),), **kw)[Fraction(s)]
    return g, r[0], r[1], r[2]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("K", type=int, nargs="+")
    ap.add_argument("--lo", type=float, default=0.003)
    ap.add_argument("--hi", type=float, default=0.3)
    ap.add_argument("--pts", type=int, default=0)
    ap.add_argument("--s", type=str, default="1")
    ap.add_argument("--tag", type=str, default="s1")
    ap.add_argument("--pad", type=int, default=None)
    ap.add_argument("--procs", type=int, default=max(1, (os.cpu_count() or 2) - 2))
    a = ap.parse_args()
    out = Path(__file__).resolve().parent / "outputs"
    out.mkdir(exist_ok=True)
    for K in a.K:
        pts = a.pts or max(240, 8 * K)
        gs = [float(f"{g:.12g}") for g in np.geomspace(a.lo, a.hi, pts)]
        t0 = time.time()
        with Pool(a.procs) as pool:
            rows = pool.map(_one, [(K, g, a.s, a.pad) for g in gs], chunksize=1)
        path = out / f"scan_{a.tag}_K{K}.csv"
        with path.open("w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["gamma", "sign_b", "log_abs_b", "log_a2"])
            for g, sg, lb, la in rows:
                w.writerow([repr(g), sg, repr(lb), repr(la)])
        print(f"K={K}: {pts} points in {time.time()-t0:.0f}s -> {path.name}", flush=True)


if __name__ == "__main__":
    main()
