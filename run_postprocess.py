#!/usr/bin/env python3
import argparse
from pathlib import Path

from post_tools import bead_shape, melt_pool
from post_tools.foam_case import ROOT, FoamCase


def main():
    parser = argparse.ArgumentParser(description="Plot finished cases from runs/. Give two cases to compare them.")
    parser.add_argument("cases", nargs="+", help="case names from caseMatrix.csv")
    parser.add_argument("--plot", choices=["melt-pool", "bead", "animation", "all"], default="all")
    parser.add_argument("--time", type=float, help="time in s (default: last saved time)")
    parser.add_argument("--runs", type=Path, default=ROOT / "runs", help="folder with the finished cases")
    parser.add_argument("--out", type=Path, default=ROOT / "figures", help="folder for the figures")
    args = parser.parse_args()

    cases = [FoamCase(name, args.runs) for name in args.cases]
    if any(c.shape != cases[0].shape for c in cases):
        parser.error("the cases must use the same mesh")
    time = args.time if args.time is not None else min(float(c.times()[-1]) for c in cases)
    args.out.mkdir(parents=True, exist_ok=True)
    if args.plot in ("melt-pool", "all"):
        print(melt_pool.plot(cases, time, args.out))
    if args.plot in ("bead", "all"):
        print(bead_shape.plot(cases, time, args.out))
    if args.plot in ("animation", "all"):
        print(melt_pool.animate(cases, args.out))


if __name__ == "__main__":
    main()
