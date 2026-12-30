#!/usr/bin/env python
from __future__ import annotations

import argparse
from dnos_dpc_proneural.plotting import plot_experiment


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--analysis-dir", required=True)
    args = ap.parse_args()
    plot_experiment(args.analysis_dir)


if __name__ == "__main__":
    main()
