#!/usr/bin/env python
from __future__ import annotations

import argparse
from dnos_dpc_proneural.config import load_config
from dnos_dpc_proneural.pipeline import analyze_experiment


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--analysis-config", default=None)
    args = ap.parse_args()
    cfg = load_config(args.analysis_config) if args.analysis_config else None
    analyze_experiment(args.run_dir, cfg)


if __name__ == "__main__":
    main()
