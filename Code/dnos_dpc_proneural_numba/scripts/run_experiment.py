#!/usr/bin/env python
from __future__ import annotations

import argparse
from dnos_dpc_proneural.config import load_config
from dnos_dpc_proneural.pipeline import run_experiment


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    cfg = load_config(args.config)
    run_experiment(cfg, args.out)


if __name__ == "__main__":
    main()
