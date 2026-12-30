#!/usr/bin/env python
from __future__ import annotations

import argparse
from dnos_dpc_proneural.plotting import (
    write_quantitative_summaries,
    plot_field_resolved_landscape_grid,
    plot_endpoint_summary_bars,
    plot_trajectory_cloud_with_centroids,
    plot_trajectory_summary_grid,
    plot_regime_transition_heatmaps,
)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--analysis-dir", required=True)
    ap.add_argument("--trajectory-species", default="A")
    args = ap.parse_args()
    ad = args.analysis_dir
    sp = args.trajectory_species
    write_quantitative_summaries(ad)
    plot_field_resolved_landscape_grid(ad)
    plot_endpoint_summary_bars(ad)
    plot_trajectory_cloud_with_centroids(ad, species=sp)
    plot_trajectory_summary_grid(ad, species=sp)
    plot_regime_transition_heatmaps(ad, species=sp)


if __name__ == "__main__":
    main()
