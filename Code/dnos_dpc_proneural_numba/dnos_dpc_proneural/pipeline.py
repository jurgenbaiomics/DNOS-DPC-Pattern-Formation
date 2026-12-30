from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pandas as pd
from tqdm import tqdm

from .gates import GENOTYPES
from .params import sample_params, PARAMETER_NAMES
from .simulation import run_single_simulation, CHANNEL_NAMES
from .metrics import compute_basic_metrics, histogram_conditioned_dpc, multichannel_image
from .trajectory import (
    minmax_normalize_columns, add_regime_labels, trajectory_summary,
    transition_table, distance_to_reference_trajectory
)
from .io import ensure_dir, write_json, save_npz, load_npz, save_csv


def run_experiment(config: Dict[str, Any], out_dir: str | Path) -> None:
    out_dir = ensure_dir(out_dir)

    sim = config.get("simulation", {})
    grid_size = int(sim.get("grid_size", 25))
    n_iterations = int(sim.get("n_iterations", 500))
    dtt = float(sim.get("dtt", 0.01))
    noise_scale = float(sim.get("noise_scale", 0.1))
    checkpoints = np.array(sim.get("checkpoints", list(range(0, n_iterations + 1, 25))), dtype=np.int64)
    checkpoints = np.unique(np.clip(checkpoints, 0, n_iterations))
    if checkpoints[0] != 0:
        checkpoints = np.insert(checkpoints, 0, 0)
    if checkpoints[-1] != n_iterations:
        checkpoints = np.append(checkpoints, n_iterations)

    exp = config.get("experiment", {})
    genotypes = exp.get("genotypes", ["WT", "EGF", "Delta", "Notch"])
    n_runs_per_genotype = int(exp.get("n_runs_per_genotype", 4))
    parameter_design = exp.get("parameter_design", "set_c")
    base_seed = int(exp.get("seed", 1234))

    rng = np.random.default_rng(base_seed)

    rows = []
    arrays = []
    run_id = 0

    for genotype in genotypes:
        if genotype not in GENOTYPES:
            raise ValueError(f"Unknown genotype '{genotype}'. Available: {sorted(GENOTYPES)}")
        gates = GENOTYPES[genotype].as_array()

        for local_idx in tqdm(range(n_runs_per_genotype), desc=f"simulate {genotype}"):
            params = sample_params(rng, design=parameter_design).as_array()
            seed = int(rng.integers(1, 2**31 - 1))
            cp = run_single_simulation(
                params=params,
                gates=gates,
                grid_size=grid_size,
                n_iterations=n_iterations,
                dtt=dtt,
                noise_scale=noise_scale,
                checkpoints=checkpoints,
                seed=seed,
            )
            arrays.append(cp.astype(np.float32))

            row = {
                "run_id": run_id,
                "genotype": genotype,
                "local_idx": local_idx,
                "seed": seed,
            }
            for name, val in zip(PARAMETER_NAMES, params):
                row[name] = float(val)
            for gate_name, gate_val in GENOTYPES[genotype].asdict().items():
                row["gate_" + gate_name] = int(gate_val)
            rows.append(row)
            run_id += 1

    tensor = np.stack(arrays, axis=0)  # R,T,C,H,W
    run_table = pd.DataFrame(rows)

    save_npz(
        out_dir / "checkpoints.npz",
        fields=tensor,
        checkpoints=checkpoints,
        channel_names=np.array(CHANNEL_NAMES),
    )
    save_csv(out_dir / "run_table.csv", run_table)

    manifest = {
        "simulation": {
            "grid_size": grid_size,
            "n_iterations": n_iterations,
            "dtt": dtt,
            "noise_scale": noise_scale,
            "checkpoints": checkpoints.tolist(),
        },
        "experiment": {
            "genotypes": genotypes,
            "n_runs_per_genotype": n_runs_per_genotype,
            "parameter_design": parameter_design,
            "seed": base_seed,
        },
        "files": {
            "checkpoints": "checkpoints.npz",
            "run_table": "run_table.csv",
        },
    }
    write_json(out_dir / "manifest.json", manifest)


def analyze_experiment(run_dir: str | Path, analysis_config: Dict[str, Any] | None = None) -> None:
    run_dir = Path(run_dir)
    analysis_dir = ensure_dir(run_dir / "analysis")

    if analysis_config is None:
        analysis_config = {}

    data = load_npz(run_dir / "checkpoints.npz")
    fields = data["fields"]  # R,T,C,H,W
    checkpoints = data["checkpoints"].astype(int)
    run_table = pd.read_csv(run_dir / "run_table.csv")

    metric_cfg = analysis_config.get("metrics", {})
    bins = int(metric_cfg.get("bins", 512))
    codec = metric_cfg.get("codec", "gzip")
    dtype = metric_cfg.get("dtype", "uint8")
    arrangement_surrogates = int(metric_cfg.get("arrangement_surrogates", 16))
    arrangement_final_only = bool(metric_cfg.get("arrangement_final_only", True))

    trajectory_cfg = analysis_config.get("trajectory", {})
    regime_quantile = float(trajectory_cfg.get("regime_quantile", 0.75))

    rows = []
    arr_rows = []
    rng = np.random.default_rng(int(analysis_config.get("seed", 2025)))

    n_runs, n_t, n_c, h, w = fields.shape

    # Reference min/max per run/channel over all checkpoints for reproducible normalisation and metrics.
    ref = {}
    for r in range(n_runs):
        for c, name in enumerate(CHANNEL_NAMES):
            x = fields[r, :, c]
            ref[(r, name)] = (float(x.min()), float(x.max()))
        allx = fields[r]
        ref[(r, "multi")] = (float(allx.min()), float(allx.max()))

    for r in tqdm(range(n_runs), desc="raw metrics"):
        meta = run_table.iloc[r].to_dict()
        for ti, time in enumerate(checkpoints):
            for c, species in enumerate(CHANNEL_NAMES):
                x = fields[r, ti, c]
                m = compute_basic_metrics(x, bins=bins, codec=codec, dtype=dtype, reference=ref[(r, species)])
                rows.append({
                    "run_id": int(meta["run_id"]),
                    "genotype": meta["genotype"],
                    "time": int(time),
                    "species": species,
                    "mode": "raw",
                    **m,
                })

                if (not arrangement_final_only) or (ti == n_t - 1):
                    am = histogram_conditioned_dpc(
                        x, n_surrogates=arrangement_surrogates, rng=rng,
                        codec=codec, dtype=dtype, reference=ref[(r, species)]
                    )
                    arr_rows.append({
                        "run_id": int(meta["run_id"]),
                        "genotype": meta["genotype"],
                        "time": int(time),
                        "species": species,
                        "mode": "raw",
                        **am,
                    })

            # Multichannel full signalling state.
            xmulti = fields[r, ti]
            m = compute_basic_metrics(xmulti, bins=bins, codec=codec, dtype=dtype, reference=ref[(r, "multi")])
            rows.append({
                "run_id": int(meta["run_id"]),
                "genotype": meta["genotype"],
                "time": int(time),
                "species": "multi",
                "mode": "raw",
                **m,
            })

    metrics_df = pd.DataFrame(rows)
    metrics_df = minmax_normalize_columns(metrics_df, ["dpc", "dnos"])
    metrics_df, thresholds = add_regime_labels(metrics_df, dpc_col="dpc_norm", dnos_col="dnos_norm", quantile=regime_quantile)

    save_csv(analysis_dir / "per_checkpoint_metrics.csv", metrics_df)
    save_csv(analysis_dir / "arrangement_dpc.csv", pd.DataFrame(arr_rows))

    summ = trajectory_summary(metrics_df)
    dist = distance_to_reference_trajectory(metrics_df)
    summ = summ.merge(dist, on=["genotype", "run_id", "species", "mode"], how="left")
    save_csv(analysis_dir / "trajectory_summary.csv", summ)

    trans = transition_table(metrics_df)
    save_csv(analysis_dir / "regime_transitions.csv", trans)

    write_json(analysis_dir / "analysis_manifest.json", {
        "metrics": {
            "bins": bins,
            "codec": codec,
            "dtype": dtype,
            "arrangement_surrogates": arrangement_surrogates,
            "arrangement_final_only": arrangement_final_only,
        },
        "thresholds": thresholds,
        "trajectory": {
            "regime_quantile": regime_quantile,
            "regime_labels": ["LL", "HL", "LH", "HH"],
        },
    })
