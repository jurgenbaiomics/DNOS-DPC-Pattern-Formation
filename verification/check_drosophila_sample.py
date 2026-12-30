"""Repeat the December 30 saved-field DNOS/DPC/UME sample audit."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
PKG = ROOT / "Code" / "dnos_dpc_proneural_numba"
sys.path.insert(0, str(PKG))
from dnos_dpc_proneural.metrics import compute_basic_metrics

def main():
    p = PKG / "outputs" / "paper_like"
    with np.load(p / "checkpoints.npz", allow_pickle=False) as z:
        f = z["fields"]
        times = z["checkpoints"]
        names = z["channel_names"].astype(str)
    r = pd.read_csv(p / "run_table.csv")
    d = pd.read_csv(p / "analysis" / "per_checkpoint_metrics.csv")
    assert f.shape == (4000, 11, 4, 20, 20) and np.isfinite(f).all()
    print("Shape:", f.shape, "channels:", names, "times:", times)
    assert len(r) == 4000 and len(d) == 220000 and d["mode"].eq("raw").all()
    assert len(d[["run_id", "time", "species"]].drop_duplicates()) == len(d)
    print("Runs by genotype:", r.genotype.value_counts().to_dict())
    print("Raw records:", len(d))
    idx = d.set_index(["run_id", "time", "species"])
    rng = np.random.default_rng(20261230)
    errors = {k: 0.0 for k in ("dnos", "dpc", "ume")}
    count = 0
    for _, group in r.groupby("genotype"):
        for k in rng.choice(group.index, 6, replace=False):
            run = f[k]
            rid = r.iloc[k].run_id
            for i, t in enumerate(times):
                for c, s in enumerate([*names, "multi"]):
                    series = run if s == "multi" else run[:, c]
                    m = compute_basic_metrics(
                        series[i], reference=(float(series.min()), float(series.max())))
                    row = idx.loc[(rid, t, s)]
                    for key, v in m.items():
                        errors[key] = max(errors[key], abs(v - row[key]))
                    count += 1
    print("Sampled raw records:", count, "Maximum absolute errors:", errors)
    assert max(errors.values()) < 1e-9, errors
    print("PASS: all sampled raw DNOS/DPC/UME values match saved metrics.")

if __name__ == "__main__":
    main()
