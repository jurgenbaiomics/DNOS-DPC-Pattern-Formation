"""Trajectory and regime-transition analysis for DNOS-DPC checkpoint data.

This module converts per-checkpoint DNOS/DPC/UME measurements into the dynamic
summaries used in the Drosophila Notch-Delta-EGF analysis:

* normalized DNOS-DPC coordinates;
* coarse-grained LL/HL/LH/HH regime labels;
* trajectory length and high-organization dwell time;
* distance to the nearest wild-type trajectory;
* transition counts for the coarse-grained developmental state machine.

The functions operate on tidy pandas tables rather than on simulator internals. This
keeps the analysis reproducible and makes it possible to re-run the dynamic analysis
from saved CSV/NPZ outputs without re-simulating the PDE system.
"""

from __future__ import annotations

from typing import Iterable, Sequence

import numpy as np
import pandas as pd

REGIME_ORDER: tuple[str, str, str, str] = ("LL", "HL", "LH", "HH")


def minmax_normalize_columns(df: pd.DataFrame, columns: Iterable[str]) -> pd.DataFrame:
    """Return a copy of *df* with additional ``*_norm`` min-max columns.

    Normalization is applied over the full analysis table passed to this function.
    This is the convention used for the Notch-Delta-EGF figures so that field-specific
    and multichannel panels share a common visual scale.
    """

    out = df.copy()
    for c in columns:
        lo = float(out[c].min())
        hi = float(out[c].max())
        if np.isfinite(lo) and np.isfinite(hi) and hi > lo:
            out[c + "_norm"] = (out[c] - lo) / (hi - lo)
        else:
            out[c + "_norm"] = 0.0
    return out


def regime_label(dpc: float, dnos: float, dpc_thr: float, dnos_thr: float) -> str:
    """Assign one point in normalized DNOS-DPC space to LL, HL, LH, or HH.

    The first letter refers to DNOS and the second to DPC:

    * LL: low DNOS, low DPC
    * HL: high DNOS, low DPC
    * LH: low DNOS, high DPC
    * HH: high DNOS, high DPC
    """

    if dnos < dnos_thr and dpc < dpc_thr:
        return "LL"
    if dnos >= dnos_thr and dpc < dpc_thr:
        return "HL"
    if dnos < dnos_thr and dpc >= dpc_thr:
        return "LH"
    return "HH"


def add_regime_labels(
    df: pd.DataFrame,
    dpc_col: str = "dpc_norm",
    dnos_col: str = "dnos_norm",
    dpc_thr: float | None = None,
    dnos_thr: float | None = None,
    quantile: float = 0.75,
) -> tuple[pd.DataFrame, dict[str, float]]:
    """Add pooled regime labels to a per-checkpoint metric table.

    If thresholds are not supplied, they are estimated from the requested pooled
    quantile of the normalized DPC and DNOS columns. The thresholds are returned and
    written to the analysis manifest by the pipeline.
    """

    out = df.copy()
    if dpc_thr is None:
        dpc_thr = float(out[dpc_col].quantile(quantile))
    if dnos_thr is None:
        dnos_thr = float(out[dnos_col].quantile(quantile))

    out["regime"] = [
        regime_label(float(dpc), float(dnos), dpc_thr, dnos_thr)
        for dpc, dnos in zip(out[dpc_col], out[dnos_col])
    ]
    return out, {"dpc_thr": dpc_thr, "dnos_thr": dnos_thr, "quantile": float(quantile)}


def trajectory_summary(
    df: pd.DataFrame,
    group_cols: Sequence[str] = ("genotype", "run_id", "species", "mode"),
    time_col: str = "time",
    dpc_col: str = "dpc_norm",
    dnos_col: str = "dnos_norm",
    ume_col: str = "ume",
) -> pd.DataFrame:
    """Summarize each checkpointed trajectory.

    The trajectory length is computed in the three-dimensional coordinate system
    ``(DPC_norm, DNOS_norm, UME)``. The final and maximum DPC/DNOS values are kept
    separately because they are useful for endpoint diagnostics and figure captions.
    """

    rows: list[dict[str, object]] = []
    for keys, g in df.sort_values(time_col).groupby(list(group_cols), dropna=False):
        if not isinstance(keys, tuple):
            keys = (keys,)

        vals = g[[dpc_col, dnos_col, ume_col]].to_numpy(dtype=float)
        times = g[time_col].to_numpy()
        diffs = np.diff(vals, axis=0)
        length = float(np.linalg.norm(diffs, axis=1).sum()) if len(vals) > 1 else 0.0

        hh = (g["regime"] == "HH").to_numpy()
        first_hh = int(times[np.argmax(hh)]) if hh.any() else -1

        row: dict[str, object] = dict(zip(group_cols, keys))
        row.update(
            {
                "n_timepoints": int(len(g)),
                "trajectory_length": length,
                "final_dpc": float(g[dpc_col].iloc[-1]),
                "final_dnos": float(g[dnos_col].iloc[-1]),
                "final_ume": float(g[ume_col].iloc[-1]),
                "max_dpc": float(g[dpc_col].max()),
                "max_dnos": float(g[dnos_col].max()),
                "first_HH_time": first_hh,
                "dwell_HH": int(hh.sum()),
                "regime_sequence": "->".join(g["regime"].astype(str).tolist()),
            }
        )
        rows.append(row)
    return pd.DataFrame(rows)


def transition_table(
    df: pd.DataFrame,
    group_cols: Sequence[str] = ("genotype", "run_id", "species", "mode"),
    time_col: str = "time",
) -> pd.DataFrame:
    """Return per-run transition counts between consecutive coarse regimes."""

    rows: list[dict[str, object]] = []
    for keys, g in df.sort_values(time_col).groupby(list(group_cols), dropna=False):
        if not isinstance(keys, tuple):
            keys = (keys,)
        regimes = g["regime"].astype(str).to_list()
        for source, target in zip(regimes[:-1], regimes[1:]):
            row: dict[str, object] = dict(zip(group_cols, keys))
            row.update({"from": source, "to": target, "count": 1})
            rows.append(row)

    if not rows:
        return pd.DataFrame(columns=[*group_cols, "from", "to", "count", "probability"])

    tab = pd.DataFrame(rows)
    tab = tab.groupby([*group_cols, "from", "to"], as_index=False)["count"].sum()
    denom = tab.groupby([*group_cols, "from"])["count"].transform("sum")
    tab["probability"] = tab["count"] / denom
    return tab


def distance_to_reference_trajectory(
    df: pd.DataFrame,
    reference_genotype: str = "WT",
    group_cols: Sequence[str] = ("genotype", "run_id", "species", "mode"),
    time_col: str = "time",
    feature_cols: Sequence[str] = ("dpc_norm", "dnos_norm", "ume"),
) -> pd.DataFrame:
    """Compute mean time-aligned distance to the nearest reference trajectory.

    For non-reference genotypes, the reported value is the smallest mean Euclidean
    distance to any reference trajectory with the same species and mode. Reference
    trajectories are assigned distance zero by convention; this keeps the WT cloud
    anchored at zero in summary plots.
    """

    rows: list[dict[str, object]] = []
    wt = df[df["genotype"] == reference_genotype].copy()

    references: dict[tuple[object, object], list[np.ndarray]] = {}
    for (species, mode, _run_id), g in wt.groupby(["species", "mode", "run_id"]):
        references.setdefault((species, mode), []).append(
            g.sort_values(time_col)[list(feature_cols)].to_numpy(float)
        )

    for keys, g in df.groupby(list(group_cols), dropna=False):
        if not isinstance(keys, tuple):
            keys = (keys,)
        rec: dict[str, object] = dict(zip(group_cols, keys))
        genotype = rec.get("genotype")
        species = rec.get("species")
        mode = rec.get("mode")

        if genotype == reference_genotype:
            rec["distance_to_nearest_WT"] = 0.0
            rows.append(rec)
            continue

        traj = g.sort_values(time_col)[list(feature_cols)].to_numpy(float)
        distances: list[float] = []
        for ref in references.get((species, mode), []):
            n = min(len(ref), len(traj))
            if n == 0:
                continue
            distances.append(float(np.linalg.norm(traj[:n] - ref[:n], axis=1).mean()))
        rec["distance_to_nearest_WT"] = float(np.min(distances)) if distances else np.nan
        rows.append(rec)

    return pd.DataFrame(rows)
