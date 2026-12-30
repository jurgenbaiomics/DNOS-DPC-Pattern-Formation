from __future__ import annotations

from pathlib import Path
from typing import Iterable, Sequence

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.patches import Ellipse, Rectangle

GENOTYPE_ORDER = ["WT", "EGF", "Delta", "Notch", "EGF_no_diffusion", "No_lateral_inhibition"]
FIELD_ORDER = ["E", "N", "D", "A", "multi"]
GENOTYPE_COLORS = {
    "WT": "tab:red",
    "EGF": "tab:orange",
    "Delta": "tab:blue",
    "Notch": "tab:green",
    "EGF_no_diffusion": "tab:purple",
    "No_lateral_inhibition": "tab:brown",
}


GENOTYPE_MEAN_ZORDER = {
    "WT": 20,
    "EGF": 21,
    "Notch": 22,
    "Delta": 23,
    "EGF_no_diffusion": 24,
    "No_lateral_inhibition": 25,
}


PAPER_LABEL_FONTSIZE = 13
PAPER_TICK_FONTSIZE = 11
PAPER_PANEL_FONTSIZE = 13
PAPER_LEGEND_FONTSIZE = 12


def _panel_label(ax, label: str, *, fontsize: int = PAPER_PANEL_FONTSIZE) -> None:
    """Place a compact panel label inside the axes without using an Axes title."""
    ax.text(
        0.03,
        0.96,
        label,
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=fontsize,
        fontweight="bold",
        bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.72, "pad": 1.5},
        zorder=30,
    )


def _ordered_present(values: Iterable[str], preferred: Sequence[str]) -> list[str]:
    values = list(pd.unique(pd.Series(values).dropna()))
    ordered = [x for x in preferred if x in values]
    ordered.extend([x for x in values if x not in ordered])
    return ordered


def _add_cov_ellipse(ax, x, y, color, level: float = 0.68) -> None:
    """Add a 2-D covariance ellipse. 68% is the default compact paper visual."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    mask = np.isfinite(x) & np.isfinite(y)
    x = x[mask]
    y = y[mask]
    if x.size < 3:
        return
    cov = np.cov(x, y)
    if not np.all(np.isfinite(cov)):
        return
    vals, vecs = np.linalg.eigh(cov)
    vals = np.maximum(vals, 0.0)
    if vals.max() <= 1e-14:
        return
    # chi-square quantile for df=2 without scipy: P = 1 - exp(-q/2)
    radius = np.sqrt(-2.0 * np.log(max(1e-12, 1.0 - level)))
    order = vals.argsort()[::-1]
    vals = vals[order]
    vecs = vecs[:, order]
    angle = np.degrees(np.arctan2(vecs[1, 0], vecs[0, 0]))
    width, height = 2.0 * radius * np.sqrt(vals)
    ellipse = Ellipse(
        xy=(np.mean(x), np.mean(y)),
        width=width,
        height=height,
        angle=angle,
        facecolor=color,
        edgecolor=color,
        linewidth=1.7,
        alpha=0.20,
        zorder=1,
    )
    ax.add_patch(ellipse)


def _scatter_cloud(ax, df, x_col="dpc_norm", y_col="dnos_norm", show_ellipses=True):
    genotypes = _ordered_present(df["genotype"], GENOTYPE_ORDER)
    for genotype in genotypes:
        g = df[df["genotype"] == genotype]
        color = GENOTYPE_COLORS.get(genotype, None)
        ax.scatter(g[x_col], g[y_col], s=22, alpha=0.42, color=color, label=genotype, linewidths=0, zorder=2)
        if show_ellipses:
            _add_cov_ellipse(ax, g[x_col].to_numpy(), g[y_col].to_numpy(), color=color)
        ax.scatter(
            [g[x_col].mean()],
            [g[y_col].mean()],
            s=130,
            marker="X",
            color=color,
            edgecolor="black",
            linewidth=1.0,
            zorder=5,
        )


def _style_landscape(
    ax,
    title=None,
    show_thresholds=True,
    *,
    label_fontsize: int = 13,
    tick_fontsize: int = 11,
    title_fontsize: int = 14,
    grid_alpha: float = 0.22,
):
    """Apply journal-readable DNOS-DPC landscape styling."""
    if show_thresholds:
        ax.axhline(0.5, linestyle="--", linewidth=1.0, color="0.45", zorder=0)
        ax.axvline(0.5, linestyle="--", linewidth=1.0, color="0.45", zorder=0)
    ax.set_xlim(-0.02, 1.02)
    ax.set_ylim(-0.02, 1.02)
    ax.set_xlabel("DPC normalized", fontsize=label_fontsize)
    ax.set_ylabel("DNOS normalized", fontsize=label_fontsize)
    ax.tick_params(axis="both", which="major", labelsize=tick_fontsize, width=0.8, length=3.5)
    if title:
        _panel_label(ax, title, fontsize=title_fontsize)
    ax.grid(True, linewidth=0.45, alpha=grid_alpha)



def _compute_zoom_limits(
    df: pd.DataFrame,
    x_col: str = "dpc_norm",
    y_col: str = "dnos_norm",
    q_low: float = 0.01,
    q_high: float = 0.995,
    pad_frac: float = 0.08,
) -> tuple[tuple[float, float], tuple[float, float]]:
    """Compute robust zoom limits around the trajectory cloud."""
    x = pd.to_numeric(df[x_col], errors="coerce").to_numpy(dtype=float)
    y = pd.to_numeric(df[y_col], errors="coerce").to_numpy(dtype=float)
    mask = np.isfinite(x) & np.isfinite(y)
    x = x[mask]
    y = y[mask]
    if x.size < 3:
        return (-0.02, 1.02), (-0.02, 1.02)

    x0, x1 = np.quantile(x, [q_low, q_high])
    y0, y1 = np.quantile(y, [q_low, q_high])

    if not np.isfinite(x0) or not np.isfinite(x1) or x0 == x1:
        x0, x1 = float(np.nanmin(x)), float(np.nanmax(x))
    if not np.isfinite(y0) or not np.isfinite(y1) or y0 == y1:
        y0, y1 = float(np.nanmin(y)), float(np.nanmax(y))

    dx = max(0.03, x1 - x0)
    dy = max(0.03, y1 - y0)
    xlim = (max(-0.02, x0 - pad_frac * dx), min(1.02, x1 + pad_frac * dx))
    ylim = (max(-0.02, y0 - pad_frac * dy), min(1.02, y1 + pad_frac * dy))
    return xlim, ylim


def _apply_landscape_window(ax, xlim, ylim, title=None):
    """Apply zoomed landscape limits while preserving paper styling without a title."""
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_xlabel("DPC normalized", fontsize=PAPER_LABEL_FONTSIZE)
    ax.set_ylabel("DNOS normalized", fontsize=PAPER_LABEL_FONTSIZE)
    ax.tick_params(axis="both", which="major", labelsize=PAPER_TICK_FONTSIZE, width=0.9, length=4.0)
    if title:
        _panel_label(ax, title, fontsize=PAPER_PANEL_FONTSIZE)
    if ylim[0] < 0.5 < ylim[1]:
        ax.axhline(0.5, linestyle="--", linewidth=1.0, color="0.45", zorder=0)
    if xlim[0] < 0.5 < xlim[1]:
        ax.axvline(0.5, linestyle="--", linewidth=1.0, color="0.45", zorder=0)
    ax.grid(True, linewidth=0.45, alpha=0.25)


def _plot_trajectory_layers(
    ax,
    df: pd.DataFrame,
    *,
    line_alpha: float = 0.10,
    line_width: float = 0.85,
    centroid_width: float = 3.0,
    centroid_marker_size: float = 4.0,
    add_labels: bool = True,
) -> None:
    """Plot raw trajectory clouds first, then genotype-mean trajectories in the foreground."""
    ordered_genotypes = _ordered_present(df["genotype"], GENOTYPE_ORDER)
    centroid_records: list[tuple[str, str | None, pd.DataFrame]] = []

    # Draw raw trajectory clouds first so they stay in the background.
    for genotype in ordered_genotypes:
        color = GENOTYPE_COLORS.get(genotype, None)
        g = df[df["genotype"] == genotype]
        for _, run in g.sort_values("time").groupby("run_id"):
            ax.plot(
                run["dpc_norm"],
                run["dnos_norm"],
                color=color,
                alpha=line_alpha,
                linewidth=line_width,
                zorder=1,
            )
        centroid = g.groupby("time", as_index=False)[["dpc_norm", "dnos_norm"]].mean().sort_values("time")
        centroid_records.append((genotype, color, centroid))

    # Draw mean trajectories last with a white halo and high z-order.
    for genotype, color, centroid in centroid_records:
        if centroid.empty:
            continue
        mean_zorder = GENOTYPE_MEAN_ZORDER.get(genotype, 20)
        (mean_line,) = ax.plot(
            centroid["dpc_norm"],
            centroid["dnos_norm"],
            color=color,
            linewidth=centroid_width,
            marker="o",
            markersize=centroid_marker_size,
            markerfacecolor=color,
            markeredgecolor="white",
            markeredgewidth=0.8,
            solid_capstyle="round",
            solid_joinstyle="round",
            label=f"{genotype} mean" if add_labels else None,
            zorder=mean_zorder,
        )
        mean_line.set_path_effects([
            pe.Stroke(linewidth=centroid_width + 2.0, foreground="white"),
            pe.Normal(),
        ])



def write_quantitative_summaries(analysis_dir: str | Path) -> None:
    """Write summary CSVs used by the paper figures."""
    analysis_dir = Path(analysis_dir)
    metrics = pd.read_csv(analysis_dir / "per_checkpoint_metrics.csv")
    traj = pd.read_csv(analysis_dir / "trajectory_summary.csv")
    final_time = metrics["time"].max()
    final = metrics[(metrics["time"] == final_time) & (metrics["mode"] == "raw")].copy()

    rows = []
    for (species, genotype), g in final.groupby(["species", "genotype"], dropna=False):
        row = {"species": species, "genotype": genotype, "n": int(len(g))}
        score = g["dpc_norm"] * g["dnos_norm"]
        for name, vals in {
            "dpc_norm": g["dpc_norm"],
            "dnos_norm": g["dnos_norm"],
            "ume": g["ume"],
            "organization_score": score,
        }.items():
            row[f"{name}_mean"] = float(vals.mean())
            row[f"{name}_sd"] = float(vals.std(ddof=1)) if len(vals) > 1 else 0.0
            row[f"{name}_sem"] = row[f"{name}_sd"] / np.sqrt(max(1, len(vals)))
        rows.append(row)
    pd.DataFrame(rows).to_csv(analysis_dir / "final_endpoint_summary.csv", index=False)

    rows = []
    for (species, genotype, mode), g in traj.groupby(["species", "genotype", "mode"], dropna=False):
        row = {"species": species, "genotype": genotype, "mode": mode, "n": int(len(g))}
        for col in ["trajectory_length", "dwell_HH", "distance_to_nearest_WT", "final_dpc", "final_dnos", "max_dpc", "max_dnos"]:
            if col not in g.columns:
                continue
            vals = pd.to_numeric(g[col], errors="coerce").replace([np.inf, -np.inf], np.nan).dropna()
            row[f"{col}_mean"] = float(vals.mean()) if len(vals) else np.nan
            row[f"{col}_sd"] = float(vals.std(ddof=1)) if len(vals) > 1 else 0.0
            row[f"{col}_sem"] = row[f"{col}_sd"] / np.sqrt(max(1, len(vals))) if len(vals) else np.nan
        rows.append(row)
    pd.DataFrame(rows).to_csv(analysis_dir / "trajectory_group_summary.csv", index=False)


def plot_field_resolved_landscape_grid(analysis_dir: str | Path) -> None:
    """Combined endpoint figure with shared axes, means, ellipses, and journal-readable typography.

    The figure intentionally has no suptitle; the manuscript caption supplies the
    title. The spare sixth panel is used as a legend panel to avoid top-margin
    crowding when the figure is inserted into LaTeX.
    """
    analysis_dir = Path(analysis_dir)
    fig_dir = analysis_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    metrics = pd.read_csv(analysis_dir / "per_checkpoint_metrics.csv")
    final_time = metrics["time"].max()
    final = metrics[(metrics["time"] == final_time) & (metrics["mode"] == "raw")].copy()

    fields = [f for f in FIELD_ORDER if f in set(final["species"])]
    ncols = 3
    nrows = int(np.ceil(max(len(fields), 6) / ncols))

    # Use a compact physical canvas so text remains readable after LaTeX scaling.
    fig, axes = plt.subplots(
        nrows,
        ncols,
        figsize=(10.8, 7.1),
        sharex=True,
        sharey=True,
        constrained_layout=False,
    )
    axes = np.atleast_1d(axes).ravel()

    handles = labels = None
    for ax, species in zip(axes, fields):
        df = final[final["species"] == species]
        _scatter_cloud(ax, df)
        title = "multichannel [E,N,D,A]" if species == "multi" else f"{species} field"
        _style_landscape(
            ax,
            title=title,
            label_fontsize=13,
            tick_fontsize=11,
            title_fontsize=14,
            grid_alpha=0.20,
        )
        handles, labels = ax.get_legend_handles_labels()

    # Use an unused panel as a clean legend area when available.
    unused_axes = list(axes[len(fields):])
    if handles:
        dedup = dict(zip(labels, handles))
        if unused_axes:
            legend_ax = unused_axes[0]
            legend_ax.axis("off")
            legend_ax.legend(
                dedup.values(),
                dedup.keys(),
                loc="center",
                frameon=False,
                fontsize=13,
                markerscale=1.6,
                handlelength=1.6,
                handletextpad=0.6,
                borderpad=0.2,
            )
            for ax in unused_axes[1:]:
                ax.axis("off")
        else:
            fig.legend(
                dedup.values(),
                dedup.keys(),
                loc="upper center",
                ncol=min(5, len(dedup)),
                frameon=False,
                fontsize=13,
                markerscale=1.4,
                bbox_to_anchor=(0.5, 1.01),
            )
    else:
        for ax in unused_axes:
            ax.axis("off")

    # Make only outer labels visible to reduce clutter while preserving scale.
    for ax in axes[:len(fields)]:
        if not ax.get_subplotspec().is_last_row():
            ax.set_xlabel("")
        if not ax.get_subplotspec().is_first_col():
            ax.set_ylabel("")

    fig.subplots_adjust(left=0.075, right=0.985, bottom=0.075, top=0.955, wspace=0.12, hspace=0.22)
    fig.savefig(fig_dir / "paper_field_resolved_landscapes.png", dpi=300, bbox_inches="tight", pad_inches=0.02)
    fig.savefig(fig_dir / "paper_field_resolved_landscapes.pdf", bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)



def plot_endpoint_summary_bars(analysis_dir: str | Path) -> None:
    """Plot endpoint summary bars with journal-sized labels and no figure titles."""
    analysis_dir = Path(analysis_dir)
    fig_dir = analysis_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    p = analysis_dir / "final_endpoint_summary.csv"
    if not p.exists():
        write_quantitative_summaries(analysis_dir)
    df = pd.read_csv(p)
    fields = [f for f in FIELD_ORDER if f in set(df["species"])]
    genotypes = _ordered_present(df["genotype"], GENOTYPE_ORDER)
    metrics = [
        ("dpc_norm_mean", "Final DPC"),
        ("dnos_norm_mean", "Final DNOS"),
        ("organization_score_mean", "Final DPC x DNOS"),
    ]
    for metric, label in metrics:
        sem_col = metric.replace("_mean", "_sem")
        fig, axes = plt.subplots(1, len(fields), figsize=(2.75 * len(fields), 3.2), sharey=True)
        axes = np.atleast_1d(axes)
        ymax = max(0.05, float(df[metric].max()) * 1.22)
        if metric != "organization_score_mean":
            ymax = min(1.05, max(ymax, 0.35))
        for ax, species in zip(axes, fields):
            g = df[df["species"] == species].set_index("genotype").reindex(genotypes)
            x = np.arange(len(genotypes))
            colors = [GENOTYPE_COLORS.get(gt, None) for gt in genotypes]
            ax.bar(x, g[metric], yerr=g[sem_col], color=colors, alpha=0.84, capsize=3, width=0.78)
            _panel_label(ax, "multichannel" if species == "multi" else species, fontsize=11)
            ax.set_xticks(x)
            ax.set_xticklabels(genotypes, rotation=40, ha="right", fontsize=9)
            ax.set_ylim(0, ymax)
            ax.tick_params(axis="y", labelsize=10, width=0.8, length=3.5)
            ax.grid(axis="y", linewidth=0.45, alpha=0.28)
        axes[0].set_ylabel(label, fontsize=PAPER_LABEL_FONTSIZE)
        for ax in axes[1:]:
            ax.set_ylabel("")
        fig.subplots_adjust(left=0.065, right=0.995, bottom=0.22, top=0.975, wspace=0.08)
        safe = metric.replace("_mean", "")
        fig.savefig(fig_dir / f"paper_endpoint_summary_{safe}.png", dpi=300, bbox_inches="tight", pad_inches=0.02)
        fig.savefig(fig_dir / f"paper_endpoint_summary_{safe}.pdf", bbox_inches="tight", pad_inches=0.02)
        plt.close(fig)


def plot_trajectory_cloud_with_centroids(
    analysis_dir: str | Path,
    species: str = "A",
    mode: str = "raw",
    add_context_inset: bool = True,
) -> None:
    """
    Plot the time-resolved DNOS-DPC trajectory cloud with a zoomed main panel and
    a small full-context inset.

    The main panel is automatically zoomed to the dense trajectory cloud so the
    within-cloud structure is legible. The inset preserves the full [0, 1] axis
    context and marks the zoomed region.
    """
    analysis_dir = Path(analysis_dir)
    fig_dir = analysis_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    metrics = pd.read_csv(analysis_dir / "per_checkpoint_metrics.csv")
    df = metrics[(metrics["species"] == species) & (metrics["mode"] == mode)].copy()
    if df.empty:
        return

    zoom_xlim, zoom_ylim = _compute_zoom_limits(df)
    fig, ax = plt.subplots(figsize=(8.0, 6.0), constrained_layout=True)

    _plot_trajectory_layers(ax, df, line_alpha=0.11, line_width=0.95, centroid_width=3.2, centroid_marker_size=4.3, add_labels=True)
    _apply_landscape_window(ax, zoom_xlim, zoom_ylim, title=None)
    ax.legend(frameon=False, loc="upper right", fontsize=PAPER_LEGEND_FONTSIZE, handlelength=2.4)

    if add_context_inset:
        axins = ax.inset_axes([0.06, 0.58, 0.34, 0.34])
        _plot_trajectory_layers(axins, df, line_alpha=0.07, line_width=0.75, centroid_width=2.0, centroid_marker_size=2.8, add_labels=False)
        _style_landscape(axins, title=None, show_thresholds=True)
        rect = Rectangle(
            (zoom_xlim[0], zoom_ylim[0]),
            zoom_xlim[1] - zoom_xlim[0],
            zoom_ylim[1] - zoom_ylim[0],
            fill=False,
            edgecolor="black",
            linewidth=1.1,
            linestyle="-",
        )
        axins.add_patch(rect)
        axins.tick_params(axis="both", labelsize=8, width=0.7, length=3.0)
        axins.set_xlabel("")
        axins.set_ylabel("")

    fig.savefig(fig_dir / f"paper_trajectory_cloud_{species}.png", dpi=300, bbox_inches="tight", pad_inches=0.02)
    fig.savefig(fig_dir / f"paper_trajectory_cloud_{species}.pdf", bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)


def plot_trajectory_summary_grid(analysis_dir: str | Path, species: str = "A", mode: str = "raw") -> None:
    """Plot trajectory summary point clouds with no figure or panel titles."""
    analysis_dir = Path(analysis_dir)
    fig_dir = analysis_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    summary = pd.read_csv(analysis_dir / "trajectory_summary.csv")
    df = summary[(summary["species"] == species) & (summary["mode"] == mode)].copy()
    if df.empty:
        return
    genotypes = _ordered_present(df["genotype"], GENOTYPE_ORDER)
    cols = [
        ("trajectory_length", "Trajectory length"),
        ("dwell_HH", "HH dwell time"),
        ("distance_to_nearest_WT", "Distance to nearest WT"),
    ]
    fig, axes = plt.subplots(1, len(cols), figsize=(4.15 * len(cols), 3.45))
    axes = np.atleast_1d(axes)
    for ax, (col, label) in zip(axes, cols):
        for i, genotype in enumerate(genotypes):
            vals = pd.to_numeric(df[df["genotype"] == genotype][col], errors="coerce").dropna()
            if len(vals) == 0:
                continue
            rng = np.random.default_rng(abs(hash((species, mode, col, genotype))) % (2**32))
            x = i + rng.normal(0, 0.035, size=len(vals))
            color = GENOTYPE_COLORS.get(genotype, None)
            ax.scatter(x, vals, color=color, alpha=0.42, s=18, linewidths=0)
            mean = float(vals.mean())
            sem = float(vals.std(ddof=1) / np.sqrt(len(vals))) if len(vals) > 1 else 0.0
            ax.errorbar(
                [i],
                [mean],
                yerr=[sem],
                fmt="X",
                color=color,
                ecolor="black",
                markersize=9.5,
                markeredgecolor="black",
                capsize=3.5,
                zorder=5,
            )
        ax.set_xticks(np.arange(len(genotypes)))
        ax.set_xticklabels(genotypes, rotation=40, ha="right", fontsize=9.5)
        ax.set_ylabel(label, fontsize=PAPER_LABEL_FONTSIZE)
        ax.tick_params(axis="y", labelsize=10.5, width=0.8, length=3.5)
        ax.grid(axis="y", linewidth=0.45, alpha=0.3)
    fig.subplots_adjust(left=0.065, right=0.995, bottom=0.22, top=0.975, wspace=0.30)
    fig.savefig(fig_dir / f"paper_trajectory_summary_{species}.png", dpi=300, bbox_inches="tight", pad_inches=0.02)
    fig.savefig(fig_dir / f"paper_trajectory_summary_{species}.pdf", bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)


def plot_regime_transition_heatmaps(analysis_dir: str | Path, species: str = "A", mode: str = "raw") -> None:
    """Plot genotype-specific LL/HL/LH/HH transition matrices with a separate colorbar.

    This version is manuscript-oriented: larger fonts, readable annotations, and a
    dedicated colorbar axis so the colorbar never overlaps the Notch panel.
    """
    analysis_dir = Path(analysis_dir)
    fig_dir = analysis_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    p = analysis_dir / "regime_transitions.csv"
    if not p.exists():
        return
    trans = pd.read_csv(p)
    df = trans[(trans["species"] == species) & (trans["mode"] == mode)].copy()
    if df.empty:
        return

    states = ["LL", "HL", "LH", "HH"]
    genotypes = _ordered_present(df["genotype"], GENOTYPE_ORDER)
    n = len(genotypes)

    # Paper-sized, single-row layout for the four primary genotypes.  A dedicated
    # colorbar column prevents the old overlap with the Notch panel.
    fig_width = max(12.5, 3.25 * n + 0.75)
    fig_height = 3.65
    fig = plt.figure(figsize=(fig_width, fig_height), constrained_layout=True)
    gs = fig.add_gridspec(1, n + 1, width_ratios=[1.0] * n + [0.055], wspace=0.10)
    axes = [fig.add_subplot(gs[0, i]) for i in range(n)]
    cax = fig.add_subplot(gs[0, n])

    im = None
    for ax, genotype in zip(axes, genotypes):
        g = df[df["genotype"] == genotype]
        mat = np.zeros((len(states), len(states)), dtype=float)
        gg = g.groupby(["from", "to"], as_index=False)["count"].sum()
        denom = gg.groupby("from")["count"].transform("sum")
        gg["probability"] = gg["count"] / denom
        for _, row in gg.iterrows():
            if row["from"] in states and row["to"] in states:
                mat[states.index(row["from"]), states.index(row["to"])] = row["probability"]

        im = ax.imshow(mat, vmin=0.0, vmax=1.0, aspect="equal")
        _panel_label(ax, genotype, fontsize=12)
        ax.set_xticks(range(len(states)))
        ax.set_xticklabels(states, fontsize=10)
        ax.set_yticks(range(len(states)))
        ax.set_yticklabels(states, fontsize=10)
        ax.tick_params(length=0)
        ax.set_xlabel("to", fontsize=10, labelpad=4)
        if ax is axes[0]:
            ax.set_ylabel("from", fontsize=10, labelpad=4)
        else:
            ax.set_ylabel("")
            ax.set_yticklabels([])

        # Larger, contrast-aware cell labels for readability after LaTeX scaling.
        for i in range(len(states)):
            for j in range(len(states)):
                val = mat[i, j]
                if val > 0:
                    text_color = "white" if val >= 0.55 else "black"
                    ax.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=9, color=text_color)

    if im is not None:
        cbar = fig.colorbar(im, cax=cax)
        cbar.set_label("transition probability", fontsize=10, labelpad=10)
        cbar.ax.tick_params(labelsize=9)

    fig.savefig(fig_dir / f"paper_regime_transitions_{species}.png", dpi=300, bbox_inches="tight")
    fig.savefig(fig_dir / f"paper_regime_transitions_{species}.pdf", bbox_inches="tight")
    plt.close(fig)



def plot_experiment(analysis_dir: str | Path) -> None:
    """Generate paper-ready plots plus refreshed quick-look plots."""
    analysis_dir = Path(analysis_dir)
    fig_dir = analysis_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    write_quantitative_summaries(analysis_dir)
    plot_field_resolved_landscape_grid(analysis_dir)
    plot_endpoint_summary_bars(analysis_dir)
    plot_trajectory_cloud_with_centroids(analysis_dir, species="A")
    plot_trajectory_summary_grid(analysis_dir, species="A")
    plot_regime_transition_heatmaps(analysis_dir, species="A")
    # Refreshed legacy quick-look outputs with fixed axes, means, and ellipses.
    metrics = pd.read_csv(analysis_dir / "per_checkpoint_metrics.csv")
    summary = pd.read_csv(analysis_dir / "trajectory_summary.csv")
    final_time = metrics["time"].max()
    for species in ["A", "E", "N", "D", "multi"]:
        df = metrics[(metrics["species"] == species) & (metrics["time"] == final_time) & (metrics["mode"] == "raw")]
        if df.empty:
            continue
        fig, ax = plt.subplots(figsize=(6.4, 5.4))
        _scatter_cloud(ax, df)
        _style_landscape(ax, title=None)
        _panel_label(ax, f"{species} field", fontsize=12)
        ax.legend(frameon=False)
        fig.tight_layout()
        fig.savefig(fig_dir / f"final_landscape_{species}.png", dpi=220)
        plt.close(fig)

    for value in ["trajectory_length", "dwell_HH", "distance_to_nearest_WT"]:
        if value not in summary.columns:
            continue
        df = summary[(summary["species"] == "A") & (summary["mode"] == "raw")]
        if df.empty:
            continue
        genotypes = _ordered_present(df["genotype"], GENOTYPE_ORDER)
        fig, ax = plt.subplots(figsize=(7.4, 4.4))
        for i, genotype in enumerate(genotypes):
            vals = pd.to_numeric(df[df["genotype"] == genotype][value], errors="coerce").dropna()
            ax.scatter(np.full(len(vals), i), vals, alpha=0.55, color=GENOTYPE_COLORS.get(genotype, None))
        ax.set_xticks(range(len(genotypes)))
        ax.set_xticklabels(genotypes, rotation=35, ha="right")
        ax.set_ylabel(value)
        # No title: quick-look label is provided by the filename.
        ax.grid(axis="y", linewidth=0.4, alpha=0.3)
        fig.tight_layout()
        fig.savefig(fig_dir / f"summary_{value}_A.png", dpi=220)
        plt.close(fig)
