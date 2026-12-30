from __future__ import annotations

from typing import Iterable, Tuple
import numpy as np
from numba import njit


# Channel order throughout the package.
E_CH, N_CH, D_CH, A_CH = 0, 1, 2, 3
CHANNEL_NAMES = ["E", "N", "D", "A"]


@njit(cache=True)
def _box_muller_normal(seed_state: np.ndarray) -> float:
    """Tiny deterministic RNG helper for numba kernels.

    We use a simple LCG + Box-Muller so trajectories are reproducible independent of
    global NumPy random state inside parallel workflows.
    """
    # LCG constants from Numerical Recipes
    seed_state[0] = (1664525 * seed_state[0] + 1013904223) & 0xFFFFFFFF
    u1 = (seed_state[0] + 1.0) / 4294967297.0
    seed_state[0] = (1664525 * seed_state[0] + 1013904223) & 0xFFFFFFFF
    u2 = (seed_state[0] + 1.0) / 4294967297.0

    if u1 < 1e-12:
        u1 = 1e-12
    return np.sqrt(-2.0 * np.log(u1)) * np.cos(2.0 * np.pi * u2)


@njit(cache=True)
def initialize_fields(grid_size: int) -> np.ndarray:
    """Return fields with shape (4, grid_size, grid_size).

    The first three columns reproduce the supplied C++ initial condition.
    """
    fields = np.zeros((4, grid_size, grid_size), dtype=np.float64)
    for i in range(3):
        for j in range(grid_size):
            if i == 0:
                fields[A_CH, j, i] = 0.90
                fields[E_CH, j, i] = 0.054
                fields[D_CH, j, i] = 0.062
            elif i == 1:
                fields[A_CH, j, i] = 0.31
                fields[E_CH, j, i] = 0.021
                fields[D_CH, j, i] = 0.021
            else:
                fields[A_CH, j, i] = 0.02
                fields[E_CH, j, i] = 0.0016
                fields[D_CH, j, i] = 0.0013
    return fields


@njit(cache=True)
def step_fields(fields: np.ndarray, params: np.ndarray, gates: np.ndarray, dtt: float,
                noise_scale: float, seed_state: np.ndarray) -> np.ndarray:
    """One explicit Euler update.

    Parameters array order:
    [dx, dt_neigh, A0, ke, de, ee, ne, ae, kn, dc, kd, ed, ad, ea]

    Gates array order:
    [E_diffusion, E_decay, E_self, N_to_E, A_to_E, N_decay,
     D_to_N_neighbor, D_cis, D_decay, E_to_D, A_to_D, A_activation]
    """
    grid_size = fields.shape[1]
    out = fields.copy()

    dx = params[0]
    dt_neigh = params[1]
    A0 = params[2]
    ke = params[3]
    de = params[4]
    ee = params[5]
    ne = params[6]
    ae = params[7]
    kn = params[8]
    dc = params[9]
    kd = params[10]
    ed = params[11]
    ad = params[12]
    ea = params[13]

    g_E_diff = gates[0]
    g_E_decay = gates[1]
    g_E_self = gates[2]
    g_N_to_E = gates[3]
    g_A_to_E = gates[4]
    g_N_decay = gates[5]
    g_D_to_N_neigh = gates[6]
    g_D_cis = gates[7]
    g_D_decay = gates[8]
    g_E_to_D = gates[9]
    g_A_to_D = gates[10]
    g_A_activation = gates[11]

    scale_factor = de / (dx * dx)

    for i in range(1, grid_size - 1):
        for j in range(1, grid_size - 1):
            E = fields[E_CH, i, j]
            N = fields[N_CH, i, j]
            D = fields[D_CH, i, j]
            A = fields[A_CH, i, j]

            # Periodic E laplacian with safe modulo semantics.
            ip = (i + 1) % grid_size
            im = (i - 1 + grid_size) % grid_size
            jp = (j + 1) % grid_size
            jm = (j - 1 + grid_size) % grid_size
            E_lap = scale_factor * (
                fields[E_CH, ip, j] + fields[E_CH, im, j]
                + fields[E_CH, i, jp] + fields[E_CH, i, jm]
                - 4.0 * E
            )

            D_neigh = (
                fields[D_CH, i - 1, j] + fields[D_CH, i + 1, j]
                + fields[D_CH, i, j - 1] + fields[D_CH, i, j + 1]
            )

            dE = (
                g_E_diff * E_lap
                - g_E_decay * ke * E
                + g_E_self * ee * E
                + g_N_to_E * ne * N
                + g_A_to_E * ae * A * (A0 - A)
            )
            dN = (
                - g_N_decay * kn * N
                + g_D_to_N_neigh * dt_neigh * D_neigh
                - g_D_cis * dc * D
            )
            dD = (
                - g_D_decay * kd * D
                + g_E_to_D * ed * E
                + g_A_to_D * ad * A * (A0 - A)
            )
            dA = (
                g_A_activation * ea * (A0 - A) * max(E - N, 0.0)
            )

            E_new = E + dtt * dE
            N_new = N + dtt * dN
            D_new = D + dtt * dD
            A_new = A + dtt * dA

            if noise_scale > 0.0:
                E_new += noise_scale * (E_new - E) * _box_muller_normal(seed_state)
                N_new += noise_scale * (N_new - N) * _box_muller_normal(seed_state)
                D_new += noise_scale * (D_new - D) * _box_muller_normal(seed_state)
                A_new += noise_scale * (A_new - A) * _box_muller_normal(seed_state)

            out[E_CH, i, j] = max(0.0, E_new)
            out[N_CH, i, j] = max(0.0, N_new)
            out[D_CH, i, j] = max(0.0, D_new)
            out[A_CH, i, j] = max(0.0, A_new)

    return out


@njit(cache=True)
def run_single_simulation(params: np.ndarray, gates: np.ndarray, grid_size: int,
                          n_iterations: int, dtt: float, noise_scale: float,
                          checkpoints: np.ndarray, seed: int) -> np.ndarray:
    """Run one simulation and return checkpoint tensor.

    Output shape: (n_checkpoints, 4, grid_size, grid_size).
    """
    seed_state = np.empty(1, dtype=np.uint64)
    seed_state[0] = np.uint64(seed if seed > 0 else 1)

    fields = initialize_fields(grid_size)
    n_cp = len(checkpoints)
    out = np.zeros((n_cp, 4, grid_size, grid_size), dtype=np.float64)

    cp_idx = 0
    if n_cp > 0 and checkpoints[0] == 0:
        out[0] = fields
        cp_idx = 1

    for t in range(1, n_iterations + 1):
        fields = step_fields(fields, params, gates, dtt, noise_scale, seed_state)
        if cp_idx < n_cp and t == checkpoints[cp_idx]:
            out[cp_idx] = fields
            cp_idx += 1

    return out
