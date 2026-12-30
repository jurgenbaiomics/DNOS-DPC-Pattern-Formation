from __future__ import annotations

import numpy as np

from dnos_dpc_proneural.gates import WT
from dnos_dpc_proneural.params import DEFAULT_PARAMS
from dnos_dpc_proneural.simulation import run_single_simulation
from dnos_dpc_proneural.metrics import dnos, dpc, ume


def test_single_simulation_smoke():
    checkpoints = np.array([0, 1, 2], dtype=np.int64)
    out = run_single_simulation(
        DEFAULT_PARAMS.as_array(),
        WT.as_array(),
        grid_size=10,
        n_iterations=2,
        dtt=0.01,
        noise_scale=0.0,
        checkpoints=checkpoints,
        seed=42,
    )
    assert out.shape == (3, 4, 10, 10)
    assert np.isfinite(out).all()
    assert (out >= 0).all()


def test_metrics_smoke():
    x = np.arange(100).reshape(10, 10)
    assert dnos(x, bins=16) > 1
    assert dpc(x) > 0
    assert ume(x, bins=16) > 0
