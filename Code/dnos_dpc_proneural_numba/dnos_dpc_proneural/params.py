from __future__ import annotations

from dataclasses import dataclass, asdict
from typing import Dict, Iterable
import numpy as np


PARAMETER_NAMES = [
    "dx",        # X[0]
    "dt_neigh", # X[1], coefficient for neighbour Delta -> Notch
    "A0",        # X[2]
    "ke",        # X[3]
    "de",        # X[4]
    "ee",        # X[5]
    "ne",        # X[6]
    "ae",        # X[7]
    "kn",        # X[8]
    "dc",        # X[9]
    "kd",        # X[10]
    "ed",        # X[11]
    "ad",        # X[12]
    "ea",        # X[13]
]


@dataclass(frozen=True)
class Params:
    dx: float = 2.0
    dt_neigh: float = 0.25
    A0: float = 1.0
    ke: float = 1.0
    de: float = 1.0
    ee: float = 0.2
    ne: float = 1.0
    ae: float = 1.0
    kn: float = 1.0
    dc: float = 0.45
    kd: float = 1.0
    ed: float = 1.0
    ad: float = 1.0
    ea: float = 10.0

    def as_array(self) -> np.ndarray:
        return np.array([getattr(self, name) for name in PARAMETER_NAMES], dtype=np.float64)

    def asdict(self) -> Dict[str, float]:
        return asdict(self)

    @staticmethod
    def from_array(values: Iterable[float]) -> "Params":
        values = list(values)
        if len(values) != len(PARAMETER_NAMES):
            raise ValueError(f"Expected {len(PARAMETER_NAMES)} values, got {len(values)}")
        return Params(**dict(zip(PARAMETER_NAMES, values)))


DEFAULT_PARAMS = Params()


def sample_params(rng: np.random.Generator, design: str = "set_c") -> Params:
    """Sample one parameter set.

    `set_c` follows the common biological-proneural configuration used for expansion:
    fixed de/ed/A0/ad/kn/ke/kd/ea, with variable ne/ee/ae/dt_neigh/dc.
    `broad` samples all biochemical coefficients broadly in [0, 1] except ea in [0, 10].
    """
    if design == "set_c":
        return Params(
            dx=2.0,
            dt_neigh=float(rng.uniform(0.0, 0.5)),
            A0=1.0,
            ke=1.0,
            de=1.0,
            ee=float(rng.uniform(0.0, 0.4)),
            ne=float(rng.uniform(0.0, 2.0)),
            ae=float(rng.uniform(0.0, 2.0)),
            kn=1.0,
            dc=float(rng.uniform(0.0, 0.5)),
            kd=1.0,
            ed=1.0,
            ad=1.0,
            ea=10.0,
        )
    if design == "broad":
        return Params(
            dx=2.0,
            dt_neigh=float(rng.uniform(0.0, 1.0)),
            A0=float(rng.uniform(0.0, 1.0)),
            ke=float(rng.uniform(0.0, 1.0)),
            de=float(rng.uniform(0.0, 1.0)),
            ee=float(rng.uniform(0.0, 1.0)),
            ne=float(rng.uniform(0.0, 1.0)),
            ae=float(rng.uniform(0.0, 1.0)),
            kn=float(rng.uniform(0.0, 1.0)),
            dc=float(rng.uniform(0.0, 1.0)),
            kd=float(rng.uniform(0.0, 1.0)),
            ed=float(rng.uniform(0.0, 1.0)),
            ad=float(rng.uniform(0.0, 1.0)),
            ea=float(rng.uniform(0.0, 10.0)),
        )
    raise ValueError(f"Unknown parameter design: {design}")
