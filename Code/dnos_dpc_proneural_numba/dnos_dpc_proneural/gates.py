from __future__ import annotations

from dataclasses import dataclass, asdict
from typing import Dict, Iterable
import numpy as np


GATE_NAMES = [
    "E_diffusion",
    "E_decay",
    "E_self",
    "N_to_E",
    "A_to_E",
    "N_decay",
    "D_to_N_neighbor",
    "D_cis",
    "D_decay",
    "E_to_D",
    "A_to_D",
    "A_activation",
]


@dataclass(frozen=True)
class Gates:
    E_diffusion: int = 1
    E_decay: int = 1
    E_self: int = 1
    N_to_E: int = 1
    A_to_E: int = 1
    N_decay: int = 1
    D_to_N_neighbor: int = 1
    D_cis: int = 1
    D_decay: int = 1
    E_to_D: int = 1
    A_to_D: int = 1
    A_activation: int = 1

    def as_array(self) -> np.ndarray:
        return np.array([getattr(self, name) for name in GATE_NAMES], dtype=np.int64)

    def asdict(self) -> Dict[str, int]:
        return asdict(self)

    @staticmethod
    def from_array(values: Iterable[int]) -> "Gates":
        values = [int(v) for v in values]
        if len(values) != len(GATE_NAMES):
            raise ValueError(f"Expected {len(GATE_NAMES)} gates, got {len(values)}")
        return Gates(**dict(zip(GATE_NAMES, values)))


WT = Gates()

# Mutants are deliberately explicit and conservative. You can tune these definitions
# to match exactly the experimental knockout convention you want.
EGF_MUTANT = Gates(
    E_diffusion=1,
    E_decay=1,
    E_self=0,
    N_to_E=1,
    A_to_E=0,
    N_decay=1,
    D_to_N_neighbor=1,
    D_cis=1,
    D_decay=1,
    E_to_D=0,
    A_to_D=1,
    A_activation=1,
)

NOTCH_MUTANT = Gates(
    E_diffusion=1,
    E_decay=1,
    E_self=1,
    N_to_E=0,
    A_to_E=1,
    N_decay=0,
    D_to_N_neighbor=0,
    D_cis=0,
    D_decay=1,
    E_to_D=1,
    A_to_D=1,
    A_activation=1,
)

DELTA_MUTANT = Gates(
    E_diffusion=1,
    E_decay=1,
    E_self=1,
    N_to_E=1,
    A_to_E=1,
    N_decay=1,
    D_to_N_neighbor=0,
    D_cis=0,
    D_decay=0,
    E_to_D=0,
    A_to_D=0,
    A_activation=1,
)

EGF_DIFFUSION_DEFICIENT = Gates(
    E_diffusion=0,
    E_decay=1,
    E_self=1,
    N_to_E=1,
    A_to_E=1,
    N_decay=1,
    D_to_N_neighbor=1,
    D_cis=1,
    D_decay=1,
    E_to_D=1,
    A_to_D=1,
    A_activation=1,
)

LATERAL_INHIBITION_DEFICIENT = Gates(
    E_diffusion=1,
    E_decay=1,
    E_self=1,
    N_to_E=1,
    A_to_E=1,
    N_decay=1,
    D_to_N_neighbor=0,
    D_cis=1,
    D_decay=1,
    E_to_D=1,
    A_to_D=1,
    A_activation=1,
)


GENOTYPES: Dict[str, Gates] = {
    "WT": WT,
    "EGF": EGF_MUTANT,
    "Notch": NOTCH_MUTANT,
    "Delta": DELTA_MUTANT,
    "EGF_no_diffusion": EGF_DIFFUSION_DEFICIENT,
    "No_lateral_inhibition": LATERAL_INHIBITION_DEFICIENT,
}
