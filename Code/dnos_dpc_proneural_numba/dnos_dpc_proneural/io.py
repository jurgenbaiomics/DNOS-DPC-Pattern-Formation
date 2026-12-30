from __future__ import annotations

from pathlib import Path
import json
from typing import Any, Dict

import numpy as np
import pandas as pd


def ensure_dir(path: str | Path) -> Path:
    p = Path(path)
    p.mkdir(parents=True, exist_ok=True)
    return p


def write_json(path: str | Path, obj: Dict[str, Any]) -> None:
    path = Path(path)
    path.write_text(json.dumps(obj, indent=2, sort_keys=True))


def read_json(path: str | Path) -> Dict[str, Any]:
    return json.loads(Path(path).read_text())


def save_npz(path: str | Path, **arrays: np.ndarray) -> None:
    np.savez_compressed(Path(path), **arrays)


def load_npz(path: str | Path):
    return np.load(Path(path), allow_pickle=False)


def save_csv(path: str | Path, df: pd.DataFrame) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False)
