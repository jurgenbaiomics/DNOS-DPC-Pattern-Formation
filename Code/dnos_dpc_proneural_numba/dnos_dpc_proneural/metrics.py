from __future__ import annotations

import gzip
import bz2
import lzma
import zlib
from io import BytesIO
from typing import Dict, Iterable, List, Tuple

import numpy as np


def normalize01(x: np.ndarray, eps: float = 1e-12, reference: Tuple[float, float] | None = None) -> np.ndarray:
    x = np.asarray(x, dtype=np.float64)
    if reference is None:
        lo = float(np.nanmin(x))
        hi = float(np.nanmax(x))
    else:
        lo, hi = reference
    if hi - lo < eps:
        return np.zeros_like(x, dtype=np.float64)
    return np.clip((x - lo) / (hi - lo), 0.0, 1.0)


def quantize_uint8(x: np.ndarray, reference: Tuple[float, float] | None = None) -> np.ndarray:
    y = normalize01(x, reference=reference)
    return np.asarray(np.rint(255 * y), dtype=np.uint8)


def quantize_uint16(x: np.ndarray, reference: Tuple[float, float] | None = None) -> np.ndarray:
    y = normalize01(x, reference=reference)
    return np.asarray(np.rint(65535 * y), dtype=np.uint16)


def dnos(x: np.ndarray, bins: int = 512, reference: Tuple[float, float] | None = None) -> int:
    y = normalize01(x, reference=reference)
    idx = np.floor(y * bins).astype(np.int64)
    idx[idx == bins] = bins - 1
    return int(np.unique(idx).size)


def ume(x: np.ndarray, bins: int = 512, reference: Tuple[float, float] | None = None) -> float:
    y = normalize01(x, reference=reference)
    hist, _ = np.histogram(y.ravel(), bins=bins, range=(0.0, 1.0))
    p = hist.astype(np.float64)
    total = p.sum()
    if total <= 0:
        return 0.0
    p /= total
    p = p[p > 0]
    if p.size <= 1:
        return 0.0
    return float(-(p * np.log(p)).sum() / np.log(bins))


def _compress_bytes(raw: bytes, codec: str) -> bytes:
    if codec == "gzip":
        return gzip.compress(raw, compresslevel=9)
    if codec == "zlib":
        return zlib.compress(raw, level=9)
    if codec == "bz2":
        return bz2.compress(raw, compresslevel=9)
    if codec == "lzma":
        return lzma.compress(raw, preset=9)
    raise ValueError(f"Unknown codec: {codec}")


def dpc(x: np.ndarray, codec: str = "gzip", dtype: str = "uint8",
        reference: Tuple[float, float] | None = None) -> float:
    """Compression ratio |compressed(image bytes)| / |raw image bytes|.

    Use as a relative structural-complexity score, not as an absolute complexity law.
    """
    if dtype == "uint8":
        q = quantize_uint8(x, reference=reference)
    elif dtype == "uint16":
        q = quantize_uint16(x, reference=reference)
    else:
        raise ValueError("dtype must be uint8 or uint16")

    raw = q.tobytes(order="C")
    if len(raw) == 0:
        return 0.0
    comp = _compress_bytes(raw, codec)
    return float(len(comp) / len(raw))


def multichannel_image(channels: Iterable[np.ndarray]) -> np.ndarray:
    """Stack channels as a 3-D array (C,H,W) for DPC/DNOS on full signalling state."""
    arr = [np.asarray(c, dtype=np.float64) for c in channels]
    return np.stack(arr, axis=0)


def compute_basic_metrics(x: np.ndarray, bins: int = 512, codec: str = "gzip",
                          dtype: str = "uint8",
                          reference: Tuple[float, float] | None = None) -> Dict[str, float]:
    return {
        "dnos": float(dnos(x, bins=bins, reference=reference)),
        "dpc": float(dpc(x, codec=codec, dtype=dtype, reference=reference)),
        "ume": float(ume(x, bins=bins, reference=reference)),
    }


def histogram_conditioned_dpc(
    x: np.ndarray,
    n_surrogates: int = 32,
    rng: np.random.Generator | None = None,
    codec: str = "gzip",
    dtype: str = "uint8",
    reference: Tuple[float, float] | None = None,
) -> Dict[str, float]:
    """Arrangement-specific DPC using histogram-preserving pixel permutations.

    Returns raw DPC, median permuted DPC, difference, ratio, and z-score.
    """
    if rng is None:
        rng = np.random.default_rng(0)

    x = np.asarray(x)
    raw_dpc = dpc(x, codec=codec, dtype=dtype, reference=reference)

    flat = x.ravel().copy()
    sur = np.empty(n_surrogates, dtype=np.float64)
    shape = x.shape
    for k in range(n_surrogates):
        perm = rng.permutation(flat).reshape(shape)
        sur[k] = dpc(perm, codec=codec, dtype=dtype, reference=reference)

    med = float(np.median(sur))
    mean = float(np.mean(sur))
    std = float(np.std(sur, ddof=1)) if n_surrogates > 1 else 0.0
    return {
        "dpc_raw": float(raw_dpc),
        "dpc_perm_median": med,
        "dpc_arr_diff": float(raw_dpc - med),
        "dpc_arr_ratio": float(raw_dpc / med) if med > 0 else np.nan,
        "dpc_arr_z": float((raw_dpc - mean) / std) if std > 0 else 0.0,
        "dpc_perm_mean": mean,
        "dpc_perm_sd": std,
    }


def robust_minmax(values: np.ndarray, q_low: float = 0.01, q_high: float = 0.99) -> Tuple[float, float]:
    values = np.asarray(values, dtype=np.float64)
    values = values[np.isfinite(values)]
    if values.size == 0:
        return 0.0, 1.0
    lo, hi = np.quantile(values, [q_low, q_high])
    if hi <= lo:
        lo = float(values.min())
        hi = float(values.max())
    if hi <= lo:
        hi = lo + 1.0
    return float(lo), float(hi)
