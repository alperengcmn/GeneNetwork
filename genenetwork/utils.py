"""Shared errors, hashing, serialisation and small numeric helpers."""

from __future__ import annotations

import hashlib
import json
import math
import os
from collections.abc import Iterable, Mapping
from dataclasses import asdict, is_dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd


class GeneNetworkError(Exception):
    """Base class for every error raised on purpose by GeneNetwork."""


class InputError(GeneNetworkError):
    """An input file is missing, unreadable or has an unsupported structure."""


class ConfigError(GeneNetworkError):
    """A configuration value is unknown or out of range."""


class AnalysisError(GeneNetworkError):
    """An analysis is not defined for the supplied data."""


class IncompatibleNetworksError(GeneNetworkError):
    """Networks or evidence types would be combined without an explicit rule."""


class DependencyError(GeneNetworkError):
    """An optional dependency is required but not installed."""


class ExternalServiceError(GeneNetworkError):
    """An external web service failed or returned an unexpected answer."""


def sha256_file(path: Path) -> str:
    """Return the SHA-256 digest of a file."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def utc_timestamp() -> str:
    """Return the current UTC time, or ``SOURCE_DATE_EPOCH`` when it is set."""
    epoch = os.environ.get("SOURCE_DATE_EPOCH")
    fixed = epoch is not None and epoch.isdigit()
    moment = datetime.fromtimestamp(int(epoch or 0), tz=UTC) if fixed else datetime.now(tz=UTC)
    return moment.strftime("%Y-%m-%dT%H:%M:%SZ")


def to_jsonable(value: Any) -> Any:
    """Convert numpy, pandas and dataclass values to strict JSON types.

    NaN and infinity have no JSON representation and become ``null``.
    """
    if value is None or isinstance(value, (bool, str)):
        return value
    if isinstance(value, np.bool_):
        return bool(value)
    if isinstance(value, (int, np.integer)):
        return int(value)
    if isinstance(value, (float, np.floating)):
        number = float(value)
        return number if math.isfinite(number) else None
    if value is pd.NA or value is pd.NaT:
        return None
    if is_dataclass(value) and not isinstance(value, type):
        return to_jsonable(asdict(value))
    if isinstance(value, pd.DataFrame):
        return [to_jsonable(row) for row in value.to_dict(orient="records")]
    if isinstance(value, pd.Series):
        return to_jsonable(value.to_dict())
    if isinstance(value, np.ndarray):
        return [to_jsonable(item) for item in value.tolist()]
    if isinstance(value, Mapping):
        return {str(key): to_jsonable(item) for key, item in value.items()}
    if isinstance(value, (set, frozenset)):
        return [to_jsonable(item) for item in sorted(value, key=str)]
    if isinstance(value, Iterable):
        return [to_jsonable(item) for item in value]
    return str(value)


def dump_json(value: Any, path: Path) -> None:
    """Write strictly valid JSON (no NaN or Infinity tokens)."""
    text = json.dumps(to_jsonable(value), indent=2, ensure_ascii=False, allow_nan=False)
    path.write_text(text + "\n", encoding="utf-8")


def write_table(frame: pd.DataFrame, path: Path) -> None:
    """Write a TSV with a fixed float format so repeated runs are byte-identical."""
    frame.to_csv(path, sep="\t", index=False, float_format="%.10g", na_rep="NA", lineterminator="\n")


def rank_descending(values: pd.Series) -> pd.Series:
    """Competition ranking (1 = largest). Ties share a rank; NaN stays NaN.

    Values are rounded to 12 significant digits first, so that floating point noise
    cannot separate nodes that are mathematically tied.
    """
    rounded = values.map(lambda v: float(f"{v:.12g}") if pd.notna(v) else np.nan).astype(float)
    return rounded.rank(ascending=False, method="min")
