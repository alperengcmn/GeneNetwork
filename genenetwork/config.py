"""Typed configuration loaded from YAML."""

from __future__ import annotations

import types
import typing
from collections.abc import Mapping
from dataclasses import asdict, dataclass, field, fields, is_dataclass
from importlib import resources
from pathlib import Path
from typing import Any

import yaml

from genenetwork.centrality import parse_metrics
from genenetwork.coexpression import CoexpressionConfig
from genenetwork.communities import ALGORITHMS
from genenetwork.network_builder import BuildConfig
from genenetwork.robustness import RobustnessConfig
from genenetwork.statistics import DEFAULT_PATH_LIMIT
from genenetwork.utils import ConfigError


@dataclass
class StatisticsConfig:
    """Options of the network statistics."""

    path_limit: int = DEFAULT_PATH_LIMIT


@dataclass
class CentralityConfig:
    """Options of the centrality analysis."""

    metrics: list[str] = field(default_factory=lambda: ["all"])
    betweenness_samples: int | None = None
    damping: float = 0.85


@dataclass
class HubConfig:
    """Options of the hub ranking."""

    metrics: list[str] = field(default_factory=lambda: ["degree", "betweenness", "eigenvector"])
    top_n: int | None = 10
    top_fraction: float | None = None
    min_degree: int = 2


@dataclass
class CommunityConfig:
    """Options of community detection."""

    algorithm: str = "louvain"
    resolution: float = 1.0
    runs: int = 10


@dataclass
class EnrichmentConfig:
    """Options of the over-representation analysis."""

    correction: str = "bh"
    alpha: float = 0.05
    min_term_size: int = 3
    max_term_size: int = 500
    scope: str = "all"
    min_module_size: int = 3


@dataclass
class OutputConfig:
    """Figure options."""

    figure_formats: list[str] = field(default_factory=lambda: ["png", "svg"])
    dpi: int = 300
    interactive: bool = True


@dataclass
class Config:
    """Complete configuration of an analysis."""

    seed: int = 42
    threads: int = 1
    network: BuildConfig = field(default_factory=BuildConfig)
    statistics: StatisticsConfig = field(default_factory=StatisticsConfig)
    centrality: CentralityConfig = field(default_factory=CentralityConfig)
    hubs: HubConfig = field(default_factory=HubConfig)
    communities: CommunityConfig = field(default_factory=CommunityConfig)
    coexpression: CoexpressionConfig = field(default_factory=CoexpressionConfig)
    robustness: RobustnessConfig = field(default_factory=RobustnessConfig)
    enrichment: EnrichmentConfig = field(default_factory=EnrichmentConfig)
    output: OutputConfig = field(default_factory=OutputConfig)

    def validate(self) -> None:
        """Check values that can be checked without data."""
        if self.seed < 0:
            raise ConfigError("seed must not be negative.")
        if self.threads < 1:
            raise ConfigError("threads must be at least 1.")
        self.network.validate()
        self.coexpression.validate()
        self.robustness.validate()
        parse_metrics(self.centrality.metrics)
        parse_metrics(self.hubs.metrics)
        if self.communities.algorithm not in ALGORITHMS:
            raise ConfigError(f"communities.algorithm must be one of {', '.join(ALGORITHMS)}.")
        unknown = set(self.output.figure_formats) - {"png", "svg", "pdf"}
        if unknown:
            raise ConfigError(f"Unknown figure formats: {', '.join(sorted(unknown))}.")
        if not 50 <= self.output.dpi <= 1200:
            raise ConfigError("output.dpi must be between 50 and 1200.")

    def to_dict(self) -> dict[str, Any]:
        """Return plain nested dictionaries."""
        return asdict(self)


def _check(value: Any, expected: Any, name: str) -> Any:
    """Check a YAML value against a type annotation; integers are accepted as floats."""
    options = typing.get_args(expected) if isinstance(expected, types.UnionType) else (expected,)
    for option in options:
        if option is type(None):
            if value is None:
                return None
        elif typing.get_origin(option) is list:
            if isinstance(value, list) and all(isinstance(item, str) for item in value):
                return list(value)
        elif option is float:
            if isinstance(value, (int, float)) and not isinstance(value, bool):
                return float(value)
        elif option is int:
            if isinstance(value, int) and not isinstance(value, bool):
                return value
        elif isinstance(value, option):
            return value
    raise ConfigError(f"{name}: {value!r} has the wrong type (expected {expected}).")


def _apply(target: Any, values: Mapping[str, Any], prefix: str = "") -> None:
    hints = typing.get_type_hints(type(target))
    known = {item.name for item in fields(target)}
    for key, value in values.items():
        name = f"{prefix}{key}"
        if key not in known:
            raise ConfigError(f"Unknown configuration key {name!r}.")
        current = getattr(target, key)
        if is_dataclass(current):
            if not isinstance(value, Mapping):
                raise ConfigError(f"{name} must be a section with keys.")
            _apply(current, value, f"{name}.")
        else:
            setattr(target, key, _check(value, hints[key], name))


def load_config(path: str | Path | None = None) -> Config:
    """Return the defaults, updated with a YAML file when one is given."""
    config = Config()
    texts = [resources.files("genenetwork").joinpath("default.yaml").read_text("utf-8")]
    if path is not None:
        file = Path(path)
        if not file.is_file():
            raise ConfigError(f"Configuration file not found: {file}")
        texts.append(file.read_text("utf-8"))
    for text in texts:
        try:
            data = yaml.safe_load(text) or {}
        except yaml.YAMLError as exc:
            raise ConfigError(f"Invalid YAML: {exc}") from exc
        if not isinstance(data, Mapping):
            raise ConfigError("The configuration must be a mapping.")
        _apply(config, data)
    config.validate()
    return config
