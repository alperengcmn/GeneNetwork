import pytest
import yaml

from genenetwork.config import Config, load_config
from genenetwork.utils import ConfigError


def test_default_file_equals_the_code_defaults():
    assert load_config().to_dict() == Config().to_dict()


def test_file_overrides_defaults(write):
    config = load_config(
        write("c.yaml", "seed: 7\nnetwork: {confidence: 1}\nhubs: {top_n: null, top_fraction: 0.1}\n")
    )
    assert config.seed == 7
    assert config.network.confidence == 1.0
    assert isinstance(config.network.confidence, float)
    assert config.hubs.top_n is None


@pytest.mark.parametrize(
    "text",
    [
        "sed: 1", "network: {foo: 1}", "network: 3", "seed: true", "seed: x", "seed: -1", "threads: 0",
        "[1, 2]", "a: [", "network: {interaction_types: pp}", "network: {interaction_types: [1]}",
        "communities: {algorithm: magic}", "output: {figure_formats: [bmp]}", "output: {dpi: 1}",
        "coexpression: {threshold: high}", "centrality: {metrics: [fame]}",
    ],
)  # fmt: skip
def test_invalid_files(write, text):
    with pytest.raises(ConfigError):
        load_config(write("c.yaml", text))


def test_missing_and_empty_file(tmp_path, write):
    with pytest.raises(ConfigError, match="not found"):
        load_config(tmp_path / "x.yaml")
    assert load_config(write("c.yaml", "")).seed == 42


def test_configuration_round_trip(write):
    config = Config(seed=5)
    assert load_config(write("c.yaml", yaml.safe_dump(config.to_dict()))).to_dict() == config.to_dict()
