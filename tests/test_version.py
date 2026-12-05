from importlib.metadata import version

import edrixs


def test_version_matches_distribution_metadata():
    assert edrixs.__version__ == version("edrixs")
