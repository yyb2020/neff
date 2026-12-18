"""pytest entry point: runs the synthetic self-test (known truth). python -m pytest tests/ or neff selftest."""
from neff.selftest import selftest


def test_selftest():
    assert selftest(verbose=False)
