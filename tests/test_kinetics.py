import numpy as np
import pytest

from src import kinetics as k


def test_half_vmax_at_km():
    assert k.michaelis_menten(5.0, vmax=100, km=5.0) == pytest.approx(50.0)


def test_competitive_raises_apparent_km_only():
    s = np.array([1e6])  # saturating [S]
    assert k.competitive(s, 100, 5, i=10, ki=2)[0] == pytest.approx(100, rel=1e-3)
    # at [S] = Km_app the rate is Vmax/2
    km_app = 5 * (1 + 10 / 2)
    assert k.competitive(km_app, 100, 5, 10, 2) == pytest.approx(50.0)


def test_noncompetitive_lowers_vmax_keeps_km():
    vmax_app = 100 / (1 + 10 / 2)
    assert k.noncompetitive(5.0, 100, 5, 10, 2) == pytest.approx(vmax_app / 2)


def test_uncompetitive_lowers_both():
    a = 1 + 10 / 2
    assert k.uncompetitive(5 / a, 100, 5, 10, 2) == pytest.approx(100 / a / 2)


def test_mixed_reduces_to_competitive_when_kii_is_huge():
    s = np.linspace(0.5, 20, 10)
    assert np.allclose(k.mixed(s, 100, 5, 10, 2, 1e12), k.competitive(s, 100, 5, 10, 2))


def test_fit_recovers_parameters():
    rng = np.random.default_rng(0)
    s = np.linspace(0.5, 50, 20)
    v = k.michaelis_menten(s, 120, 8) + rng.normal(0, 1.0, s.size)
    (vmax, km), _ = k.fit_michaelis_menten(s, v)
    assert vmax == pytest.approx(120, rel=0.05)
    assert km == pytest.approx(8, rel=0.1)
