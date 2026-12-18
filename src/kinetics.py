"""Enzyme kinetics models: Michaelis-Menten and reversible inhibition types."""

from __future__ import annotations

import numpy as np
from scipy.optimize import curve_fit


def michaelis_menten(s, vmax, km):
    """v = Vmax * [S] / (Km + [S])"""
    s = np.asarray(s, dtype=float)
    return vmax * s / (km + s)


def competitive(s, vmax, km, i, ki):
    """Competitive inhibition: Km_app = Km * (1 + [I]/Ki), Vmax unchanged."""
    s = np.asarray(s, dtype=float)
    return vmax * s / (km * (1 + i / ki) + s)


def uncompetitive(s, vmax, km, i, ki):
    """Uncompetitive inhibition: both Vmax and Km divided by (1 + [I]/Ki)."""
    s = np.asarray(s, dtype=float)
    alpha_prime = 1 + i / ki
    return (vmax / alpha_prime) * s / (km / alpha_prime + s)


def noncompetitive(s, vmax, km, i, ki):
    """Pure non-competitive inhibition: Vmax divided by (1 + [I]/Ki), Km unchanged."""
    s = np.asarray(s, dtype=float)
    return (vmax / (1 + i / ki)) * s / (km + s)


def mixed(s, vmax, km, i, ki, kii):
    """Mixed inhibition: alpha = 1 + [I]/Ki, alpha' = 1 + [I]/Ki'."""
    s = np.asarray(s, dtype=float)
    alpha = 1 + i / ki
    alpha_prime = 1 + i / kii
    return (vmax / alpha_prime) * s / ((km * alpha / alpha_prime) + s)


def lineweaver_burk(s, v):
    """Return (1/[S], 1/v) for a double-reciprocal plot."""
    s = np.asarray(s, dtype=float)
    v = np.asarray(v, dtype=float)
    return 1.0 / s, 1.0 / v


def kcat(vmax, enzyme_total):
    """Turnover number: kcat = Vmax / [E]t."""
    return vmax / enzyme_total


def catalytic_efficiency(vmax, km, enzyme_total):
    """kcat / Km."""
    return kcat(vmax, enzyme_total) / km


def fit_michaelis_menten(s, v, p0=None):
    """Non-linear least squares fit. Returns (vmax, km), (sd_vmax, sd_km)."""
    s = np.asarray(s, dtype=float)
    v = np.asarray(v, dtype=float)
    if p0 is None:
        p0 = [v.max(), np.median(s)]
    popt, pcov = curve_fit(michaelis_menten, s, v, p0=p0, bounds=(0, np.inf))
    return tuple(popt), tuple(np.sqrt(np.diag(pcov)))


def fit_lineweaver_burk(s, v):
    """Linear regression on 1/v vs 1/[S]. Returns (vmax, km).

    Slope = Km/Vmax, intercept = 1/Vmax. Known to distort the error structure.
    """
    x, y = lineweaver_burk(s, v)
    slope, intercept = np.polyfit(x, y, 1)
    vmax = 1.0 / intercept
    km = slope * vmax
    return vmax, km
