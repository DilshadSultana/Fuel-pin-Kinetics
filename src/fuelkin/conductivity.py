"""Temperature-dependent UO2 conductivity (Fink 2000, unirradiated, 95 % dense).

The formula was checked against secondary sources, not the original paper.
"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from . import thermal


def k_fink(T_C):
    """Thermal conductivity in W/(m K) at temperature T_C (degC)."""
    t = (np.asarray(T_C, dtype=float) + 273.15) / 1000.0
    return 100.0 / (7.5408 + 17.692 * t + 3.6142 * t**2) + 6400.0 / t**2.5 * np.exp(-16.35 / t)


def centerline_temperature(p, q_lin=None):
    """Centerline temperature (degC): solve integral of k dT from surface = q'/(4 pi)."""
    q = p.q_lin if q_lin is None else q_lin
    T_s = thermal.fuel_temperatures(p, q)[2]
    target = q / (4 * np.pi)
    return brentq(lambda T: quad(k_fink, T_s, T)[0] - target, T_s, 10000.0)


def melting_linear_rate(p):
    """Linear heat rate (W/m) at which the centerline reaches T_melt."""
    return brentq(lambda q: centerline_temperature(p, q) - p.T_melt, 1e3, 3e5)
