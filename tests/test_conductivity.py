import numpy as np
from scipy.integrate import solve_ivp

from fuelkin import conductivity as c, thermal
from fuelkin.params import load_params

p = load_params()


def test_matches_independent_ode_integration():
    # dT/dr = -q_vol r / (2 k(T)), integrated from the pellet surface to the center
    q_vol = p.q_lin / (np.pi * p.R_f**2)
    T_s = thermal.fuel_temperatures(p)[2]
    sol = solve_ivp(lambda r, T: -q_vol * r / (2 * c.k_fink(T)), (p.R_f, 0.0), [T_s],
                    rtol=1e-10, atol=1e-10)
    assert abs(sol.y[0, -1] - c.centerline_temperature(p)) < 1e-4


def test_melting_rate_reaches_melting_temperature():
    q = c.melting_linear_rate(p)
    assert abs(c.centerline_temperature(p, q) - p.T_melt) < 1e-4
