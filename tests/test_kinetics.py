import numpy as np

from fuelkin.params import load_params
from fuelkin import kinetics

p = load_params()


def test_total_beta():
    assert abs(p.beta - 0.006502) < 1e-9


def test_equilibrium_stays_put():
    sol = kinetics.solve_step(p, 0.0, 50.0)
    assert np.allclose(sol.y[0], 1.0, atol=1e-6)


def test_prompt_jump_matches_formula():
    rho = 100e-5
    t = np.array([0.0, 0.02])
    sol = kinetics.solve_step(p, rho, 0.02, t_eval=t)
    assert abs(sol.y[0, -1] - kinetics.prompt_jump(p, rho)) / kinetics.prompt_jump(p, rho) < 1e-3


def test_late_time_period_matches_inhour():
    rho = 100e-5
    t = np.linspace(0, 200, 4001)
    sol = kinetics.solve_step(p, rho, 200.0, t_eval=t, rtol=1e-10, atol=1e-12)
    fit = kinetics.fitted_period(sol.t, sol.y[0], 150.0)
    exact = kinetics.inhour_period(p, rho)
    assert abs(fit - exact) / exact < 0.003


def test_negative_step_decays():
    sol = kinetics.solve_step(p, -100e-5, 60.0)
    assert sol.y[0, -1] < 1.0
