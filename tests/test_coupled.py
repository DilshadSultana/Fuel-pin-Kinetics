import numpy as np

from fuelkin.params import load_params
from fuelkin import coupled

p = load_params()


def test_no_step_no_change():
    sol = coupled.solve_coupled(p, 0.0, 100.0)
    assert np.allclose(sol.y[0], 1.0, atol=1e-6)


def test_long_time_power_matches_closed_form():
    rho = 100e-5
    sol = coupled.solve_coupled(p, rho, 400.0)
    assert abs(sol.y[0, -1] - coupled.steady_state_power(p, rho)) < 1e-3


def test_feedback_cancels_inserted_reactivity():
    rho = 100e-5
    sol = coupled.solve_coupled(p, rho, 400.0)
    assert abs(coupled.net_reactivity(p, sol, rho)[-1]) < 2e-5   # under 2 pcm after 400 s


def test_stronger_feedback_gives_smaller_power_rise():
    from dataclasses import replace
    weak = coupled.steady_state_power(replace(p, alpha_T=-1.5e-5), 100e-5)
    strong = coupled.steady_state_power(replace(p, alpha_T=-4.0e-5), 100e-5)
    assert weak > strong > 1.0
