import numpy as np

from fuelkin.params import load_params
from fuelkin import sensitivity, thermal

p = load_params()


def test_same_seed_same_result():
    _, X1, Y1 = sensitivity.run(p, n=200, seed=7)
    _, X2, Y2 = sensitivity.run(p, n=200, seed=7)
    assert np.array_equal(X1, X2) and np.array_equal(Y1["q_melt"], Y2["q_melt"])


def test_outputs_are_finite_and_in_range():
    _, _, Y = sensitivity.run(p, n=200, seed=3)
    assert all(np.all(np.isfinite(v)) for v in Y.values())
    assert np.all(Y["n_eq"] > 1.0)
    assert np.all(Y["q_melt"] > 0)


def test_base_evaluation_matches_direct_calls():
    out = sensitivity.evaluate(p)
    assert abs(out["T_center"] - thermal.fuel_temperatures(p)[3]) < 1e-12


def test_srrc_recovers_a_known_monotone_dependence():
    rng = np.random.default_rng(0)
    X = rng.random((500, 3))
    y = 3 * X[:, 0] - 1 * X[:, 1] + 0.01 * rng.random(500)
    coef, r2 = sensitivity.srrc(X, y)
    assert coef[0] > 0.9 and coef[1] < -0.2 and abs(coef[2]) < 0.1 and r2 > 0.95
