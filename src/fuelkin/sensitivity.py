"""Parameter sensitivity study (Latin hypercube sampling + rank regression).

Every output used here is analytical (closed form or the inhour root), so thousands
of samples are cheap. The input RANGES come from inputs/parameters.yaml and are
illustrative until the author justifies them from the literature.
"""
from dataclasses import replace

import numpy as np
from scipy.stats import qmc, rankdata

from . import coupled, kinetics, thermal
from .params import load_spec, scalar_entries

OUTPUTS = {
    "T_center": "Centerline temperature at base q' (C)",
    "q_melt": "Heat rate at centerline melting (kW/m)",
    "n_eq": "Final relative power after +100 pcm",
    "T_center_final": "Centerline temperature after +100 pcm (C)",
    "period": "Stable period for +100 pcm (s)",
}


def varied_parameters(spec=None):
    """{name: (low, high, dist)} for every parameter that has a range in the YAML."""
    spec = spec or load_spec()
    out = {}
    for name, e in scalar_entries(spec).items():
        if "range" in e:
            lo, hi = e["range"]
            out[name] = (float(lo), float(hi), e.get("dist", "uniform"))
    return out


def sample(varied, n, seed=1):
    """Latin hypercube samples, shape (n, n_params), mapped to each range."""
    u = qmc.LatinHypercube(d=len(varied), seed=seed).random(n)
    X = np.empty_like(u)
    for j, (lo, hi, dist) in enumerate(varied.values()):
        if dist == "loguniform":
            X[:, j] = np.exp(np.log(lo) + u[:, j] * (np.log(hi) - np.log(lo)))
        else:
            X[:, j] = lo + u[:, j] * (hi - lo)
    return X


def evaluate(p, rho_pcm=100.0):
    """All sensitivity outputs for one parameter set."""
    rho = rho_pcm * 1e-5
    n_eq = coupled.steady_state_power(p, rho)
    return {
        "T_center": thermal.fuel_temperatures(p)[3],
        "q_melt": thermal.melting_linear_rate(p) / 1e3,
        "n_eq": n_eq,
        "T_center_final": thermal.fuel_temperatures(p, p.q_lin * n_eq)[3],
        "period": kinetics.inhour_period(p, rho),
    }


def run(p0, n=4000, seed=1, rho_pcm=100.0):
    varied = varied_parameters()
    X = sample(varied, n, seed)
    names = list(varied)
    Y = {k: np.empty(n) for k in OUTPUTS}
    for i in range(n):
        p = replace(p0, **{nm: X[i, j] for j, nm in enumerate(names)})
        for k, v in evaluate(p, rho_pcm).items():
            Y[k][i] = v
    return names, X, Y


def srrc(X, y):
    """Standardized rank regression coefficients and the regression R^2 (on ranks)."""
    Xr = np.column_stack([rankdata(X[:, j]) for j in range(X.shape[1])])
    yr = rankdata(y)
    Xs = (Xr - Xr.mean(0)) / Xr.std(0)
    ys = (yr - yr.mean()) / yr.std()
    coef, *_ = np.linalg.lstsq(Xs, ys, rcond=None)
    r2 = 1.0 - np.sum((ys - Xs @ coef) ** 2) / np.sum(ys ** 2)
    return coef, r2
