"""Part B: six-group point kinetics.

dn/dt   = ((rho - beta)/Lambda) n + sum(lam_i C_i)
dC_i/dt = (beta_i/Lambda) n - lam_i C_i
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def initial_state(p):
    """Zero-reactivity equilibrium: n = 1 and dC_i/dt = 0."""
    return np.concatenate(([1.0], p.beta_i_eff / (p.lam_i * p.Lambda)))


def rhs(t, y, rho, p):
    n, C = y[0], y[1:7]
    beta_i = p.beta_i_eff
    dn = ((rho - p.beta) / p.Lambda) * n + np.sum(p.lam_i * C)
    dC = (beta_i / p.Lambda) * n - p.lam_i * C
    return np.concatenate(([dn], dC))


def solve_checked(fun, t_span, y0, args=(), t_eval=None, rtol=1e-8, atol=1e-10):
    """solve_ivp with the stiff Radau method; fail loudly on solver failure or NaN/inf."""
    sol = solve_ivp(fun, t_span, y0, args=args, method="Radau",
                    t_eval=t_eval, rtol=rtol, atol=atol)
    if not sol.success:
        raise RuntimeError(f"ODE integration failed: {sol.message}")
    if not np.all(np.isfinite(sol.y)):
        raise FloatingPointError("ODE integration returned non-finite values")
    return sol


def solve_step(p, rho, t_end, t_eval=None, **kw):
    """Constant-reactivity step from equilibrium."""
    return solve_checked(rhs, (0.0, t_end), initial_state(p), args=(rho, p),
                         t_eval=t_eval, **kw)


def prompt_jump(p, rho):
    """Prompt-jump estimate n(0+)/n(0-) = beta/(beta - rho), valid for 0 < rho < beta."""
    if not 0 < rho < p.beta:
        raise ValueError("prompt-jump formula needs 0 < rho < beta")
    return p.beta / (p.beta - rho)


def inhour_period(p, rho):
    """Stable reactor period (s) for a positive step, from the inhour equation.

    rho = w*Lambda + sum(beta_i * w / (w + lam_i)), positive root w, period = 1/w.
    This is an independent analytical result for the same model.
    """
    if rho <= 0:
        raise ValueError("inhour_period is implemented for rho > 0")
    b, lam = p.beta_i_eff, p.lam_i
    f = lambda w: w * p.Lambda + np.sum(b * w / (w + lam)) - rho
    w = brentq(f, 1e-12, rho / p.Lambda + 1.0)
    return 1.0 / w


def fitted_period(t, n, t_start):
    """Period from a straight-line fit of ln(n) for t >= t_start."""
    m = t >= t_start
    slope = np.polyfit(t[m], np.log(n[m]), 1)[0]
    if slope <= 0:
        raise ValueError("late-time growth rate is not positive")
    return 1.0 / slope
