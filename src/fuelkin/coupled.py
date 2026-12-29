"""Part C: point kinetics coupled to one lumped fuel temperature (Doppler feedback).

C_th dT_f/dt = q' n - (T_f - T_cool)/R_th
rho_net      = rho_ext + alpha_T (T_f - T_f0)
"""
import numpy as np

from . import kinetics, thermal


def lumped_parameters(p):
    """Return (R_th [K m/W], C_th [J/(m K)], T_f0 [degC]) from the Part A model."""
    R_th = thermal.average_fuel_resistance(p)
    C_th = p.rho_f * p.cp_f * np.pi * p.R_f ** 2
    T_f0 = p.T_cool + p.q_lin * R_th
    return R_th, C_th, T_f0


def rhs_fb(t, y, rho_ext, p, R_th, C_th, T_f0):
    n, C, T_f = y[0], y[1:7], y[7]
    rho_net = rho_ext + p.alpha_T * (T_f - T_f0)
    dn = ((rho_net - p.beta) / p.Lambda) * n + np.sum(p.lam_i * C)
    dC = (p.beta_i_eff / p.Lambda) * n - p.lam_i * C
    dT = (p.q_lin * n - (T_f - p.T_cool) / R_th) / C_th
    return np.concatenate(([dn], dC, [dT]))


def solve_coupled(p, rho_ext, t_end, t_eval=None, **kw):
    R_th, C_th, T_f0 = lumped_parameters(p)
    y0 = np.concatenate((kinetics.initial_state(p), [T_f0]))
    return kinetics.solve_checked(rhs_fb, (0.0, t_end), y0,
                                  args=(rho_ext, p, R_th, C_th, T_f0),
                                  t_eval=t_eval, **kw)


def net_reactivity(p, sol, rho_ext):
    """Net reactivity along a coupled solution (dimensionless)."""
    _, _, T_f0 = lumped_parameters(p)
    return rho_ext + p.alpha_T * (sol.y[7] - T_f0)


def steady_state_power(p, rho_ext):
    """Closed-form final relative power: feedback cancels rho_ext at steady state."""
    R_th, _, _ = lumped_parameters(p)
    return 1.0 + (-rho_ext / p.alpha_T) / (p.q_lin * R_th)
