"""Part A: steady-state radial conduction through pellet, gap, cladding and coolant film.

Assumptions: uniform volumetric heat generation in the pellet, constant
conductivities, no heat generation in gap or cladding, fixed coolant temperature.
The model is linear in q', so every temperature rise is proportional to q'.
"""
import numpy as np


def fuel_temperatures(p, q_lin=None):
    """Return (T_cladding_outer, T_cladding_inner, T_fuel_surface, T_centerline) in degC."""
    q = p.q_lin if q_lin is None else q_lin
    if not np.isfinite(q) or q <= 0:
        raise ValueError("q_lin must be finite and positive (W/m)")
    T_cs = p.T_cool + q / (2 * np.pi * p.R_co * p.h)
    T_ci = T_cs + q * np.log(p.R_co / p.R_ci) / (2 * np.pi * p.k_c)
    T_fs = T_ci + q * np.log(p.R_ci / p.R_f) / (2 * np.pi * p.k_g)
    T_c = T_fs + q / (4 * np.pi * p.k_f)
    return T_cs, T_ci, T_fs, T_c


def center_resistance(p):
    """Thermal resistance from coolant to fuel centerline, K per (W/m)."""
    return (fuel_temperatures(p, 1.0)[3] - p.T_cool)


def average_fuel_resistance(p):
    """Thermal resistance from coolant to the volume-average fuel temperature, K per (W/m).

    The average of the parabolic pellet profile sits q'/(8 pi k_f) above the pellet surface.
    """
    T_fs = fuel_temperatures(p, 1.0)[2]
    return (T_fs - p.T_cool) + 1.0 / (8 * np.pi * p.k_f)


def melting_linear_rate(p):
    """Linear heat rate (W/m) at which the model centerline reaches T_melt.

    Because the model is linear in q', this is a closed form and needs no sweep.
    """
    return (p.T_melt - p.T_cool) / center_resistance(p)


def radial_profile(p, q_lin=None, n_f=60, n_g=20, n_c=20):
    """Temperature profile in each region. Returns dict of (r [m], T [degC]) pairs."""
    q = p.q_lin if q_lin is None else q_lin
    _, T_ci, T_fs, _ = fuel_temperatures(p, q)
    r_f = np.linspace(0, p.R_f, n_f)
    r_g = np.linspace(p.R_f, p.R_ci, n_g)
    r_c = np.linspace(p.R_ci, p.R_co, n_c)
    return {
        "fuel": (r_f, T_fs + q / (4 * np.pi * p.k_f) * (1 - (r_f / p.R_f) ** 2)),
        "gap": (r_g, T_fs - q * np.log(r_g / p.R_f) / (2 * np.pi * p.k_g)),
        "clad": (r_c, T_ci - q * np.log(r_c / p.R_ci) / (2 * np.pi * p.k_c)),
    }


def centerline_fv(p, q_lin=None, n=400):
    """Independent finite-volume solution of the pellet conduction problem.

    The gap, cladding and film are lumped into one series resistance at the pellet
    surface. Returns (T_centerline, T_surface) in degC. Used to cross-check the
    analytical solution; it solves the same model, so this is verification, not validation.
    """
    q = p.q_lin if q_lin is None else q_lin
    r = np.linspace(0, p.R_f, n + 1)
    dr = r[1] - r[0]
    q_vol = q / (np.pi * p.R_f ** 2)
    R_out = (np.log(p.R_ci / p.R_f) / (2 * np.pi * p.k_g)
             + np.log(p.R_co / p.R_ci) / (2 * np.pi * p.k_c)
             + 1.0 / (2 * np.pi * p.R_co * p.h))
    r_face = 0.5 * (r[:-1] + r[1:])
    G = 2 * np.pi * r_face * p.k_f / dr          # conductance between node i and i+1
    A = np.zeros((n + 1, n + 1))
    b = np.zeros(n + 1)
    for i in range(n + 1):
        if i == 0:
            vol = np.pi * (dr / 2) ** 2
        elif i == n:
            vol = np.pi * (p.R_f ** 2 - (p.R_f - dr / 2) ** 2)
        else:
            vol = np.pi * ((r[i] + dr / 2) ** 2 - (r[i] - dr / 2) ** 2)
        b[i] = q_vol * vol
        if i > 0:
            A[i, i] += G[i - 1]
            A[i, i - 1] -= G[i - 1]
        if i < n:
            A[i, i] += G[i]
            A[i, i + 1] -= G[i]
    A[n, n] += 1.0 / R_out
    b[n] += p.T_cool / R_out
    T = np.linalg.solve(A, b)
    return T[0], T[-1]
