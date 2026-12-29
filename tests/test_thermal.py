import numpy as np
from dataclasses import replace

from fuelkin.params import load_params
from fuelkin import thermal

p = load_params()


def test_base_centerline():
    assert abs(thermal.fuel_temperatures(p)[3] - 1013.6) < 0.1


def test_matches_independent_finite_volume():
    T_c, T_s = thermal.centerline_fv(p)
    _, _, T_fs, T_center = thermal.fuel_temperatures(p)
    assert abs(T_c - T_center) < 0.01
    assert abs(T_s - T_fs) < 0.01


def test_energy_balance_at_every_interface():
    # Heat crossing each layer must equal the linear heat rate q'.
    T_cs, T_ci, T_fs, _ = thermal.fuel_temperatures(p)
    q = p.q_lin
    film = (T_cs - p.T_cool) * 2 * np.pi * p.R_co * p.h
    clad = (T_ci - T_cs) * 2 * np.pi * p.k_c / np.log(p.R_co / p.R_ci)
    gap = (T_fs - T_ci) * 2 * np.pi * p.k_g / np.log(p.R_ci / p.R_f)
    for flow in (film, clad, gap):
        assert abs(flow - q) / q < 1e-12


def test_melting_rate_closed_form_matches_temperature():
    q_melt = thermal.melting_linear_rate(p)
    assert abs(thermal.fuel_temperatures(p, q_melt)[3] - p.T_melt) < 1e-6
    assert abs(q_melt / 1e3 - 64.7) < 0.1


def test_better_gap_conductance_lowers_centerline():
    hot = thermal.fuel_temperatures(replace(p, k_g=0.15))[3]
    cold = thermal.fuel_temperatures(replace(p, k_g=0.6))[3]
    assert hot > cold
