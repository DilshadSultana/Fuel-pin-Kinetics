"""Reproduce every number and figure in the project.

Usage (from the repository root):
    python -m pip install -e .
    python scripts/run_all.py

Writes figures to results/figures/, and numbers to results/baseline.json,
results/input_table.md, results/sensitivity_summary.md and results/sensitivity_samples.csv.
"""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from fuelkin import conductivity, coupled, kinetics, sensitivity, thermal
from fuelkin.params import load_params, load_spec, scalar_entries

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
FIG = RES / "figures"
FIG.mkdir(parents=True, exist_ok=True)

p = load_params()
spec = load_spec()
out = {}

# ------------------------------------------------------------------ input table
rows = ["| Parameter | Value | Unit | Status | Source / note |", "|---|---:|---|---|---|"]
for name, e in scalar_entries(spec).items():
    rows.append(f"| `{name}` | {float(e['value']):g} | {e['unit']} | {e['status']} | {e['source']} |")
g = spec["delayed_neutron_groups"]
rows.append(f"| `beta_i`, `lam_i` | six groups | 1 and 1/s | {g['status']} | {' '.join(g['source'].split())} |")
(RES / "input_table.md").write_text("\n".join(rows) + "\n", encoding="utf-8")

# ------------------------------------------------------------------ Part A
T_cs, T_ci, T_fs, T_c = thermal.fuel_temperatures(p)
q_melt = thermal.melting_linear_rate(p)
T_c_fv, T_s_fv = thermal.centerline_fv(p)
out["A"] = {
    "T_clad_outer_C": T_cs, "T_clad_inner_C": T_ci, "T_fuel_surface_C": T_fs,
    "T_centerline_C": T_c, "difference_to_melting_K": p.T_melt - T_c,
    "q_melt_kW_per_m": q_melt / 1e3,
    "verification": {"centerline_finite_volume_C": T_c_fv,
                     "abs_difference_C": abs(T_c_fv - T_c)},
}

prof = thermal.radial_profile(p)
fig, ax = plt.subplots(figsize=(7.2, 4.5))
for key, label in (("fuel", "UO$_2$ fuel"), ("gap", "Helium gap"), ("clad", "Zircaloy cladding")):
    r, T = prof[key]
    ax.plot(r * 1e3, T, label=label)
ax.axhline(p.T_cool, ls="--", color="gray", label="Bulk coolant")
ax.set_xlabel("Radial position, r (mm)")
ax.set_ylabel("Temperature ($^\\circ$C)")
ax.set_title("Steady-state radial temperature distribution")
ax.legend(); ax.grid(True, alpha=0.3)
fig.tight_layout(); fig.savefig(FIG / "fig1_radial_profile.png", dpi=200); plt.close(fig)

q_range = np.linspace(10e3, 80e3, 100)
Tc_curve = [thermal.fuel_temperatures(p, q)[3] for q in q_range]
fig, ax = plt.subplots(figsize=(7.2, 4.5))
ax.plot(q_range / 1e3, Tc_curve, label="Fuel centerline")
ax.axhline(p.T_melt, color="red", ls="--", label="UO$_2$ melting temperature (input)")
ax.axvline(q_melt / 1e3, color="0.35", ls=":", label=f"Intersection: {q_melt/1e3:.1f} kW/m")
ax.set_xlabel("Linear heat rate, q$'$ (kW/m)")
ax.set_ylabel("Fuel centerline temperature ($^\\circ$C)")
ax.set_title("Centerline temperature versus linear heat rate")
ax.legend(); ax.grid(True, alpha=0.3)
fig.tight_layout(); fig.savefig(FIG / "fig2_centerline_vs_power.png", dpi=200); plt.close(fig)

# ------------------------------------------------------------------ Part B
rho = 100e-5
t_eval = np.unique(np.concatenate([np.linspace(0, 0.1, 1000), np.linspace(0.1, 60, 6000)]))
sol = kinetics.solve_step(p, rho, 60.0, t_eval=t_eval)
t_long = np.linspace(0, 200, 4001)
sol_long = kinetics.solve_step(p, rho, 200.0, t_eval=t_long, rtol=1e-10, atol=1e-12)
i02 = np.argmin(np.abs(sol.t - 0.02))
out["B"] = {
    "beta_total": p.beta,
    "prompt_jump_formula": kinetics.prompt_jump(p, rho),
    "n_at_0p02s": float(sol.y[0, i02]),
    "period_inhour_s": kinetics.inhour_period(p, rho),
    "period_fit_40_to_60s": kinetics.fitted_period(sol.t, sol.y[0], 40.0),
    "period_fit_150_to_200s": kinetics.fitted_period(sol_long.t, sol_long.y[0], 150.0),
}

fig, ax = plt.subplots(1, 2, figsize=(12, 4.4))
ax[0].plot(sol.t, sol.y[0]); ax[1].semilogy(sol.t, sol.y[0])
for a, ttl in zip(ax, ("Linear scale", "Logarithmic scale")):
    a.set_xlabel("Time (s)"); a.set_ylabel("Relative neutron population, n/n$_0$")
    a.set_title(f"{ttl}: +100 pcm step"); a.grid(True, which="both", alpha=0.3)
fig.tight_layout(); fig.savefig(FIG / "fig3_point_kinetics_100pcm.png", dpi=200); plt.close(fig)

fig, ax = plt.subplots(figsize=(7.2, 4.5))
for pcm in (-100, 50, 100, 200):
    s = kinetics.solve_step(p, pcm * 1e-5, 60.0, t_eval=t_eval)
    ax.semilogy(s.t, s.y[0], label=f"{pcm:+d} pcm")
ax.set_xlabel("Time (s)"); ax.set_ylabel("Relative neutron population, n/n$_0$")
ax.set_title("Point-kinetics response to step reactivity insertions")
ax.legend(title="Reactivity step"); ax.grid(True, which="both", alpha=0.3)
fig.tight_layout(); fig.savefig(FIG / "fig4_reactivity_steps.png", dpi=200); plt.close(fig)

# ------------------------------------------------------------------ Part C
sol_fb = coupled.solve_coupled(p, rho, 60.0, t_eval=t_eval)
sol_fb_long = coupled.solve_coupled(p, rho, 400.0)
R_th, C_th, T_f0 = coupled.lumped_parameters(p)
out["C"] = {
    "R_th_K_m_per_W": R_th, "C_th_J_per_m_K": C_th, "time_constant_s": R_th * C_th,
    "T_fuel_avg_initial_C": T_f0,
    "n_closed_form": coupled.steady_state_power(p, rho),
    "n_at_60s": float(sol_fb.y[0, -1]), "n_at_400s": float(sol_fb_long.y[0, -1]),
    "cases": [],
}
for pcm in (100, 200, 400):
    s = coupled.solve_coupled(p, pcm * 1e-5, 400.0)
    n_f = float(s.y[0, -1])
    Tcf = thermal.fuel_temperatures(p, p.q_lin * n_f)[3]
    out["C"]["cases"].append({"rho_pcm": pcm, "n_final": n_f,
                              "T_centerline_C": Tcf, "difference_to_melting_K": p.T_melt - Tcf})

fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
ax[0].plot(sol.t, sol.y[0], "--", label="Without feedback")
ax[0].plot(sol_fb.t, sol_fb.y[0], label="With Doppler feedback")
ax[0].set_ylim(0.9, 2.5); ax[0].legend(); ax[0].set_title("Power response: +100 pcm")
ax[0].set_ylabel("Relative neutron population, n/n$_0$")
ax[1].plot(sol_fb.t, sol_fb.y[7]); ax[1].set_title("Lumped fuel-temperature response")
ax[1].set_ylabel("Average fuel temperature ($^\\circ$C)")
ax[2].plot(sol_fb.t, coupled.net_reactivity(p, sol_fb, rho) * 1e5)
ax[2].set_title("Net reactivity"); ax[2].set_ylabel("Net reactivity (pcm)")
for a in ax:
    a.set_xlabel("Time (s)"); a.grid(True, alpha=0.3)
fig.tight_layout(); fig.savefig(FIG / "fig5_doppler_feedback.png", dpi=200); plt.close(fig)

# ------------------------------------------------------------------ Part D: sensitivity
N = 4000
names, X, Y = sensitivity.run(p, n=N, seed=1)
summary = {}
for key in sensitivity.OUTPUTS:
    coef, r2 = sensitivity.srrc(X, Y[key])
    summary[key] = {"srrc": dict(zip(names, map(float, coef))), "r2_rank": float(r2),
                    "p05": float(np.percentile(Y[key], 5)), "median": float(np.median(Y[key])),
                    "p95": float(np.percentile(Y[key], 95))}
out["D"] = {"n_samples": N, "seed": 1, "varied": names, "summary": summary}

with open(RES / "sensitivity_samples.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(names + list(Y))
    for i in range(N):
        w.writerow([f"{X[i, j]:.8g}" for j in range(len(names))] + [f"{Y[k][i]:.8g}" for k in Y])

lines = ["# Sensitivity summary", "",
         f"{N} Latin hypercube samples, seed 1. Input ranges are ILLUSTRATIVE (see inputs/parameters.yaml).", "",
         "Standardized rank regression coefficients (SRRC). Size shows influence. The sign refers to the numerical value of the input,", "so for `alpha_T` (a negative number) a positive SRRC means that a less negative coefficient raises the output.", ""]
for key, label in sensitivity.OUTPUTS.items():
    s = summary[key]
    lines += [f"## {label}", f"5th / median / 95th percentile: {s['p05']:.4g} / {s['median']:.4g} / {s['p95']:.4g}  "
              f"(rank-regression R^2 = {s['r2_rank']:.3f})", "", "| Input | SRRC |", "|---|---:|"]
    for nm, c in sorted(s["srrc"].items(), key=lambda kv: -abs(kv[1])):
        lines.append(f"| `{nm}` | {c:+.3f} |")
    lines.append("")
(RES / "sensitivity_summary.md").write_text("\n".join(lines), encoding="utf-8")

fig, axes = plt.subplots(2, 2, figsize=(12, 7))
for a, key in zip(axes.ravel(), ("q_melt", "T_center", "n_eq", "period")):
    s = summary[key]["srrc"]
    order = sorted(names, key=lambda k: abs(s[k]))
    a.barh(order, [s[k] for k in order], color=["tab:blue" if s[k] > 0 else "tab:red" for k in order])
    a.axvline(0, color="k", lw=0.8)
    a.set_title(sensitivity.OUTPUTS[key], fontsize=10); a.set_xlabel("SRRC"); a.grid(True, alpha=0.3, axis="x")
fig.suptitle("Which inputs drive each output (illustrative input ranges)")
fig.tight_layout(); fig.savefig(FIG / "fig6_sensitivity_srrc.png", dpi=200); plt.close(fig)

fig, ax = plt.subplots(1, 2, figsize=(11, 4))
ax[0].hist(Y["q_melt"], bins=40); ax[0].set_xlabel("Heat rate at centerline melting (kW/m)")
ax[1].hist(Y["n_eq"], bins=40); ax[1].set_xlabel("Final relative power after +100 pcm")
for a in ax:
    a.set_ylabel("Samples"); a.grid(True, alpha=0.3)
fig.tight_layout(); fig.savefig(FIG / "fig7_output_distributions.png", dpi=200); plt.close(fig)

(RES / "baseline.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
print(json.dumps({k: out[k] for k in ("A", "B", "C")}, indent=2))
print("\nSensitivity ranking (|SRRC|):")
for key in ("q_melt", "n_eq", "period"):
    s = summary[key]["srrc"]
    print(" ", key, [(k, round(s[k], 2)) for k in sorted(s, key=lambda k: -abs(s[k]))[:4]],
          "R2=", round(summary[key]["r2_rank"], 2))

# ------------------------------------------------------------------ Part E: k(T)
q = np.linspace(10e3, 60e3, 60)
T_const = [thermal.fuel_temperatures(p, x)[3] for x in q]
T_fink = [conductivity.centerline_temperature(p, x) for x in q]
cmp = {"constant_k": {"T_centerline_C": float(T_c), "q_melt_kW_per_m": float(q_melt / 1e3)},
       "fink_2000": {"T_centerline_C": float(conductivity.centerline_temperature(p)),
                     "q_melt_kW_per_m": float(conductivity.melting_linear_rate(p) / 1e3)}}
(RES / "conductivity_comparison.json").write_text(json.dumps(cmp, indent=2), encoding="utf-8")
fig, ax = plt.subplots(figsize=(7.2, 4.5))
ax.plot(q / 1e3, T_const, label=f"Constant k = {p.k_f:g} W/(m K)")
ax.plot(q / 1e3, T_fink, label="Fink (2000), 95 % dense")
ax.axhline(p.T_melt, color="red", ls="--", label="Melting temperature (input)")
ax.set_xlabel("Linear heat rate (kW/m)"); ax.set_ylabel("Centerline temperature (degC)")
ax.set_title("Effect of temperature-dependent UO$_2$ conductivity")
ax.legend(); ax.grid(True, alpha=0.3)
fig.tight_layout(); fig.savefig(FIG / "fig8_conductivity_comparison.png", dpi=200)
plt.close(fig)
print(json.dumps(cmp, indent=2))
