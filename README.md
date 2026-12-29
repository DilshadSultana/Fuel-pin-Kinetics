# fuelkin

A small Python project on three connected pieces of reactor physics for a PWR-type fuel rod:

1. heat conduction from the UO2 pellet out to the coolant,
2. point kinetics with six delayed neutron groups,
3. the two coupled through Doppler feedback.

I wrote it to understand these models properly, and I am now turning it into something that can be cited and built on: sourced inputs, tests, and a sensitivity study that shows which assumptions actually matter. It is not a safety tool and it is not validated against plant or experimental data.

Author: Dilshad Sultana, B.Sc. Energy Science and Engineering, KUET.

## Key figures

![Radial temperature profile](results/figures/fig1_radial_profile.png)
![Doppler feedback response](results/figures/fig5_doppler_feedback.png)
![Sensitivity ranking](results/figures/fig6_sensitivity_srrc.png)

## Constant versus temperature-dependent conductivity

| UO2 conductivity | Centerline at 18 kW/m | Heat rate at melting |
|---|---:|---:|
| Constant, 3 W/(m K) | 1014 C | 64.7 kW/m |
| Fink (2000), 95 % dense | 952 C | 54.7 kW/m |

The constant value overstates the temperature at normal power but also overstates the heat rate at melting, because real conductivity is much lower in the hot part of the pellet. The sensitivity study and the coupled model still use constant conductivity. The Fink formula was checked against secondary sources, not the original paper.

![Conductivity comparison](results/figures/fig8_conductivity_comparison.png)

## What the baseline run gives

With the textbook-level inputs in `inputs/parameters.yaml`:

- At 18 kW/m the fuel centerline is at about 1014 C. Because the model is linear in power, the centerline reaches the UO2 melting temperature input (2840 C) at 64.7 kW/m.
- For a +100 pcm step the prompt jump is 1.182, and the stable period from the inhour equation is 54.9 s.
- With Doppler feedback (-2.5 pcm/K) the same step ends at 1.086 times the starting power instead of running away.
- Letting the inputs vary over illustrative ranges, the heat rate at centerline melting spans roughly 48 to 87 kW/m (5th to 95th percentile). Fuel conductivity and gap conductance dominate that spread, and the Doppler coefficient dominates the final power. The film coefficient and cladding conductivity hardly matter. These ranges are placeholders until I justify them from the literature, so treat the ranking as a first look.

All numbers come from `results/baseline.json` and `results/sensitivity_summary.md`, which `scripts/run_all.py` regenerates.

## Layout

```
inputs/parameters.yaml   every input, with unit, source, status and sensitivity range
src/fuelkin/             thermal.py, conductivity.py, kinetics.py, coupled.py, sensitivity.py
tests/                   20 tests (cross-checks against analytical and independent solutions)
scripts/run_all.py       reproduces every figure and number
results/                 figures, baseline.json, input table, sensitivity outputs
notebooks/Solver.ipynb   short walkthrough using the package
```

## Run it

```
python -m pip install -e .
python -m pytest
python scripts/run_all.py
```

## What has been checked, and what has not

Verification (does the code solve the stated equations correctly) is done:

- the analytical fuel temperatures match an independent finite-volume solution to better than 1e-6 C,
- the temperature-dependent solution matches a separate ODE integration,
- the numerical prompt jump matches beta/(beta - rho) to 0.03 %,
- the late-time period matches the inhour equation to 0.02 % when fitted over 150 to 200 s,
- the coupled model's long-time power matches the closed-form steady state.

Validation (do the equations and inputs match a real reactor) is not done. Nothing here has been compared with experiments, plant data or a reference code.

## Inputs and where they come from

Each input in `inputs/parameters.yaml` is marked as either an assumption or, for the six-group delayed neutron data, a secondary-confirmed value whose primary source I still have to open and cite. The full table is in `results/input_table.md`. I would rather say that plainly than dress the numbers up.

## Next steps

Source the inputs, justify the sensitivity ranges, use k(T) in the sensitivity and feedback models, and compare against a published benchmark.

## Citing

See `CITATION.cff`. A DOI will be added once the first release is archived on Zenodo.

## License

MIT, see `LICENSE`.
