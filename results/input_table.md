| Parameter | Value | Unit | Status | Source / note |
|---|---:|---|---|---|
| `R_f` | 0.0041 | m | assumption | Typical 17x17 PWR fuel rod dimension, recalled by the author; not yet checked against a source. |
| `gap` | 8e-05 | m | assumption | Typical as-fabricated PWR value, recalled; not yet checked. Real gaps close with burnup. |
| `R_co` | 0.00475 | m | assumption | Typical 17x17 PWR fuel rod dimension, recalled; not yet checked. |
| `q_lin` | 18000 | W/m | assumption | Order of the average PWR rod power; chosen as a round base case, not plant data. |
| `T_cool` | 310 | degC | assumption | Typical PWR hot-leg-to-cold-leg mean temperature; chosen, not plant data. |
| `h` | 30000 | W/(m^2 K) | assumption | Typical PWR order of magnitude; not computed from a correlation yet. |
| `k_f` | 3 | W/(m K) | assumption | Representative constant; real UO2 conductivity depends on temperature and burnup. |
| `k_g` | 0.3 | W/(m K) | assumption | Representative effective value; real gap conductance depends on gap size, gas mixture and contact. |
| `k_c` | 17 | W/(m K) | assumption | Representative constant for Zircaloy near operating temperature. |
| `T_melt` | 2840 | degC | assumption | Commonly quoted value for unirradiated UO2 (Fink 2000 is the reference to check). Falls with burnup. |
| `rho_f` | 10500 | kg/m^3 | assumption | Representative sintered-pellet density. |
| `cp_f` | 300 | J/(kg K) | assumption | Representative value near operating temperature. |
| `Lambda` | 2e-05 | s | assumption | Assumption. Published examples use anything from about 1e-5 to 1e-3 s. |
| `alpha_T` | -2.5e-05 | delta-rho/K | assumption | Typical order of magnitude for a PWR (-2.5 pcm/K); no source checked yet. |
| `beta_scale` | 1 | dimensionless | assumption | 1.0 reproduces the six-group U-235 thermal data. Real cores have a core-averaged effective beta that differs from the pure U-235 value. |
| `beta_i`, `lam_i` | six groups | 1 and 1/s | secondary-check | Six-group U-235 thermal-fission data. Original group model: Keepin, Wimett and Zeigler, Phys. Rev. 107, 1044 (1957); tabulated in Keepin, Physics of Nuclear Kinetics (Addison-Wesley, 1965) and in Lamarsh, Introduction to Nuclear Engineering. These exact values were found in several secondary sources. The author still has to open the primary source and note edition and page. |
