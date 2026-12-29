"""Load model inputs from inputs/parameters.yaml (the single source of truth)."""
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import yaml

DEFAULT_YAML = Path(__file__).resolve().parents[2] / "inputs" / "parameters.yaml"


@dataclass(frozen=True)
class Params:
    # geometry (m)
    R_f: float
    gap: float
    R_co: float
    # operating
    q_lin: float        # W/m
    T_cool: float       # degC
    h: float            # W/(m^2 K)
    # materials
    k_f: float
    k_g: float
    k_c: float
    T_melt: float       # degC
    rho_f: float
    cp_f: float
    # kinetics
    Lambda: float       # s
    alpha_T: float      # delta-rho / K
    beta_scale: float
    beta_i: np.ndarray
    lam_i: np.ndarray

    @property
    def R_ci(self):
        """Cladding inner radius (m)."""
        return self.R_f + self.gap

    @property
    def beta_i_eff(self):
        """Group delayed fractions after applying the beta_scale multiplier."""
        return self.beta_i * self.beta_scale

    @property
    def beta(self):
        """Total delayed neutron fraction."""
        return float(self.beta_i_eff.sum())

    def validate(self):
        assert 0 < self.R_f < self.R_ci < self.R_co, "need 0 < R_f < R_ci < R_co"
        assert self.q_lin > 0 and self.h > 0
        assert min(self.k_f, self.k_g, self.k_c) > 0
        assert self.T_melt > self.T_cool
        assert self.Lambda > 0 and self.alpha_T < 0 and self.beta_scale > 0
        assert self.beta_i.shape == self.lam_i.shape == (6,)
        assert np.all(self.beta_i > 0) and np.all(self.lam_i > 0)
        return self


def load_spec(path=None):
    """Return the full YAML content (values, units, sources, ranges)."""
    with open(path or DEFAULT_YAML, "r", encoding="utf-8") as f:
        return yaml.safe_load(f)


def scalar_entries(spec):
    """Flatten all scalar parameter entries into {name: entry_dict}."""
    out = {}
    for block in ("geometry", "operating", "materials", "kinetics"):
        out.update(spec[block])
    return out


def load_params(path=None):
    spec = load_spec(path)
    vals = {k: float(v["value"]) for k, v in scalar_entries(spec).items()}
    groups = spec["delayed_neutron_groups"]
    return Params(
        beta_i=np.array(groups["beta_i"], dtype=float),
        lam_i=np.array(groups["lam_i"], dtype=float),
        **vals,
    ).validate()
