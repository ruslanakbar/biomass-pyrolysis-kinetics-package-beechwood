#!/usr/bin/env python3
"""0-D Pyrolysis Kinetics Benchmark for European Beech (Fagus sylvatica).

Solves the stiff ordinary differential equations governing primary devolatilization
under prescribed heating program matching the experimental protocol of Grønli et al. (2002):
- Isothermal hold at 383 K for 1800 s (30 min drying hold)
- Linear heating ramp at 5 K/min (0.08333 K/s) to 773 K in inert nitrogen atmosphere.

Compares computed thermogravimetric (TG) mass loss and derivative thermogravimetric (DTG)
curves against digitized experimental data.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import cantera as ct
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parent
MECH_PATH = ROOT / "mechanism" / "beech_pyrolysis_tga.yaml"
DATA_TG_PATH = ROOT / "data" / "gronli_2002_beech_TG.csv"
DATA_DTG_PATH = ROOT / "data" / "gronli_2002_beech_DTG.csv"
FIGURES_DIR = ROOT / "figures"
EXPECTED_PATH = ROOT / "expected_results.json"

# Experimental Protocol
HOLD_T_K = 383.0
HOLD_S = 1800.0
RAMP_RATE_K_PER_MIN = 5.0
FINAL_T_K = 773.0
RAMP_S = ((FINAL_T_K - HOLD_T_K) / RAMP_RATE_K_PER_MIN) * 60.0
TOTAL_S = HOLD_S + RAMP_S

# Experimental Reference Values (Grønli et al. 2002)
GRONLI_DRY_YIELD = 0.186       # Printed whole dry sample residue
GRONLI_ASH_WT_FRAC = 0.004     # 0.4 wt% ash
GRONLI_TARGET_DAF = (GRONLI_DRY_YIELD - GRONLI_ASH_WT_FRAC) / (1.0 - GRONLI_ASH_WT_FRAC)  # 0.18273092 daf
GRONLI_PEAK_T_K = 621.0        # Digitized DTG peak (Grønli et al. 2002 Fig. 1; Table 2A reports 622.0 K / 349 °C)

# Condensed pseudo-species inventory (Solid + Metaplast + Char)
CONDENSED_SPECIES = {
    "CELL", "GMSW", "XYHW", "XYGR", "LIGC", "LIGH", "LIGO", "TGL", "TANN",
    "MOIST", "ASH", "CELLA", "HCE1", "HCE2", "LIGCC", "LIGOH", "LIG",
    "ITANN", "CHAR", "COH2S", "CO2S", "COS", "CH3OHS", "CH4S", "C2H4S",
    "C6H5OHS", "CH2OS", "H2S", "C2H6S", "LVGS", "CHARO", "COSTIFFS"
}

# Inactive reactions during inert devolatilization at x=0
# Char oxidation/gasification reactions with O2 and CO2 (indices 35-41)
# and R04 secondary charring from CELL (index 3)
INACTIVE_REACTION_INDICES = set(list(range(35, 42)) + [3])


def temperature(t: float) -> float:
    """Prescribed temperature program T(t) [K]."""
    if t <= HOLD_S:
        return HOLD_T_K
    return min(FINAL_T_K, HOLD_T_K + (RAMP_RATE_K_PER_MIN / 60.0) * (t - HOLD_S))


def build_feedstock_composition(
    lig_c: float,
    lig_h: float,
    lig_o: float,
    holo_cell: float,
    holo_hemi: float,
    ext_tgl: float,
    ext_tann: float,
    total_ash: float = 22.0,
    total_holo: float = 4290.0,
    total_lig: float = 1100.0,
    total_ext: float = 110.0,
    total_mass: float = 5522.0
) -> dict[str, float]:
    """Construct initial mass fractions from component splits."""
    s_lig = lig_c + lig_h + lig_o
    w = {
        "CELL": total_holo * holo_cell,
        "XYHW": total_holo * holo_hemi,
        "LIGC": total_lig * lig_c / s_lig,
        "LIGH": total_lig * lig_h / s_lig,
        "LIGO": total_lig * lig_o / s_lig,
        "TGL": total_ext * ext_tgl,
        "TANN": total_ext * ext_tann,
        "ASH": total_ash
    }
    return {k: v / total_mass for k, v in w.items()}


class SimulationCase:
    def __init__(self, mechanism_path: Path, composition: dict[str, float]):
        self.solution = ct.Solution(str(mechanism_path))
        self.mw = self.solution.molecular_weights
        self.condensed_idx = np.array(
            [self.solution.species_index(s) for s in CONDENSED_SPECIES if s in self.solution.species_names],
            dtype=int
        )
        self.active_reactions = [
            i for i in range(self.solution.n_reactions) if i not in INACTIVE_REACTION_INDICES
        ]

        self.reactant_idx = np.full(self.solution.n_reactions, -1, dtype=int)
        self.stoich = np.zeros((self.solution.n_species, self.solution.n_reactions))

        for i in self.active_reactions:
            rxn = self.solution.reaction(i)
            r_name = next(iter(rxn.reactants))
            self.reactant_idx[i] = self.solution.species_index(r_name)
            for sp, c in rxn.reactants.items():
                self.stoich[self.solution.species_index(sp), i] -= c
            for sp, c in rxn.products.items():
                self.stoich[self.solution.species_index(sp), i] += c

        self.condensed_delta = np.zeros(self.solution.n_reactions)
        for i in self.active_reactions:
            rxn = self.solution.reaction(i)
            gained = sum(c * self.mw[self.solution.species_index(s)] for s, c in rxn.products.items() if s in CONDENSED_SPECIES)
            lost = sum(c * self.mw[self.solution.species_index(s)] for s, c in rxn.reactants.items() if s in CONDENSED_SPECIES)
            self.condensed_delta[i] = gained - lost

        self.y0 = np.zeros(self.solution.n_species)
        for k, v in composition.items():
            self.y0[self.solution.species_index(k)] = v
        self.ash_fraction = float(composition.get("ASH", 0.0))

    def rate_constants(self, T: float) -> np.ndarray:
        k = np.zeros(self.solution.n_reactions)
        for i in self.active_reactions:
            rate = self.solution.reaction(i).rate
            k[i] = rate.pre_exponential_factor * (T ** rate.temperature_exponent) * np.exp(
                -rate.activation_energy / 1000.0 / (8.314462618 * T)
            )
        return k

    def rhs(self, t: float, y: np.ndarray) -> np.ndarray:
        T = temperature(t)
        k = self.rate_constants(T)
        q = np.zeros_like(k)
        for i in self.active_reactions:
            r_i = self.reactant_idx[i]
            q[i] = k[i] * max(y[r_i], 0.0) / self.mw[r_i]
        return (self.stoich @ q) * self.mw

    def solve(self) -> dict:
        grid = np.arange(0.0, TOTAL_S + 1.0, 1.0)
        sol = solve_ivp(
            self.rhs, (0.0, TOTAL_S), self.y0, method="BDF",
            t_eval=grid, rtol=1e-10, atol=1e-15, max_step=5.0
        )
        if not sol.success:
            raise RuntimeError(f"ODE integration failed: {sol.message}")

        y = sol.y.T
        T_grid = np.array([temperature(t) for t in grid])
        condensed_mass = y[:, self.condensed_idx].sum(axis=1)

        dtg = np.zeros_like(grid)
        for idx, (t_i, T_i, y_i) in enumerate(zip(grid, T_grid, y)):
            k = self.rate_constants(T_i)
            q = np.zeros_like(k)
            for i in self.active_reactions:
                r_i = self.reactant_idx[i]
                q[i] = k[i] * max(y_i[r_i], 0.0) / self.mw[r_i]
            dtg[idx] = -sum(q * self.condensed_delta)

        # Subgrid parabolic peak interpolation
        ramp_mask = grid >= HOLD_S
        ramp_dtg = dtg[ramp_mask]
        ramp_T = T_grid[ramp_mask]
        p_idx = int(np.argmax(ramp_dtg))

        if 0 < p_idx < len(ramp_dtg) - 1:
            y_p = ramp_dtg[p_idx - 1:p_idx + 2]
            denom = 2.0 * (2.0 * y_p[1] - y_p[0] - y_p[2])
            delta_x = (y_p[2] - y_p[0]) / denom if denom != 0.0 else 0.0
            peak_T = ramp_T[p_idx] + delta_x * (ramp_T[1] - ramp_T[0])
            peak_dtg = y_p[1] + 0.5 * delta_x * (y_p[2] - y_p[0])
        else:
            peak_T = ramp_T[p_idx]
            peak_dtg = ramp_dtg[p_idx]

        final_condensed = float(condensed_mass[-1])
        final_daf = (final_condensed - self.ash_fraction) / (1.0 - self.ash_fraction)
        mass_closure_err = float(np.max(np.abs(y.sum(axis=1) - 1.0)))

        return {
            "time_s": grid,
            "temperature_K": T_grid,
            "condensed_mass_fraction": condensed_mass,
            "dtg_per_s": dtg,
            "final_condensed": final_condensed,
            "final_daf": final_daf,
            "peak_T_K": float(peak_T),
            "peak_dtg_s_inv": float(peak_dtg),
            "mass_closure_error": mass_closure_err
        }


def load_experimental_data() -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Load digitized experimental TG and DTG coordinates."""
    tg_data = np.loadtxt(DATA_TG_PATH, delimiter=",", skiprows=1)
    dtg_data = np.loadtxt(DATA_DTG_PATH, delimiter=",", skiprows=1)
    return tg_data[:, 0], tg_data[:, 1], dtg_data[:, 0], dtg_data[:, 1]


def plot_results(
    exp_tg_T: np.ndarray,
    exp_tg_m: np.ndarray,
    exp_dtg_T: np.ndarray,
    exp_dtg_r: np.ndarray,
    sim_results: dict[str, tuple[dict, str, str]],
    output_path: Path
):
    """Generate high-resolution benchmark validation plot."""
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5.5), dpi=300)

    # Left: TG Mass Loss
    ax1.plot(exp_tg_T, exp_tg_m, "k-", linewidth=2.0, label="Experiment (Grønli et al. 2002)")
    for label, (res, color, style) in sim_results.items():
        mask = res["temperature_K"] >= 420.0
        ax1.plot(
            res["temperature_K"][mask],
            res["condensed_mass_fraction"][mask],
            color=color,
            linestyle=style,
            linewidth=1.8,
            label=label
        )

    ax1.set_xlabel("Temperature (K)", fontsize=12)
    ax1.set_ylabel("Normalized Solid Mass Fraction m / m₀ (-)", fontsize=12)
    ax1.set_title("Thermogravimetry (TG)", fontsize=13, fontweight="bold")
    ax1.set_xlim(420, 780)
    ax1.set_ylim(0.15, 1.02)
    ax1.grid(True, linestyle="--", alpha=0.5)
    ax1.legend(loc="upper right", framealpha=0.9, fontsize=9.5)

    # Right: DTG Devolatilization Rate
    ax2.plot(exp_dtg_T, exp_dtg_r, "k-", linewidth=2.0, label="Experiment (Grønli et al. 2002)")
    for label, (res, color, style) in sim_results.items():
        mask = res["temperature_K"] >= 420.0
        ax2.plot(
            res["temperature_K"][mask],
            res["dtg_per_s"][mask],
            color=color,
            linestyle=style,
            linewidth=1.8,
            label=label
        )

    ax2.set_xlabel("Temperature (K)", fontsize=12)
    ax2.set_ylabel("Devolatilization Rate -dm/dt / m₀ (s⁻¹)", fontsize=12)
    ax2.set_title("Derivative Thermogravimetry (DTG)", fontsize=13, fontweight="bold")
    ax2.set_xlim(420, 780)
    ax2.set_ylim(0.0, 0.00115)
    ax2.grid(True, linestyle="--", alpha=0.5)
    ax2.legend(loc="upper right", framealpha=0.9, fontsize=9.5)

    plt.tight_layout()
    plt.savefig(output_path, dpi=300)
    plt.close()


def main():
    parser = argparse.ArgumentParser(description="Run 0-D beech wood pyrolysis benchmark.")
    parser.add_argument(
        "--sensitivity",
        action="store_true",
        help="Run sensitivity suite (Adopted, Average Hardwood, Sensitivity Corner 44:34/TGL)"
    )
    parser.add_argument(
        "--check-expected",
        action="store_true",
        help="Assert numerical results match expected_results.json oracle"
    )
    args = parser.parse_args()

    print("=" * 78)
    print("European Beech (Fagus sylvatica) 0-D Pyrolysis Kinetics Benchmark")
    print("CRECK/RAC-Aligned Detailed Mechanism | Prescribed TGA Heating Protocol")
    print("=" * 78)

    # Adopted Feedstock: Fagus sylvatica isolated lignin + 42:36 holocellulose + 50:50 extractives
    feed_adopted = build_feedstock_composition(
        lig_c=0.010, lig_h=0.897, lig_o=0.093,
        holo_cell=42.0 / 78.0, holo_hemi=36.0 / 78.0,
        ext_tgl=0.5, ext_tann=0.5
    )
    print("\nRunning Adopted Feedstock (Fagus sylvatica / 42:36 / 50:50)...")
    res_adopted = SimulationCase(MECH_PATH, feed_adopted).solve()

    excess_adopted = (res_adopted["final_daf"] - GRONLI_TARGET_DAF) / GRONLI_TARGET_DAF * 100.0
    dt_adopted = res_adopted["peak_T_K"] - GRONLI_PEAK_T_K

    print(f"  Final Organic Residue:  {res_adopted['final_daf']:.6f} daf (Target: {GRONLI_TARGET_DAF:.6f} daf)")
    print(f"  Excess Residue:         {excess_adopted:+.2f}%")
    print(f"  DTG Peak Temperature:   {res_adopted['peak_T_K']:.2f} K (Experiment: {GRONLI_PEAK_T_K:.1f} K, ΔT: {dt_adopted:+.2f} K)")
    print(f"  DTG Peak Rate:          {res_adopted['peak_dtg_s_inv']:.6e} s⁻¹")
    print(f"  Mass Closure Residual:  {res_adopted['mass_closure_error']:.2e}")

    sim_dict = {
        "Adopted Feedstock (Fagus, 42:36, 50:50)": (res_adopted, "#0055d4", "-")
    }

    if args.sensitivity:
        print("\nRunning Sensitivity Arm 1: Average Hardwood Lignin (Ranzi Table S1)...")
        feed_avg = build_feedstock_composition(
            lig_c=0.170, lig_h=0.511, lig_o=0.320,
            holo_cell=42.0 / 78.0, holo_hemi=36.0 / 78.0,
            ext_tgl=0.5, ext_tann=0.5
        )
        res_avg = SimulationCase(MECH_PATH, feed_avg).solve()
        excess_avg = (res_avg["final_daf"] - GRONLI_TARGET_DAF) / GRONLI_TARGET_DAF * 100.0
        dt_avg = res_avg["peak_T_K"] - GRONLI_PEAK_T_K
        print(f"  Residue: {res_avg['final_daf']:.6f} daf ({excess_avg:+.2f}%) | Peak T: {res_avg['peak_T_K']:.2f} K ({dt_avg:+.2f} K)")

        print("\nRunning Sensitivity Arm 2: 44:34 Holocellulose, TGL Extractives...")
        feed_sens = build_feedstock_composition(
            lig_c=0.010, lig_h=0.897, lig_o=0.093,
            holo_cell=44.0 / 78.0, holo_hemi=34.0 / 78.0,
            ext_tgl=1.0, ext_tann=0.0
        )
        res_sens = SimulationCase(MECH_PATH, feed_sens).solve()
        excess_sens = (res_sens["final_daf"] - GRONLI_TARGET_DAF) / GRONLI_TARGET_DAF * 100.0
        dt_sens = res_sens["peak_T_K"] - GRONLI_PEAK_T_K
        print(f"  Residue: {res_sens['final_daf']:.6f} daf ({excess_sens:+.2f}%) | Peak T: {res_sens['peak_T_K']:.2f} K ({dt_sens:+.2f} K)")

        sim_dict["Sensitivity: Average Hardwood Bound"] = (res_avg, "#d95f02", "--")
        sim_dict["Sensitivity: 44:34 Holocellulose, TGL"] = (res_sens, "#2ca02c", ":")

    # Load experiment and save figure
    exp_tg_T, exp_tg_m, exp_dtg_T, exp_dtg_r = load_experimental_data()
    fig_path = FIGURES_DIR / "beech_tga_benchmark.png"
    plot_results(exp_tg_T, exp_tg_m, exp_dtg_T, exp_dtg_r, sim_dict, fig_path)
    print(f"\nValidation figure saved: {fig_path.relative_to(ROOT)}")

    # Verification against expected results if requested
    if args.check_expected:
        if not EXPECTED_PATH.exists():
            print(f"Error: Oracle file {EXPECTED_PATH} not found.")
            sys.exit(1)
        expected = json.loads(EXPECTED_PATH.read_text())
        
        # Adopted checks
        tol_daf = 1e-7
        tol_T = 0.05
        err_daf = abs(res_adopted["final_daf"] - expected["adopted"]["final_solid_yield_daf"])
        err_T = abs(res_adopted["peak_T_K"] - expected["adopted"]["peak_temperature_K"])
        assert err_daf < tol_daf, f"Adopted daf error {err_daf} exceeds {tol_daf}"
        assert err_T < tol_T, f"Adopted peak T error {err_T} exceeds {tol_T}"
        assert res_adopted["mass_closure_error"] < 1e-12, f"Mass closure failed: {res_adopted['mass_closure_error']}"
        print("Oracle regression check: PASSED (within numerical tolerance).")

    print("\nBenchmark completed successfully.")


if __name__ == "__main__":
    main()
