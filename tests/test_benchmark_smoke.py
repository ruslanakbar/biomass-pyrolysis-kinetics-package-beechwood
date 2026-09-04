"""Smoke and regression tests for European beech 0-D pyrolysis benchmark."""

import json
import sys
from pathlib import Path

# Ensure parent directory is on python path for importing run_benchmark
ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import cantera as ct
import numpy as np

from run_benchmark import (
    MECH_PATH,
    DATA_TG_PATH,
    DATA_DTG_PATH,
    EXPECTED_PATH,
    SimulationCase,
    build_feedstock_composition,
    load_experimental_data,
)


def test_mechanism_loading():
    """Verify that Cantera can parse the mechanism YAML without error."""
    assert MECH_PATH.exists(), f"Mechanism file missing at {MECH_PATH}"
    sol = ct.Solution(str(MECH_PATH))
    assert sol.n_species == 68, f"Expected 68 species, found {sol.n_species}"
    assert sol.n_reactions == 42, f"Expected 42 reactions, found {sol.n_reactions}"


def test_experimental_data_integrity():
    """Verify that digitized experimental CSVs exist and contain valid ranges."""
    assert DATA_TG_PATH.exists(), "TG data missing"
    assert DATA_DTG_PATH.exists(), "DTG data missing"
    tg_T, tg_m, dtg_T, dtg_r = load_experimental_data()
    assert len(tg_T) > 100
    assert len(dtg_T) > 100
    assert np.all(tg_T >= 300.0) and np.all(tg_T <= 800.0)
    assert np.all(tg_m >= 0.1) and np.all(tg_m <= 1.05)
    assert np.all(dtg_r >= 0.0) and np.all(dtg_r <= 0.002)


def test_simulation_mass_closure_and_oracle():
    """Run adopted feedstock simulation and assert mass conservation and oracle regression."""
    feed = build_feedstock_composition(
        lig_c=0.010, lig_h=0.897, lig_o=0.093,
        holo_cell=42.0 / 78.0, holo_hemi=36.0 / 78.0,
        ext_tgl=0.5, ext_tann=0.5
    )
    sim = SimulationCase(MECH_PATH, feed)
    res = sim.solve()

    # Numerical conservation
    assert res["mass_closure_error"] < 1e-12, f"Mass conservation failed: {res['mass_closure_error']}"

    # Regression against oracle
    assert EXPECTED_PATH.exists(), "Expected results oracle missing"
    expected = json.loads(EXPECTED_PATH.read_text())["adopted"]

    tol_daf = 1e-7
    tol_T = 0.05
    assert abs(res["final_daf"] - expected["final_solid_yield_daf"]) < tol_daf
    assert abs(res["peak_T_K"] - expected["peak_temperature_K"]) < tol_T


if __name__ == "__main__":
    print("Running test_mechanism_loading()...", end=" ")
    test_mechanism_loading()
    print("PASSED")

    print("Running test_experimental_data_integrity()...", end=" ")
    test_experimental_data_integrity()
    print("PASSED")

    print("Running test_simulation_mass_closure_and_oracle()...", end=" ")
    test_simulation_mass_closure_and_oracle()
    print("PASSED")

    print("\nAll smoke and regression tests passed successfully.")
