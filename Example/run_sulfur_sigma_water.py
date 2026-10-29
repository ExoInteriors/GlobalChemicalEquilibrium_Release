'''
Run the sulfur-partitioning ±1σ/±2σ scenarios over a grid of accreted water.

Each perturbed scenario temporarily rewrites the metal-silicate sulfur
partitioning fit (logC_S in Sulfur_Version/Equations.py and lngS_base in
Gibbs.py), rebuilds the solver, solves, and restores both files. Scenarios run
one after another in this checkout; do not run two copies in the same checkout.

Results go to results/<date>/<prefix>_<scenario>_sulfur and are plotted with
Example/plots/sulfur_water_figs.py.

RUN (from GlobalChemicalEquilibrium folder):

PYTHONPATH=. python3 Example/run_sulfur_sigma_water.py
PYTHONPATH=. python3 Example/run_sulfur_sigma_water.py --water 0.125 --prefix water12p5
PYTHONPATH=. python3 Example/run_sulfur_sigma_water.py --scenarios baseline plus_1sigma
'''

import argparse
import os
import subprocess
import sys

import numpy as np

from tools.paths import repo_root

LOGC_S_BASELINE = "logC_S = (-5.704 + 3.15 * var['FeO_silicate'] + 0.12 * var['MgO_silicate'] + 0.75 * var['Na2O_silicate'])"
LNGS_BASELINE = "lngS_base = -log_to_ln * (-9.00 + 14530.0 / TK)"

# (logC_S line in Equations.py, lngS_base line in Gibbs.py) for each shifted fit
SIGMA_SCENARIOS = {
    "plus_1sigma": (
        "logC_S = (-2.554 + 3.79 * var['FeO_silicate'] + 0.50 * var['MgO_silicate'] + 1.33 * var['Na2O_silicate'])",
        "lngS_base = -log_to_ln * (-7.64 + 17314.0 / TK)",
    ),
    "minus_1sigma": (
        "logC_S = (-8.854 + 2.51 * var['FeO_silicate'] - 0.26 * var['MgO_silicate'] + 0.17 * var['Na2O_silicate'])",
        "lngS_base = -log_to_ln * (-10.36 + 11746.0 / TK)",
    ),
    "plus_2sigma": (
        "logC_S = (0.596 + 4.43 * var['FeO_silicate'] + 0.88 * var['MgO_silicate'] + 1.91 * var['Na2O_silicate'])",
        "lngS_base = -log_to_ln * (-6.28 + 20098.0 / TK)",
    ),
    "minus_2sigma": (
        "logC_S = (-12.004 + 1.87 * var['FeO_silicate'] - 0.64 * var['MgO_silicate'] - 0.41 * var['Na2O_silicate'])",
        "lngS_base = -log_to_ln * (-11.72 + 8962.0 / TK)",
    ),
}
SCENARIOS = ("baseline",) + tuple(SIGMA_SCENARIOS)

DEFAULT_WATER = np.round(np.arange(0.0, 0.30 + 1e-9, 0.05), 3)
VERSION = "Sulfur_Version"


def ensure_gibbs_dat():
    """Create the repo-level Gibbs.dat that copy_inputs expects, if missing."""
    if not (repo_root / "Gibbs.dat").exists():
        env = dict(os.environ, GCE_GIBBS_VERBOSE="0")
        subprocess.run([sys.executable, "Gibbs.py"], cwd=repo_root, env=env, check=True)


def run_scenario(scenario, water, prefix="water30"):
    """Run one scenario over the given water mass fractions; return the results folder."""
    # Imported here: Gibbs.py (pulled in by the organizer) reads sys.argv as temperatures on import.
    from Example.gce_organizer import GCEOrganizer, GCEParams

    equations_file = repo_root / VERSION / "Equations.py"
    gibbs_file = repo_root / "Gibbs.py"
    equations_backup = equations_file.read_text()
    gibbs_backup = gibbs_file.read_text()

    try:
        if scenario != "baseline":
            logc_s, lngs_base = SIGMA_SCENARIOS[scenario]
            if equations_backup.count(LOGC_S_BASELINE) != 1 or gibbs_backup.count(LNGS_BASELINE) != 1:
                raise RuntimeError("Baseline sulfur partitioning lines not found; was a previous run interrupted?")
            equations_file.write_text(equations_backup.replace(LOGC_S_BASELINE, logc_s))
            gibbs_file.write_text(gibbs_backup.replace(LNGS_BASELINE, lngs_base))

        organizer = GCEOrganizer(
            run_name=f"{prefix}_{scenario}",
            params=GCEParams(tarWaterarray=np.asarray(water, dtype=float)),
            version=VERSION,
            just_plots=False,
            verbose=False,
        )
        print(f"Running {scenario} at water = {[float(w) for w in water]}")
        organizer.ensure_build()
        organizer.prepare_input_dir()
        organizer.resolve_axis_list()
        organizer.create_inputs()
        organizer.copy_inputs()
        organizer.solve()
        return organizer.input_dir
    finally:
        equations_file.write_text(equations_backup)
        gibbs_file.write_text(gibbs_backup)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run sulfur-partitioning sigma scenarios over accreted water.")
    parser.add_argument("--scenarios", nargs="+", default=list(SCENARIOS), choices=SCENARIOS)
    parser.add_argument("--water", default=None,
                        help="comma-separated water mass fractions (default: 0 to 0.30 in steps of 0.05)")
    parser.add_argument("--prefix", default="water30", help="run-name prefix (default: water30)")
    args = parser.parse_args()
    sys.argv = sys.argv[:1]

    water = DEFAULT_WATER if args.water is None else [float(w) for w in args.water.split(",")]
    os.environ["GCE_GIBBS_VERBOSE"] = "0"
    ensure_gibbs_dat()
    for scenario in args.scenarios:
        print(f"{scenario}: results in {run_scenario(scenario, water, prefix=args.prefix)}")
