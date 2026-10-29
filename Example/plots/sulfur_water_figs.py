"""Sulfur figures vs accreted water across the sulfur-partitioning ±1σ/±2σ scenarios.

Figure 1 (3 panels): bulk atmosphere; atmospheric H2S/SO2 with ±1σ/±2σ bands;
sulfur partitioning between metal, silicate, and gas with ±1σ/±2σ bands.
Figure 5 (2 panels): silicate and metal composition in mass fractions (baseline).

Expects one or more runs per scenario in a results date folder, named
``<prefix>*_<scenario>_sulfur`` (as written by Example/run_sulfur_sigma_water.py);
runs for the same scenario are merged and sorted by accreted water.

Species order is fixed so colors stay the same when the water range changes.

RUN (from GlobalChemicalEquilibrium folder):

PYTHONPATH=. python3 -m Example.plots.sulfur_water_figs results/20261029
"""

import argparse
from pathlib import Path

from .helpers.matplotlib_config import configure_matplotlib_cache

configure_matplotlib_cache()
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch

from .helpers.plot_constants import format_species_label
from .helpers.plotting_helpers import load_atomic_weights, read_results, turbo_colors

SCENARIOS = ("baseline", "plus_1sigma", "minus_1sigma", "plus_2sigma", "minus_2sigma")

PLOT_RCPARAMS = {
    "text.usetex": False,
    "font.size": 13,
    "axes.titlesize": 17,
    "axes.labelsize": 15,
    "xtick.labelsize": 15,
    "ytick.labelsize": 15,
    "legend.fontsize": 12,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
    "xtick.minor.visible": True,
    "ytick.minor.visible": True,
}

X_LABEL = "Accreted water fraction (wt%)"
X_TICK_STEP = 5

PHASE_COLORS = {"metal": "#000000", "silicate": "#8c564b", "gas": "#7fb3ff"}

GAS_SPECIES = [
    "H2_gas", "H2O_gas", "CH4_gas", "SiH4_gas", "Na_gas", "H2S_gas", "SiO_gas",
    "Mg_gas", "CO_gas", "Fe_gas", "CO2_gas", "O2_gas", "SO2_gas",
]
SILICATE_SPECIES = [
    "MgSiO3_silicate", "FeO_silicate", "MgO_silicate", "FeSiO3_silicate",
    "SiO2_silicate", "Na2SiO3_silicate", "H2_silicate", "FeO15_silicate",
    "H2O_silicate", "FeS_silicate", "Na2O_silicate", "FeSO4_silicate",
    "CO_silicate", "CO2_silicate",
]
METAL_SPECIES = ["H_metal", "Fe_metal", "S_metal", "O_metal", "C_metal", "Si_metal"]
ATM_SULFUR_SPECIES = ["SO2_gas", "H2S_gas"]

LEGEND_KW = dict(
    fontsize=12, loc="lower left", framealpha=0.8, columnspacing=0.35,
    handlelength=1.2, handletextpad=0.35, labelspacing=0.25, borderpad=0.3,
)


def load_scenario(date_dir, scenario, prefix="water"):
    """Return results from all <prefix>*_<scenario>_sulfur runs with a water wt% column."""
    run_dirs = sorted(Path(date_dir).glob(f"{prefix}*_{scenario}_sulfur"))
    if not run_dirs:
        raise FileNotFoundError(f"No {prefix}*_{scenario}_sulfur runs in {date_dir}")
    df = pd.concat([read_results(run_dir) for run_dir in run_dirs], ignore_index=True)
    df["water"] = df["fWater"] * 100
    if df["water"].duplicated().any():
        raise ValueError(f"{scenario}: duplicate water values across runs in {date_dir}")
    return df.sort_values("water").reset_index(drop=True)


def sulfur_partitioning(df, mu):
    """Fraction of the sulfur budget in metal, silicate, gas (same weighting as the paper figure)."""
    S_sil = (df["FeS_silicate"] * mu["FeS_silicate"] + df["FeSO4_silicate"] * mu["FeSO4_silicate"]) * df["Moles_silicate"]
    S_gas = (df["SO2_gas"] * mu["SO2_gas"] + df["H2S_gas"] * mu["H2S_gas"]) * df["Moles_atm"]
    S_metal = df["S_metal"] * mu["S_metal"] * df["Moles_metal"]
    S_total = S_sil + S_gas + S_metal
    return pd.DataFrame({
        "metal": S_metal / S_total,
        "silicate": S_sil / S_total,
        "gas": S_gas / S_total,
    })


def to_mass_fractions(df, phase_suffix, mu):
    """Convert one phase's mole fractions to mass fractions."""
    cols = [c for c in df.columns if c.endswith(phase_suffix) and c in mu]
    masses = df[cols].mul(pd.Series({c: mu[c] for c in cols}))
    return masses.div(masses.sum(axis=1), axis=0)


def _sigma_band_panel(ax, x, data, entries):
    """Baseline lines with ±1σ (alpha 0.8) and ±2σ (alpha 0.4) bands.

    ``data`` maps scenario -> DataFrame; ``entries`` is a list of (column, label, color).
    """
    for column, _, color in entries:
        base, p1, m1, p2, m2 = (data[s][column] for s in SCENARIOS)
        ax.fill_between(x, m2, m1, color=color, alpha=0.4, zorder=0, edgecolor="none")
        ax.fill_between(x, p1, p2, color=color, alpha=0.4, zorder=0, edgecolor="none")
        ax.fill_between(x, base, m1, color=color, alpha=0.8, zorder=0.5, edgecolor="none")
        ax.fill_between(x, p1, base, color=color, alpha=0.8, zorder=0.5, edgecolor="none")
        ax.plot(x, base, color=color, linewidth=2, zorder=1.5)

    handles = [plt.Line2D([0], [0], color=color, linewidth=2) for _, _, color in entries]
    handles += [Patch(facecolor="gray", alpha=0.8), Patch(facecolor="gray", alpha=0.4)]
    labels = [label for _, label, _ in entries] + [r"$\pm 1\sigma$", r"$\pm 2\sigma$"]
    ax.legend(handles=handles, labels=labels, ncol=2, **LEGEND_KW)


def _plot_species(ax, x, df, species, linewidth, ncol):
    for column, color in zip(species, turbo_colors(len(species))):
        ax.plot(x, df[column], linewidth=linewidth, color=color, label=format_species_label(column))
    ax.legend(ncol=ncol, **LEGEND_KW)


def _style_axes(axes, x):
    x_max = float(np.max(x))
    for ax in axes:
        ax.set_xlim(0, x_max)
        ax.set_xticks(np.arange(0, x_max + 1e-9, X_TICK_STEP))
        ax.set_xlabel(X_LABEL)
        ax.set_yscale("log")
        ax.grid(False)
        ax.set_box_aspect(1)


def plot_sulfur_water_3panel(runs, output_file, mu):
    """Figure 1: atmosphere, atmospheric sulfur with sigma bands, sulfur partitioning with sigma bands."""
    base = runs["baseline"]
    x = base["water"].to_numpy()
    for name, df in runs.items():
        if len(df) != len(x) or not np.allclose(df["water"], x):
            raise ValueError(f"{name} water grid {df['water'].tolist()} differs from baseline {x.tolist()}")
    gas_colors = dict(zip(GAS_SPECIES, turbo_colors(len(GAS_SPECIES))))
    partitioning = {name: sulfur_partitioning(df, mu) for name, df in runs.items()}

    with plt.rc_context(PLOT_RCPARAMS):
        fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(14, 4))

        _plot_species(ax1, x, base, GAS_SPECIES, linewidth=2, ncol=4)
        ax1.set(ylabel="Molar mixing ratio", title="Atmosphere", ylim=(1e-20, 1e1))

        _sigma_band_panel(ax2, x, runs, [
            (s, format_species_label(s), gas_colors[s]) for s in ATM_SULFUR_SPECIES
        ])
        ax2.set(ylabel="Molar mixing ratio", title="Sulfur in atmosphere", ylim=(1e-20, 1e1))

        _sigma_band_panel(ax3, x, partitioning, [
            (phase, phase.capitalize(), color) for phase, color in PHASE_COLORS.items()
        ])
        ax3.set(ylabel="Mass fraction", title="Sulfur phase", ylim=(1e-9, 1e1))

        _style_axes((ax1, ax2, ax3), x)
        fig.tight_layout()
        fig.subplots_adjust(wspace=-0.01, bottom=0.15)
        fig.savefig(output_file, dpi=300, bbox_inches="tight")
        plt.close(fig)
    print(f"Saved {output_file}")


def plot_sulfur_water_composition(base, output_file, mu):
    """Figure 5: silicate and metal composition (mass fractions) for the baseline run."""
    x = base["water"].to_numpy()
    with plt.rc_context(PLOT_RCPARAMS):
        fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(4.2, 8.4))

        _plot_species(ax1, x, to_mass_fractions(base, "_silicate", mu), SILICATE_SPECIES, linewidth=2.5, ncol=3)
        ax1.set(ylabel="Mass fraction", title="Silicate", ylim=(1e-22, 2))

        _plot_species(ax2, x, to_mass_fractions(base, "_metal", mu), METAL_SPECIES, linewidth=2.5, ncol=2)
        ax2.set(ylabel="Mass fraction", title="Metal", ylim=(1e-4, 2))

        _style_axes((ax1, ax2), x)
        fig.tight_layout()
        fig.subplots_adjust(hspace=0.3, bottom=0.1)
        fig.savefig(output_file, dpi=300, bbox_inches="tight")
        plt.close(fig)
    print(f"Saved {output_file}")


def plot_sulfur_water_figures(date_dir, output_dir=None, prefix="water", tag="water"):
    """Load all sigma scenarios from ``date_dir`` and write both figures to ``output_dir``."""
    date_dir = Path(date_dir)
    output_dir = Path(output_dir) if output_dir is not None else date_dir
    output_dir.mkdir(parents=True, exist_ok=True)
    mu = load_atomic_weights()
    runs = {name: load_scenario(date_dir, name, prefix=prefix) for name in SCENARIOS}
    plot_sulfur_water_3panel(runs, output_dir / f"plot_3panel_comparison_{tag}.png", mu)
    plot_sulfur_water_composition(runs["baseline"], output_dir / f"plot_2panel_composition_{tag}.png", mu)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("date_dir", help="results date folder holding the <prefix>*_<scenario>_sulfur runs")
    parser.add_argument("--output-dir", default=None, help="where to save figures (default: date_dir)")
    parser.add_argument("--prefix", default="water", help="run-name prefix to match (default: water)")
    parser.add_argument("--tag", default="water", help="suffix for output filenames (default: water)")
    args = parser.parse_args()
    plot_sulfur_water_figures(args.date_dir, args.output_dir, prefix=args.prefix, tag=args.tag)
