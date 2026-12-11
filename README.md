# Global Chemical Equilibrium code for planetary interiors

A high-performance numerical framework designed to simulate the multi-phase chemical interactions between a 
planet's atmosphere, magma ocean, and metallic core.


Main Authors: Simon Grimm, Aaron Werlen, Annika Salmi, Caroline Dorn. ETH Zürich, Switzerland.

Based on the Chemical Equilibrium Code from Hilke Schlichting and Edward Young (2022).


[A Documentation can be found here](https://globalchemicalequilibrium-release.readthedocs.io/en/latest/)


## Running GCE Parameter Studies

The `Example/` directory contains the standard full-melt GCE entry point. Use it for
regular atmosphere-magma ocean-metal equilibrium runs.

### Python Environment

From the repository root (`GlobalChemicalEquilibrium/`), install dependencies:

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install --upgrade pip
pip install -r requirements.txt
```

Run commands from the repository root with `PYTHONPATH=.` so imports such as
`tools` and `Example` resolve correctly.

### Run

```bash
PYTHONPATH=. python3 Example/run_gce.py
```

Before running, edit [`run_gce.py`](Example/run_gce.py). Most runs only need:

- `params`: the `GCEParams(...)` science setup and sweep values.
- `run_name`: the label used for the results directory.
- `version`: the solver directory, such as `Sulfur_Version`, `Carbon_Version`,
  or `Sulfur_Nitrogen_Version`.

Plain run names write under `results/YYYYMMDD/`. To use another location, put
it in `run_name`, such as `run_name="my_results/my_run"`.

For detailed parameter descriptions, see [`PARAMS.md`](Example/PARAMS.md). For a visual
overview of the pipeline, see [`WORKFLOW.md`](Example/WORKFLOW.md).

### Replot An Existing Run

Set `just_plots=True` and point `plot_results_dir` to an existing results
directory:

```python
run_gce(
    run_name="my_run",
    params=GCEParams(...),
    version="Sulfur_Version",
    just_plots=True,
    plot_results_dir="results/20260504/my_run_sulfur",
)
```

### Sulfur Partitioning Uncertainty vs Accreted Water

[`run_sulfur_sigma_water.py`](Example/run_sulfur_sigma_water.py) runs the baseline and
±1σ/±2σ shifts of the metal-silicate sulfur partitioning fit over a grid of
accreted water (default 0–30 wt% in 5 wt% steps), one scenario after another.
[`plots/sulfur_water_figs.py`](Example/plots/sulfur_water_figs.py) then makes the
atmosphere / sulfur-in-atmosphere / sulfur-phase figure with σ bands and the
silicate / metal composition figure. Runs for the same scenario in one date
folder are merged, so extra water points can be added with a second prefix:

```bash
PYTHONPATH=. python3 Example/run_sulfur_sigma_water.py
PYTHONPATH=. python3 Example/run_sulfur_sigma_water.py --water 0.125 --prefix water12p5
PYTHONPATH=. python3 -m Example.plots.sulfur_water_figs results/<date>
```

### Version Selection

`version` must match an existing solver directory. The pipeline checks that
directory with `make` before non-plotting runs, then copies the selected solver,
`param.dat`, `chem_input.dat`, and `Gibbs.dat` into each generated case folder.

Sulfur is enabled when the version name contains `Sulfur`; nitrogen is enabled
when it contains `Nitrogen`.

### Main Files

- [`run_gce.py`](Example/run_gce.py): public entry point for running or replotting a
  full GCE study.
- [`gce_organizer.py`](Example/gce_organizer.py): organization layer for build,
  input generation, solving, result collection, and plotting.
- [`PARAMS.md`](Example/PARAMS.md): detailed guide to `run_gce(...)` controls and
  `GCEParams(...)` fields.
- [`WORKFLOW.md`](Example/WORKFLOW.md): compact workflow diagram.
