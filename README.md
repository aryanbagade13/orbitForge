# orbitForge

Python interplanetary trajectory simulation and mission analysis using JPL planetary ephemerides, numerical propagation and a desktop trajectory viewer.

## What it does

- Adaptive multi-body propagation with tabulated, interpolated planetary positions.
- Direct transfers using a Lambert solver, impulsive manoeuvres and numerical encounter corrections.
- Mission evaluation, clearance and convergence checks.
- Interactive 3D viewing and comparison of saved simulation results.

The direct Earth–Saturn experiment demonstrates a simulated midcourse correction: a 52.36 m/s burn reduced arrival distance from approximately 6.37 million to 0.60 million km. This is a reduced miss distance, not successful Saturn orbit insertion.

## Quick start

From the repository root (tested with Python 3.13):

~~~sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m pytest -q tests
.venv/bin/python -m experiments.direct_transfer --destination Mars --departure 2031-08-13 --days 260
~~~

The first trajectory run may download a JPL ephemeris kernel. To generate baseline plots and launch the optional desktop viewer:

~~~sh
.venv/bin/python -m pip install -r ui/requirements.txt
.venv/bin/python -m experiments.interplanetary_baseline --no-show
.venv/bin/python ui/desktop.py
~~~

## Project structure

| Path | Content |
| --- | --- |
| `gravity_assist/` | Dynamics, ephemerides, transfer design and mission evaluation |
| `experiments/` | Reproducible trajectory experiments |
| `ui/` | Desktop viewer and its data checks |
| `tests/` | Simulation and regression tests |
| `legacy/` | Archived fixed-step numerical experiments |

[Full usage and architecture](docs/usage.md) · [Physical model and limitations](docs/interplanetary_model.md) · [Viewer documentation](ui/README.md)

The simulator uses simplifying assumptions and does not yet establish a safe orbit, certify an encounter or include realistic launch and capture costs.
