# Texas 2,000-bus Hurricane Power Outage Simulator — Base Case

This edition opens the 2,000-bus synthetic Texas network, with 544 generators and 3,206 branches. Wind and flood can be run separately or together. The included Harvey flood data cover 150 assessed substations. The transmission wind model uses the corrected routes and straight connections from the 2,000-bus study.

## Install and run

Use a 64-bit Python 3.10 environment. Open a terminal in this folder and run these commands for a short electrical outage simulation with the included Houston flood.

```sh
python -m pip install -r requirements.txt
python simulate.py --model dc --check
python simulate.py --model dc --hours 3 --flood "Harvey inputs/harvey_station_depths.csv" --output "Results/flood-practice"
```

Open `Simulation report.pdf` or `Service map/Outage map.html` in the results folder. Each run needs a new output path. Omitting `--output` creates a timestamped results folder.

DC dispatch uses HiGHS to screen outages quickly. The default base-case unit commitment model uses CPLEX to schedule starts, stops, ramps, and output over time. For CPLEX, install IBM CPLEX Optimization Studio with a license for the full grid size. In the same Python environment, install the matching Python runtime and run the license check. The packaged version pins match Studio 22.2.0.

```sh
python -m pip install -r requirements-cplex.txt
docplex config --upgrade "path to your licensed CPLEX Studio"
python simulate.py --check
```

## Choose a study

A run defaults to 192 hours, three-hour dispatch, and the intact grid. Supplying a storm input selects 200 independent random damage histories. Select `--sampling lhs` for randomized Latin hypercube sampling, `--sampling control-variate` for a control variate on mean facility damage, or `--sampling importance` for weighted sampling. Use `--draw 1` to replay a single draw. Dispatch intervals of 15, 60, and 180 minutes are available. The bundled demand history uses three-hour blocks.

For a combined study, the following command checks the full 192-hour input window and CPLEX setup. Remove `--check` to run it.

```sh
python simulate.py --flood "Harvey inputs/harvey_station_depths.csv" --wind "Harvey inputs/harvey_circuit_probabilities.csv" --check
```

The flood file contains hourly above-ground depths beginning August 25, 2017 at 00:00 UTC. The wind file contains 18 circuit-probability snapshots, every three hours from elapsed hour 12 through 63. Wind damage persists after the final snapshot. Both files preserve the values and asset IDs from the original 2,000-bus Harvey inputs.

For a new event, supply station depths and circuit probabilities using those same IDs, or use native NetCDF, GeoTIFF, or geographic point CSV inputs. Install `requirements-maps.txt` for NetCDF and GeoTIFF. Set `--start-utc` to the event start. Use `python make_templates.py templates --hours 24` to generate blank input tables for this grid.

## Fragility models

- **Linear, the flood default.** Station failure probability rises from zero at 0.20 m to one at 3.00 m. This project reconstructs the published high-voltage station curve. [Asaridis et al. (2025)](https://doi.org/10.1016/j.ijdrr.2025.105353)
- **Cumulative lognormal.** Select `--fragility lognormal` for the project curve with median depth 1.20 m and log dispersion 0.40. [Tiwari and Wang (2025)](https://doi.org/10.1109/NAPS66256.2025.11272345)
- **Two-bay protection model.** Select `--fragility two-bay` to use the original station protection targets. The physics-based model is credited to Professor Ou’s lab at the University of Florida and remains under development and calibration.
- **Tower wind fragility.** Native wind data use directional tower–line curves along modeled supports. The bundled prepared wind file supplies circuit failure probabilities directly. [Xue et al. (2020)](https://doi.org/10.1016/j.ress.2020.107079)

## Read the results

- `draw_intervals.csv` and `draw_totals.csv` give each draw’s network outage. In flood studies, `flood_attributable_mw` is the signed difference from the matching flood-free dispatch. It is zero before the first flood failure in each draw.
- `substation_draw_intervals.npz` stores unserved MW by draw, interval, and substation. The archive contains station IDs, draw IDs, and interval durations. `station_exposure.csv` provides the assessed flood stations’ coordinates and failure probabilities.
- `Service map/Outage map.html` displays the solved electrical outage by service area. `Houston ZIP electrical outages.csv` provides Houston ZIP-level electrical energy. The historical customer-outage estimator is opt-in through `--estimate-houston-customers` when using three-hour dispatch.

The [historical 2,000-bus guide](Legacy%202000-bus%20user%20guide.md) records the earlier study’s geography, data sources, and benchmark settings. Use the commands above for this edition.
