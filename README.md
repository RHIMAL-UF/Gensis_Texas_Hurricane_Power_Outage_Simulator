# Texas 2,000-bus Hurricane Power Outage Simulator — Base Case

This edition opens the 2,000-bus synthetic Texas network, with 544 generators and 3,206 branches. Wind and flood can be run separately or together. The included Harvey flood data cover 150 assessed substations. The transmission wind model uses the corrected routes and straight connections from the 2,000-bus study.

## Statewide transmission routes

The 2,345 transmission circuits have geographic routes in the bundled case. For wind exposure, 801 circuits follow corrected corridors and 1,116 use straight connections. Together they contain 133,502 modeled tower positions. The Houston study excluded the other 428 circuits and all 861 transformer branches from wind damage. Use the circuit inventory to identify the path used for each line. [Transmission routes](geography/synthetic_transmission_routes.geojson) · [Wind route inventory](data/wind_route_inventory.csv) · [Bus coordinates](geography/synthetic_bus_locations.csv)

<a id="install-and-run"></a>

## Run the simulator

Use a 64-bit Python 3.10 environment. Open a terminal in this folder and run these commands for a short electrical outage simulation with the included Houston flood.

```sh
python -m pip install -r requirements.txt
python simulate.py --model dc --check
python simulate.py --model dc --hours 3 --flood "Harvey inputs/harvey_station_depths.csv" --output "Results/flood-practice"
```

Open `Simulation report.pdf` or `Service map/Outage map.html` in the results folder. Each run needs a new output path. Omitting `--output` creates a timestamped results folder.

For the default base-case unit commitment model, install IBM CPLEX Optimization Studio with a license for the full grid size. In the same Python environment, install the matching Python runtime and run the license check. The packaged version pins match Studio 22.2.0.

```sh
python -m pip install -r requirements-cplex.txt
docplex config --upgrade "path to your licensed CPLEX Studio"
python simulate.py --check
```

HiGHS is included with the base installation. If licensed CPLEX is available, DC dispatch also accepts `--model dc --solver cplex`.

## Choosing a power system model

Both models estimate how much demand the 2,000-bus Texas grid can serve during each wind or flood damage realization. They use the same lossless DC approximation for transmission flow, balance active power at each bus, and enforce line ratings. A failed substation disconnects its load, generators, and incident lines. A failed transmission circuit removes that connection, and power can reroute through surviving lines up to their ratings.

### DC power flow for rapid outage screening

Use `--model dc` to estimate the minimum unserved power in each dispatch interval. HiGHS solves each interval independently. Available generators can move anywhere between zero and their maximum output within that interval. This makes DC dispatch fast enough for comparing many damage scenarios or testing how many Monte Carlo draws are needed.

For the same demand and damaged network, DC dispatch gives a lower bound on **systemwide unserved MW**. It can serve load using generation that, in practice, may need time to start or ramp up.

### Base-case unit commitment for generator scheduling

Base-case unit commitment is the default. The command-line option is `--model scuc`, and it requires a licensed CPLEX installation. The model schedules which generators run and how much power each produces. It accounts for starting and stopping costs, production costs, minimum output, ramp rates, and minimum on and off times. Its objective places a high penalty on unserved energy.

At each update, the model plans for the current and next dispatch intervals using forecast demand and the damage known at that time. It implements the first interval, carries generator status and output forward, and updates the schedule. Dispatch defaults to three hours, with one-hour and 15-minute options. Use this model when generator operating limits matter to the outage estimate. This edition evaluates the realized grid condition only.

### Runtime on the 2,000-bus Houston flood case

The Hurricane Harvey flood comparison used the same 200 randomized Latin hypercube draws over 192 simulated hours, with dispatch updated every three hours. Both models used the same flood damage histories and computed a matched flood-free baseline.

| Model | Solver configuration | Recorded dispatch time |
|---|---|---:|
| DC power flow | HiGHS | 1 min 59 sec |
| Base-case unit commitment | CPLEX, 10 worker processes, 1 solver thread per worker | 58 min 22 sec |

With `--scuc-workers 10`, up to ten independent solves can run at once. The operating system schedules those threads on the available logical CPUs. Draws that share the same solve can use fewer workers in an interval.

The recorded SCUC dispatch took **about 29.5 times as long** as DC dispatch. The SCUC timer covered the successful restart, which reused 387 previously solved scheduling windows. From the first launch through the finished report, the SCUC study took approximately **66 minutes**, including retries and restarts.

### Choose a study

With no hazard input, the simulator runs the intact grid. Supply `--flood`, `--wind`, or both to select a storm. The default study starts August 25, 2017 at 00:00 UTC and spans 192 hours. Electrical dispatch updates every 180 minutes by default. Use `--dispatch-minutes 60` or `--dispatch-minutes 15` for finer updates. The bundled demand history still changes in three-hour blocks. Choose a whole-hour duration divisible by the dispatch interval.

For a combined study, the following command checks the full 192-hour input window and CPLEX setup. Remove `--check` to run it.

```sh
python simulate.py --flood "Harvey inputs/harvey_station_depths.csv" --wind "Harvey inputs/harvey_circuit_probabilities.csv" --check
```

For a shorter SCUC trial, add `--hours 24 --draw 1` and remove `--check`. For an ensemble run, `--scuc-workers 10` allows up to ten worker processes and `--scuc-checkpoint PATH` saves solved scheduling windows for a restart. Use the same inputs, settings and checkpoint path when resuming.

## Flood-attributable outage

In each draw, the simulator solves a second dispatch with the same demand and wind failures and with flooding removed. The flood-only reference is the intact grid. In a combined study the reference includes that draw’s wind damage. Both histories use the selected power model.

`unserved_mw` is all demand shed in an interval. Subtract `flood_free_unserved_mw` from it to obtain `flood_attributable_mw`. Before the first flood failure in a draw, this difference is exactly zero, even if the reference sheds load. After a failure, the signed change at an individual station can be negative when power is rerouted. Multiply interval MW by its duration in hours to obtain MWh. The PDF shows both the total shortfall and the flood-attributable change.

## Choose a sampling method

Stochastic storm runs use 200 damage histories. Each asset keeps its sampled failure threshold throughout a draw. Once an asset fails, it stays out for the rest of that draw.

| Command option | Use and interpretation |
| --- | --- |
| `--sampling random` **(2K default)** | Independent random thresholds. The default seed `20261124` uses the archived 2K station thresholds and repeatable circuit draws. |
| `--sampling lhs` | Randomized Latin hypercube sampling places one threshold in each of 200 equal probability intervals for each asset and shuffles their draw order independently. The Houston runtime comparison above used this method. [McKay, Beckman and Conover (1979)](https://doi.org/10.1080/00401706.1979.10489755) |
| `--sampling control-variate` | Uses the same random histories as `random` for the same seed. A full run uses the known expected final damage count to adjust the estimated mean number of damaged facilities. Raw and adjusted damage estimates and their standard errors appear in `control_variate_damage.csv`. Each draw retains its solved outage. |
| `--sampling importance` | Mixes the original distribution with one that triples the final-dispatch failure odds for up to eight exposed assets per hazard. This increases sampling of potentially severe failures. Use the saved weights to estimate mean outages and exceedance probabilities. |

Use `--seed` to repeat a design. To replay draw 37, use `--draw 37` with the original method, seed, time window, dispatch interval and hazard inputs. The intact grid uses one deterministic history. The historical `--wind-rule threshold-0.5` makes wind damage deterministic. Flood sampling still applies in a combined run.

The draw tables and substation archive contain `likelihood_ratio` and `normalized_weight`. To reconstruct mean MW, sum each draw’s physical MW times its normalized weight. To estimate an exceedance probability, sum the normalized weights of draws above the threshold. For a full importance run, `summary.json` also records the effective sample size.

<a id="fragility-models"></a>

## Asset fragility models

Flood fragility gives the probability of complete station loss at the highest depth reached above local ground. Only the 150 assessed stations receive flood exposure.

| Flood option | Whole-station failure probability |
| --- | --- |
| `--fragility linear` **(default)** | Zero through 0.20 m, rising linearly to 50% at 1.60 m and 100% at 3.00 m. The project reconstructs the published high-voltage station curve. [Asaridis et al. (2025)](https://doi.org/10.1016/j.ijdrr.2025.105353) |
| `--fragility lognormal` | Zero at zero depth. At positive depth `h` in metres the probability is the standard normal CDF of `ln(h / 1.20) / 0.40`. The median is 1.20 m and the log dispersion is 0.40. The historical option `whole-station` selects this curve. [Tiwari and Wang (2025)](https://doi.org/10.1109/NAPS66256.2025.11272345) |
| `--fragility two-bay` | Both bays must fail to disconnect the station. The calculation uses the original 2K equipment geometry and station protection targets. The physics-based model is credited to Ge Ou’s lab at the University of Florida and remains under development and calibration. |

**Tower wind fragility.** Geographic wind inputs sample the supports along each modeled circuit. The simulator uses the nearest tabulated wind angle, or the largest failure probability across the five angles when direction is unavailable. It combines support survival probabilities along the circuit and accumulates exposure across three-hour wind blocks. At 180-minute dispatch, geographic wind uses the maximum support exposure within each three-hour block. At finer dispatch, a new observation first affects the solve at or after its timestamp. The curves were developed for mean wind at 10 m. The default `gust-proxy` applies the supplied gust directly. For a native NetCDF product providing mean wind at 10 m above ground, select `--wind-intensity mean-10m`. Prepared circuit probabilities enter directly. [Xue et al. (2020)](https://doi.org/10.1016/j.ress.2020.107079) · [Bundled directional curves](data/wind_fragility.csv)

## Inputs and assumptions

| Bundled Harvey input | Coverage and timing |
| --- | --- |
| [Station flood depths](Harvey%20inputs/harvey_station_depths.csv) | Hourly above-ground depth for 150 stations, starting August 25, 2017 at 00:00 UTC. Dispatch uses the running peak through its start. At 15-minute dispatch the prepared hourly input is held across four quarters. |
| [Circuit failure probabilities](Harvey%20inputs/harvey_circuit_probabilities.csv) | Eighteen three-hour snapshots from elapsed hour 12 through 63. Exposure starts at zero before the first snapshot. Cumulative damage persists after the last snapshot. The file uses the original 2K circuit IDs and probabilities. |
| [Grid demand](data/demand.csv) | The bundled synthetic demand factors scale bus loads every three hours. The solver can redispatch generators more frequently within a demand block. |

## Use your own storm fields

Set `--start-utc` and `--hours` to your study window. Supply at least one flood observation per simulated hour. For NetCDF and GeoTIFF, install the map readers with `python -m pip install -r requirements-maps.txt`. For a prepared CSV, use `python make_templates.py templates --hours 24` to generate blank tables with the correct 2K asset IDs.

| Input format | How the 2K simulator assigns exposure |
| --- | --- |
| Geographic point CSV | Provide `time_utc` or `start_hour`, WGS84 `longitude` and `latitude`, and a measurement such as `depth_m` or `gust_mps`. The nearest point supplies the value. Wind direction is optional in `wind_from_deg`, clockwise from true north. |
| NetCDF surface field | Uses the containing cell on rectilinear grids or the nearest center on curvilinear grids. Use `--flood-depth-variable`, `--wind-variable` or `--direction-variable` for custom field names. Supply inundation depth above ground for a flood-depth field. |
| Timestamped GeoTIFF or raster manifest | Samples the containing pixel in the raster’s coordinate system. Provide time, field and units for a timestamped raster. A manifest can instead pair `time_utc` or `start_hour` with a raster path such as `depth_m_file` or `gust_mps_file`. |
| Prepared asset CSV | For flood, supply `start_hour,station_id,depth_m` for each assessed station every hour. For wind, supply `start_hour,from_bus,to_bus,circuit,failure_probability` for all 3,206 branches at each supplied snapshot, retaining the endpoint order. |

For point inputs and curvilinear grids, `--point-radius-km` defaults to 10 km. The default coverage policy flags uncovered assets. Choose `--outside-coverage zero` only when zero exposure outside a regional field is part of the scenario. The following command checks a 24-hour wind and flood study using your own NetCDF files.

```sh
python simulate.py --model dc --hours 24 --start-utc 2017-08-25T00:00:00Z --wind gusts.nc --flood flood_depths.nc --check
```

<a id="read-the-results"></a>

## Read a run

**Houston customer outages.** The PDF plots estimated accounts without power in the 198 Houston-area ZIP codes. Each ZIP’s share of electrical demand unserved is multiplied by its 2017 customer count. The table pairs each in-window DOE CenterPoint count with the estimate for the dispatch interval containing that snapshot, including the report number, Houston local time and signed difference. The bundled series covers August 26 through September 1, 2017. DOE counts all causes of interruption across CenterPoint’s service territory. The same figures are available in `Houston customer outages by interval.csv` and `DOE CenterPoint customer outage comparison.csv`. [DOE Harvey reports](https://www.energy.gov/ceser/articles/hurricanes-maria-irma-and-harvey-situation-reports-archived-august-26-2017-september) · [HARC / CenterPoint ZIP account data](https://harcresearch.org/research/hurricane-harvey-datasets/)

Start with `Simulation report.pdf` for the hazard, asset damage and power-system results. The outage curves show the variation across draws. Use the saved tables and arrays for numerical comparisons.

| Output | What it contains |
| --- | --- |
| `draw_intervals.csv`, `draw_totals.csv` | Per-draw system shortfall in MW by interval, event energy in MWh, peak MW and sampling weights. Flood and combined runs include the paired reference and flood-attributable results. |
| `intervals.csv`, `daily_energy.csv`, `summary.json` | Ensemble interval results, daily energy, run settings and event totals. `dispatch_wall_seconds` in the summary measures dispatch time. |
| `grid_results.npz` | Interval bus shedding and generator output averaged with the sampling weights. SCUC also saves commitment for a single history or the fraction committed across draws. |
| `station_exposure.csv`, `wind_circuit_exposure.csv` | Exposure for the hazards supplied. The station file gives IDs, coordinates, peak depth and end-of-window probability. The circuit file gives circuit keys and cumulative probability at the final dispatch. Both include raw and weighted fractions of failed draws. |

### Hazard maps and facility counts

Geographic inputs supply peak hazard fields for the report. When using a prepared asset CSV, pass a matching geographic field with `--flood-grid` or `--wind-grid` to show the source hazard. The report can be rebuilt from saved results with `python run_report.py "Results/flood-practice"`.

Storm runs save `Facility counts by failure probability.png` and `facility_probability_counts.csv`. The five positive bins are (0, 0.2], (0.2, 0.4], (0.4, 0.6], (0.6, 0.8] and (0.8, 1]. Zero-probability facilities are tabulated separately. Flood counts use complete station failure probabilities over the run window. Wind counts use represented circuits at the final dispatch. Geographic wind data also provide counts for modeled tower positions.

### Per-draw substation outages

`substation_draw_intervals.npz` preserves unserved MW at all 1,250 modeled substations for every draw and dispatch interval, including in `--grid-only` runs. Rows follow `draw_ids` and columns follow `station_ids`. The first interval is `unserved_mw_0000`. Flood and combined runs also save `flood_attributable_mw_0000` and its counterparts for later intervals. The sum across stations gives the system shortfall for that draw and interval. A station can lose delivery even when it survives.

This example extracts the first interval for draw 37 from the flood practice run above.

```python
import numpy as np

with np.load("Results/flood-practice/substation_draw_intervals.npz") as result:
    row = result["draw_ids"].tolist().index(37)
    station_ids = result["station_ids"]
    station_mw = result["unserved_mw_0000"][row]
    station_mwh = station_mw * result["duration_h"][0]
    system_mw = station_mw.sum()
```

### Statewide block groups and Houston ZIP outages

A mapped 2K run allocates the weighted mean bus shortfall to Texas service areas and census block groups. The crosswalk covers 15,800 block groups across 254 counties. Of these, 12,669 have support under the utility-territory assignment. `Service map/Outage map.html` displays the results. In `Service map/Outage tables.zip`, `Interval reconciliation.csv` gives the mapped and unresolved portions of the statewide MW at each interval. The archive also includes the complete synthetic block-group allocation. [Geographic coverage audit](geography/Coverage%20audit.json)

`Houston ZIP electrical outages.csv` gives requested MWh, unserved MWh and the percentage of requested energy unserved for each supported Houston ZIP over the run. For an ensemble, this table uses weighted mean bus results. For an individual draw’s geography, run a mapped replay with `--draw N`. Use the saved substation archive for the original draw’s exact station allocation, since equally optimal DC solutions can allocate a system shortfall differently.

The historical Houston customer-outage estimator is optional. Select `--estimate-houston-customers` on a mapped run with 180-minute dispatch to produce customer estimates alongside the electrical results.

## Package readiness

| What to verify | Command or output |
| --- | --- |
| Installed solver and bundled inputs | `python simulate.py --check` checks the default CPLEX setup. Add `--model dc` to check HiGHS. |
| DC and SCUC behavior | `python check_models.py` checks deliverable demand, a binding line limit, generator ramping, and a disconnected load on small systems. It requires CPLEX for the SCUC cases. |
| Geographic hazard assignment | `python check_assignment.py` exercises the 2K route geometry and assignment of geographic wind and flood inputs. |
| Saved draw results | For a completed run, sum an interval’s station MW across columns for each draw and compare it with the corresponding `unserved_mw` in `draw_intervals.csv`. |

## Data sources

The electrical network is based on Texas A&M’s synthetic ACTIVSg2000 case. The bundled Harvey inputs preserve the project’s 2K station and circuit identifiers. The historical guide records the earlier study’s geography, data sources and benchmark settings. Use the commands in this README for the base-case edition. [Texas A&M ACTIVSg2000](https://electricgrids.engr.tamu.edu/electric-grid-test-cases/activsg2000/) · [Historical 2,000-bus guide](Legacy%202000-bus%20user%20guide.md)
