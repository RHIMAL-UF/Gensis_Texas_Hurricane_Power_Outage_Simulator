# Hurricane Texas Power System Simulator

This guide records the archived 2,000-bus release, including its historical solver commands and benchmarks. In the current package, DC dispatch defaults to HiGHS and SCUC requires CPLEX. See the [current simulator guide](README.md) for installation and commands.

Estimate how much electricity a synthetic Texas grid can deliver over eight days. The default run schedules generators using security-constrained unit commitment (SCUC) for **192 hours**, with **no flood or wind applied**. You can run it immediately with the included grid and demand. Storm scenarios require your own hazard files. **One wind, flood or combined run includes 200 damage draws and writes one PDF report.** A draw is one possible equipment failure history under the supplied storm conditions. The intact baseline has one history.

## Install

Use 64-bit **Python 3.10**, the version used for this release. Unzip the package, open the folder containing `simulate.py`, and open a terminal in that folder. On Windows, open the folder in File Explorer, type `cmd` into the address bar, and press Enter. The following commands create an isolated installation. The installation needs internet access. Subsequent simulations run locally.

**Windows Command Prompt**

```bat
py -3.10 -m venv .venv
.venv\Scripts\activate.bat
python -m pip install -r requirements.txt
```

**macOS or Linux**

```sh
python3.10 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

When returning to the tool, open the same folder and repeat the activation command for your system. HiGHS is included with SciPy and is the default solver. You can also select IBM CPLEX in the same environment.

### Set up CPLEX (optional)

If you already have a licensed CPLEX Python runtime in the active environment, type `python simulate.py --solver cplex --check`. The check loads the inputs and exercises CPLEX with 2,000 variables on the bundled grid. If it passes, you can run either power model with CPLEX.

For a new installation, install the IBM CPLEX Optimization Studio edition licensed for your problem size and use the matching Python runtime version. For example, for the tested Studio 22.2.0 installation, activate your Python environment and run the commands below. Replace the quoted path with the folder containing your licensed Studio installation. The upgrade connects the Python runtime to that installation. The Community Edition alone is limited to 1,000 variables and 1,000 constraints. [IBM Python runtime setup](https://www.ibm.com/docs/en/icos/22.1.2?topic=rnco2-cplex-python-api-now-installed-using-pip-conda) · [IBM edition limits](https://www.ibm.com/products/ilog-cplex-optimization-studio/pricing)

```sh
python -m pip install -r requirements-cplex.txt
docplex config --upgrade "path to your licensed CPLEX Studio"
python simulate.py --solver cplex --check
```

## Your first run

1. Type `python simulate.py --check`. Look for **Input check passed** and counts of 2,000 grid connection points (buses), 544 generators and 3,206 transmission circuits.
2. For a quick practice run, type `python simulate.py --model dc --hours 3 --output practice`. Open **Simulation report.pdf** inside the practice folder. Section 1 introduces the simulator. Section 5 gives the power delivery results. Open `practice/intervals.csv` in a spreadsheet to see the single three-hour period.
3. For the full baseline, type `python simulate.py --output baseline`. The program prints progress after every three simulated hours. When it prints **Finished**, open the PDF in the baseline folder. The accompanying `summary.json` gives the totals and `intervals.csv` gives all 64 periods. Choose a new output folder for each run. Running simply `python simulate.py` creates a time-stamped folder under `Results`.

The default time label for hour zero is August 25, 2017 at 00:00 UTC. Change it with e.g. `--start-utc 2024-07-08T00:00:00Z`. Houston ZIP estimates use this time to group hours by local calendar day. The grid and demand come from the selected input folder.

## Choose a scenario

| What you want | Command |
|---|---|
| No hazard, default SCUC | `python simulate.py --output baseline` |
| Flood only | `python simulate.py --case flood --fragility whole-station --flood "my inputs/flood.csv" --output flood_run` |
| Wind only | `python simulate.py --case wind --wind "my inputs/wind.csv" --output wind_run` |
| Flood and wind together | `python simulate.py --case combined --fragility two-bay --flood "my inputs/flood.csv" --wind "my inputs/wind.csv" --output combined_run` |

To run any row with DC dispatch, add `--model dc`. Add `--hours 24` for a one-day simulation. The bundled demand supports positive multiples of three through 192 hours. Append `--check` to any command to check its files before solving. An input check stops before dispatch and produces no report. To compare scenarios, keep the model, solver, demand, duration and start time the same. The simulator reuses the same numbered draws across scenarios.

## Use wind and flood data from a scientist

Pass the scientist’s files directly to `--wind` and/or `--flood`. The simulator assigns measurements to synthetic equipment and applies the wind and flood vulnerability models during the run. For a new event, set `--start-utc` to the beginning of the observation window. A combined run can use different formats for the two hazards.

```sh
python simulate.py --wind wind.nc --flood flood_maps.csv --fragility two-bay --start-utc 2017-08-25T00:00:00Z --hours 24 --check
```

Remove `--check` to simulate the event. Geographic point CSVs work with the base installation. For NetCDF or GeoTIFF inputs, first run `python -m pip install -r requirements-maps.txt` in the active environment. The downloads contain software only. Supply your own storm data.

### Supported geographic inputs

| Source | Format and assignment |
|---|---|
| Station, gauge or grid-point CSV | One row per time and location. Include `time_utc` (ISO date and time) or `start_hour` (elapsed hours), `longitude`, `latitude` and a measurement column listed below. Use WGS84 decimal degrees. The nearest source point at each time supplies the value. No electrical asset IDs are needed. |
| NetCDF map sequence | One surface field with a decoded UTC time coordinate (`time` or `time_utc`) and geographic coordinates (`longitude,latitude` or `lon,lat`). On a rectilinear grid the simulator uses the cell containing each asset, with boundaries midway between centres. On a curvilinear grid it uses the nearest centre of the matching 2-D latitude and longitude arrays. |
| GeoTIFF maps | Pass a CSV manifest with a time column and a map path column, e.g. `depth_m_file` or `gust_mph_file`. Supply one single-band georeferenced image per timestamp. Paths are relative to the manifest or absolute. The simulator transforms equipment coordinates into each raster’s coordinate system and samples the containing pixel. Optional wind direction uses `wind_from_deg_file`. |

**Wind fields.** Use `gust_mps` or `gust_mph`. Include `wind_from_deg` when available, in meteorological degrees clockwise from true north. For a NetCDF field named differently, use e.g. `--wind-variable wind_gust --direction-variable wind_direction` and supply speed units of m/s or mph in the file. Without direction the simulator selects the most vulnerable of the five tabulated orientations at that gust speed, a conservative screening assumption.

**Flood fields.** Use `depth_m` or `depth_ft` for depth above local ground. For a NetCDF depth variable named differently use e.g. `--flood-depth-variable inundation` with units of m or ft. Water-surface elevation uses `water_surface_navd88_m` or `water_surface_navd88_ft`. The module subtracts each station’s NAVD88 ground elevation and clips negative depths to zero. A gauge reporting stage can supply `stage_m` or `stage_ft` in a point CSV together with `gauge_zero_navd88_m` (the gauge zero’s elevation in metres NAVD88). This adds the gauge datum before subtracting station ground. A nearby gauge provides a water-level proxy; hydraulic connectivity and local differences in water surface can affect the result. Use an inundation map when one is available. Raw rainfall alone does not specify surface flood depth.

Example gauge CSV header and one observation:

```csv
time_utc,longitude,latitude,stage_ft,gauge_zero_navd88_m
2017-08-25T00:00:00Z,-95.40,29.75,8.0,10.0
```

Example flood-map manifest:

```csv
start_hour,depth_m_file
0,maps/depth_000.tif
1,maps/depth_001.tif
2,maps/depth_002.tif
```

**Time and coverage.** Supply at least one flood reading in every simulated hour. Within an hour the simulator takes the largest assigned depth at each station. For point data and curvilinear NetCDF, the maximum nearest-source distance defaults to 10 km; set `--point-radius-km` to a distance supported by your product. For a deliberately regional field, `--outside-coverage zero` explicitly assumes zero exposure beyond the grid footprint or point radius. The default reports an error for uncovered assets. Missing values within coverage require a valid reading or an explicitly encoded dry/calm value. Check output reports the maximum uncovered location count for each hazard. The summary records the coverage policy and, for geographic inputs, the number of snapshots, sampled locations and maximum uncovered count.

### Which grid locations and line routes are used?

Flood sampling uses the **150 recovered synthetic substation locations** in `data/station_locations.csv`. Their 273 attached bus coordinates agree with those station positions to within 1 mm. You can inspect all 2,000 buses in `geography/synthetic_bus_locations.csv`. The 2,345 transmission-route features in `geography/synthetic_transmission_routes.geojson` match their from/to bus positions to within 1 mm. These are synthetic grid locations and modeled corridor proxies.

Wind uses the Houston study’s **route_fixed_count** geometry. It samples 61,245 modeled tower positions along **801 corrected corridors**, and 72,257 along **1,116 documented straight-line fallbacks**. The study excluded another 428 circuits from wind damage, including 170 with a candidate corridor in the geometry file. The 861 transformer branches receive no wind line failure. Inspect `data/wind_route_inventory.csv` for the role and sample count of each transmission circuit. In the GeoJSON, `assessment_uses_candidate` identifies a corrected path actually used for wind. All 1,917 circuits included in wind calculations already have modeled towers (3 to 1,294 per circuit). The median straight-line distance between consecutive tower positions on the same circuit is approximately 322 m. The 200 m placement rule for missing towers had no eligible circuits in this inventory. Run `python check_assignment.py` to repeat the bus, route, station and off-chord wind assignment checks.

At each position, the assignment module converts mph to m/s and compares wind direction with the local corridor bearing. It interpolates the original Genesis tower fragility table (`data/wind_fragility.csv`) at the nearest tabulated attack angle. Applying that speed curve to supplied gusts is a modeling assumption; the package has no event-specific gust-duration calibration. Within each three-hour period it takes the largest tower failure probability across available snapshots, then combines tower survival probabilities along each circuit. Circuit survival accumulates across periods with observations. Each of the 200 draws assigns a repeatable uniform random threshold to each circuit. The circuit fails when its cumulative failure probability exceeds that threshold and stays failed for the rest of that draw. For example, a cumulative probability of 0.25 means about one quarter of draws should lose the circuit. Within-block maxima apply for the whole block. A block with no wind observation adds no new exposure.

### Previously assigned inputs

Prepared station-depth and circuit-probability CSVs are also accepted. `python make_templates.py "my inputs"` creates blank templates for these two formats. The geographic formats above bypass this step.

### Choose the substation flood fragility

**Every run with a flood file requires `--fragility whole-station` or `--fragility two-bay`**, including combined runs and input checks. Fragility is the probability that a substation loses service at a given peak water depth. Choose it independently of the power model (SCUC or DC) and solver (HiGHS or CPLEX). Omit this option for intact and wind-only runs.

| Choice | When to use it | How the station loses service |
|---|---|---|
| `whole-station` | Use a single station-level relationship for a system screening study or to reproduce the project’s historical whole-station comparison. | The same Tiwari–Wang lognormal curve applies to every assessed station. At 1.20 m above ground, the probability of complete loss is 50%. Log-depth dispersion is 0.40. This option uses no bay geometry or station protection target. |
| `two-bay` | Study how redundant electrical bays, equipment heights or station-specific protection affect flood outages, or reproduce the previous simulator’s flood behavior. | The two bays have separate controls. The station disconnects once both bays fail. Equipment geometry and the station’s protection target determine the curve. With the bundled geometry and a zero protection target, about 0.45 m gives a 50% probability of complete loss. |

To compare the assumptions, run the same flood twice. Use separate output folders and keep the depth file, 200 draws, time window, demand, power model and solver identical.

```sh
python simulate.py --flood "my inputs/flood.csv" --fragility whole-station --output whole_run
python simulate.py --flood "my inputs/flood.csv" --fragility two-bay --output bay_run
```

Compare `flood_failed_stations` and `unserved_mwh` in the two `intervals.csv` files. Each `summary.json` records the fragility selection. Switching fragility changes the simulated grid damage. The separate Houston customer-outage estimator retains its fitted coefficients.

### Prepared flood input

| Column | What to enter |
|---|---|
| `start_hour` | Whole hours elapsed since the simulation starts, beginning at 0. A 192-hour file has hours 0 through 191. |
| `station_id` | Exact synthetic station identifier from `data/stations.csv`, such as `SYN_ST_7002`. |
| `depth_m` | Surface water depth **above local ground**, in metres. Enter 0 for a known dry site. A blank means missing and fails the input check. |

For example, a row reading `0,SYN_ST_7002,0.30` means 30 centimetres of water at that station in the first hour.

Supply one row per hour for each of the 150 listed stations, or 28,800 rows for eight days. Row order is flexible.

The flood module takes each three-hour block's maximum depth and tracks the highest depth reached so far. The block uses that damage state for all three hours. In both models, that peak depth determines a station outage probability. A station fails when the probability exceeds its fixed threshold for the selected draw. Only listed stations receive flood exposure. The simulator uses all 200 rows of station thresholds in each standard run. The optional diagnostic `--draw N` reproduces just one numbered history (1–200) for wind, flood or combined cases.

### Prepared wind input

| Column | What to enter |
|---|---|
| `start_hour` | Whole elapsed hour of a snapshot. The template uses 0, 3, 6, …, 189. |
| `from_bus`, `to_bus`, `circuit` | The three integer identifiers together select one line in `data/lines.csv`. Preserve endpoint order and circuit number, including for parallel lines. |
| `failure_probability` | Cumulative probability of failure by this snapshot, from 0 to 1. Use 0 for certain survival so far or 1 for certain failure. |

For example, `12,1001,1064,1,0.60` means a 60% failure probability at hour 12 for circuit 1 between synthetic buses 1001 and 1064.

Supply all 3,206 circuits exactly once at each supplied snapshot. You can remove whole snapshots if your inputs are less frequent. At each three-hour interval start the simulator uses the highest probability reported through that time. Before the first snapshot, the probability is zero. After the last snapshot, it holds the last cumulative value. On the bundled grid only the 1,917 historically represented circuits receive wind damage. Use zero for omitted lines and transformer branches. The simulator ignores nonzero probabilities on those branches and records how many were excluded. Each draw samples failures independently across circuits, conditional on the same supplied wind field. A circuit’s threshold stays fixed across time and across matching scenarios. Wind-only and combined runs therefore give that circuit the same wind outcome for a given draw. A combined run pairs wind draw 1 with flood draw 1, and so on through 200. Wind and flood damage thresholds are generated separately. There is no repair during the simulation.

## What the modules do

| Module | Inputs and purpose | Output |
|---|---|---|
| Grid and demand | `simulation_inputs.py` reads `buses.csv` (base demand in MW and station IDs), `lines.csv` (endpoints, circuit, reactance and MW rating), `generators.csv` (capacity, costs, initial state and operating limits), and `demand.csv` (three-hour start and dimensionless load factor). | Demand and available grid equipment in each period. |
| Flood damage | `mechanism_fragility.py` combines your depth file with `stations.csv` (prior peak and protection target, metres), `prototype.json`, `geometry.json`, and `station_threshold_draws.csv` (repeatable damage thresholds). | Both fragility choices disconnect a failed station’s load, generators and attached lines. Only the two-bay choice uses equipment geometry and protection targets. |
| Hazard assignment | `hazard_assignment.py` assigns geographic winds to line corridors, applies wind vulnerability, and converts flood maps or gauge measurements into station depth histories. | Cumulative circuit failure probabilities and hourly station depths. |
| Wind damage and combined case | `simulation_inputs.py` accepts geographic fields or prepared circuit probabilities. Combined runs apply both station and line outages to the same grid. | One available network per draw and period. |
| SCUC, default | `power_models.py` chooses generator on/off states and output to meet demand, accounting for costs, ramps, minimum up/down times and line limits. It plans two three-hour periods ahead and implements the first. Each island has its own power balance. | Generation, commitment and unmet demand. Security constraints cover the specified damaged network. |
| DC dispatch | The same module uses a linear, lossless approximation of power flow and minimizes unmet demand subject to available generator capacity and transmission limits. Each period is solved independently. | A faster capacity-and-network comparison. It omits generator start decisions, minimum output and ramp limits. |
| Ensemble and report | `ensemble.py` dispatches each draw and preserves its own generator history in SCUC. `run_report.py` uses the resulting electrical and hazard outputs. | One PDF report per completed run, plus tables of the individual draws and their averages. |
| Service map | `service_map.py` applies the bundled geographic weights to a completed run on the original grid. | An offline map and tables allocating unserved MW to service areas. |
| Distribution Power Outage Estimator | `distribution_power_outage_estimator.py` uses current-event station flood depths and grid shortfalls for flood and combined cases. | Estimated percentage of customer accounts without power by Houston ZIP and local day for flood cases. Both the map and ZIP estimator run automatically. |

SCUC gives unmet demand a high penalty. If normal unit operating rules make a window infeasible, it retries with costly emergency shutdowns that can override minimum run time and downward ramps. The interval output records the number used in the implemented period. Both solvers use a 5% relative objective-gap tolerance for SCUC.

## Which solver do I need, and how robust are the two modes?

**Both SCUC and DC support HiGHS and CPLEX.** Choose the power model with `--model` and the solver with `--solver`. These options work in the intact, flood, wind and combined scenarios. With no options, the simulator runs intact SCUC for 192 hours using HiGHS.

| Run | Command |
|---|---|
| SCUC with HiGHS | `python simulate.py --model scuc --solver highs` |
| SCUC with CPLEX | `python simulate.py --model scuc --solver cplex` |
| DC with HiGHS | `python simulate.py --model dc --solver highs` |
| DC with CPLEX | `python simulate.py --model dc --solver cplex` |

Both solvers receive the same network equations, costs and operating limits. SCUC uses the selected solver for emergency retries as well. The startup message and `summary.json` identify which solver ran. If CPLEX cannot load or solve the model, the command reports the error.

A local benchmark submitted identical intact-grid equations and bounds to both solvers through separate interfaces. Three single-threaded trials yielded the following median optimization-call times. The network input preparation and the CPLEX matrix-loading step were outside the timers. These are first-window measurements on one Mac. Full-run timings depend on the evolving grid, solver versions, threading and stopping criteria.

| Opening window | HiGHS via SciPy 1.10.1 | CPLEX 22.2 | First-interval unmet demand |
|---|---:|---:|---:|
| DC, three hours | 0.27 s | 0.28 s | 0 MW with either solver |
| SCUC, six hours of look-ahead | 1.86 s | 2.70 s | 0 MW with either solver |

Both SCUC runs used a 5% relative objective-gap target. Their window objectives differed by about 0.03%, with CPLEX finding the lower value. The gap measures uncertainty in optimization cost. It does not measure error in the predicted outages.

DC solves a continuous linear program. It gives a fast estimate of what the available network and generator capacities could deliver. SCUC solves a mixed-integer program. It can detect shortfalls caused by the time needed to increase generator output or keep units running. Both enforce the DC network equations and line limits and can shed demand on an isolated bus. Neither computes AC voltage or reactive-power behavior.

Repeat the following controlled checks with `python check_models.py --solver highs` or `python check_models.py --solver cplex`. They use a two-bus grid, one generator and 30 MW of demand. Each row is independently checked against its expected answer, including total power balance.

| Three-hour test | DC unserved MW | SCUC unserved MW |
|---|---:|---:|
| Connected, adequate capacity | 0 | 0 |
| Only line limited to 12 MW | 18 | 18 |
| Generator starts at 0 MW and can increase by 1 MW/hour | 0 | 27 |
| Failed line isolates demand from a running generator | 30 | 30 |

The last SCUC test also requires and verifies an emergency generator trip. These tests establish specific behaviors. Predictive accuracy for an actual storm depends on demand, operating conditions, and hazard and damage inputs.

## Read the results

- **Demand, served and unserved MW** are average power for a three-hour period. For example, 10 MW unserved for three hours contributes 30 MWh of unserved energy. A baseline may have unmet demand from grid or generator limits. Compare with the matching baseline to assess the change associated with a hazard.
- **Simulation report.pdf** is the starting point for a reader. It shows the inputs, damage, electric service, uncertainty and applicable geographic and customer estimates. A 5th–95th percentile band describes the middle 90% of the simulated outcomes conditional on the storm input.
- **summary.json** records the number of draws, mean total unserved MWh, peak of the mean shortfall curve (`peak_unserved_mw`), and mean of the individual draws’ peaks (`mean_draw_peak_mw`). These peaks can differ when the worst interval occurs at different times. **intervals.csv** gives mean demand served and unserved, unserved energy, equipment failures and emergency generator trips for each interval. Fractional counts are averages across draws.
- **draw_intervals.csv** and **draw_totals.csv** retain individual draw outcomes. Match the `draw` column across runs to compare the same realization. **daily_energy.csv** groups three-hour periods into elapsed days. **station_exposure.csv** and **wind_circuit_exposure.csv** give each asset’s final failure probability and the fraction of draws in which it failed, for the applicable hazards.
- **grid_results.npz** contains one row per interval for unmet MW by bus and generation by generator. The bus order is included. Generator columns follow `generators.csv`. A standard hazard run stores the mean MW across draws. SCUC saves the share of draws committed for each generator (`commitment_fraction`), or its on/off decision (`commitment`) for a single history.
- Open `baseline/Service map/Outage map.html` in a browser. Geographic allocations describe the synthetic grid and include unmapped demand.
- Supplying `--flood` selects the flood case automatically and requires an explicit fragility choice. Supplying both hazard files selects the combined case. Set `--start-utc` to the start of your data. Each flood or combined run writes `Houston ZIP outage estimates.csv` for its actual dates. Each row gives the ZIP, local date, hours covered, percentage of requested energy unserved, demand-weighted peak station depth, station coverage percentage, and estimated customer outage percentage. Partial days use the available hours. Outputs exclude ZIPs with no allocated demand.
- The flood estimator fits two nonnegative coefficients to log-transformed shortfall and depth using 933 Houston ZIP-days from Harvey, August 27–31. Station coverage is the fraction of ZIP base demand allocated to monitored stations. Unmonitored demand contributes no depth signal. At zero coverage, only the electrical shortfall contributes. The calibration targets daily all-cause outage reports with unknown observation hours. On September 1, held out from fitting, mean absolute error was 1.23 percentage points across 163 ZIPs, versus 1.06 for always predicting zero. Accuracy for other floods is unverified.
- For intact and wind-only cases, runs covering August 27, 2017, midnight to 7 p.m. Houston time produce `Houston ZIP outage estimates.csv`. The estimator allocates the run’s unserved and requested energy to ZIPs for those 19 hours, then applies the historical Harvey fit. Estimates for other hazard assumptions still use Harvey’s fitted local conditions. ZIPs with zero allocated demand have no defined percentage and are omitted.
- For intact and wind-only cases, runs outside or only partly covering that window produce `Harvey historical reference ZIP estimates.csv` from the archived ensemble. This file is a historical reference independent of the current simulation. The service map always describes the current run.
- Use `--grid-only` to skip the geographic service map and Houston ZIP estimator, including when working with a different grid. The simulator still writes a PDF covering the hazard and electrical results. The standalone commands still work on their original inputs.

## The five sections of each report

1. **Software introduction and function.** The opening figure explains the workflow for the selected hazard. Combined runs include both the flood and wind figures. The intact baseline introduces the grid model.
2. **Hazard information.** The report identifies the study window, input files and assessed inventory. Section 2 opens with a geographic map for each supplied hazard grid. Every valid native cell contributes its peak over the selected time window. The map separates dry or calm cells from missing coverage and reports cell-level statistics. Flood runs also show peak depths at the assessed substations. Geographic wind runs report sampling, direction treatment and the highest assigned gust when recorded. Prepared wind files supply circuit probabilities directly.
3. **Fragility functions.** Flood runs plot the selected substation response to water depth. Wind runs show tower responses to gust speed at five attack angles and explain how tower survival determines circuit survival.
4. **Asset damage results.** Each assessed station or wind circuit enters one band according to its final modeled failure probability. The bands are [0, 0.2), [0.2, 0.4), [0.4, 0.6), [0.6, 0.8) and [0.8, 1]. The first includes zero, and the last includes one. The bundled wind inventory includes 1,917 assessed circuits. The 428 omitted lines and 861 transformer branches sit outside these counts. A separate table compares the expected failure count with failures realized across the draws.
5. **Power grid performance.** The report gives the mean, minimum and maximum across draws for total unserved energy (MWh), average unserved power (MW) and peak unserved power (MW). The statewide map shows electrical energy unserved by Texas Census block group. A Houston map and ZIP directory provide individual ZIP results. Each ZIP’s grid loss covers the full run. Customer estimates use the supported Houston window or the local date with the highest mean estimate. If the customer estimator has no current-window result, the map shows the simulated electrical loss by ZIP. `Houston ZIP electrical outages.csv` contains the full-precision values.

**Rebuild a report.** From the simulator folder, run `python run_report.py "path to completed results"`. This updates the PDF using the saved simulation and draw tables. If you used a custom grid inventory, add `--data "path to original grid inputs"`. No dispatch solve or original event file is needed. Results from the earlier 200-draw release can be rebuilt when the original tables and matching grid inventory are available.

**Full-grid hazard maps.** A run with NetCDF or a dated GeoTIFF manifest automatically maps every source cell for the selected hours. Complete rectangular grid-point CSVs produce a cell map. Irregular station or gauge observations produce a point map. Water-surface elevations retain their NAVD88 datum. Cells with a finite value in any included snapshot enter the peak calculation; cells missing throughout are gray. Geographic snapshots on different raster grids get separate maps. The ZIP and state boundaries provide geographic context.

If the electrical run uses prepared station depths or circuit probabilities, provide the matching geographic source using `--flood-grid` or `--wind-grid`. Both options work with `simulate.py` and `run_report.py`. For example:

```sh
python run_report.py "results/Houston flood" --flood-grid "inputs/hourly_depth.nc"
```

A companion can use the same geographic formats as the hazard input, or a single georeferenced GeoTIFF of the **peak for the exact run window**. For a precomputed GeoTIFF, supply dataset tags `start_utc`, `hours`, `snapshots` (positive number of contributing snapshots), `field` and `units`. Accepted fields are `depth_m` or `water_surface_navd88_m` in m, and `gust_mps` or `wind_speed_mps` in m/s. An optional `source` tag records provenance. For a companion NetCDF with a custom field name, use `--flood-grid-variable` or `--wind-grid-variable`. A companion wind field named `wind_speed_mps` is labeled wind speed. Install `requirements-maps.txt` to read NetCDF or GeoTIFF. After the first render, `Flood hazard map.npz` or `Wind hazard map.npz` in the run folder preserves the full peak field and its map coordinates for later report rebuilds.

The ZIP display boundaries come from the Houston Advanced Research Center and CenterPoint Energy Harvey layer. The two supplied workflow figures illustrate the methods. Results for the current run begin in section 2.

## How the run report compares with the Harvey Case A and Case B report

The reference compares several experiments. Each simulator report describes one scenario, one storm input set, one electrical model and one time window. The electrical network covers Texas. The bundled flood inventory assesses 150 Houston-area stations, matching the geographic scope of Case B. Case A assessed 1,247 statewide stations.

| Reference element | What one simulator run provides | What a wider comparison needs |
|---|---|---|
| Study setup and storm inputs | UTC window, case, model, solver, fragility, grid size, input filenames and number of draws. Geographic inputs also produce assignment details in the summary. | The scientist supplies the weather or hydraulic model, native grid resolution, vertical datum, boundary conditions and gauge validation. A 30 m flood map has 30 m cells. Gauge readings are point observations with their own locations and datum. |
| Flood exposure and fragility | Peak depth distribution, station exposure map when coordinates are available, depth exceedance counts, and complete station-loss curves. The two-bay report also gives the expected number of stations losing exactly one bay. | Statewide Case A needs its larger inventory, location and threshold files, and matching depth inputs. The full-grid map reports covered cells and cells exceeding 1 m when a depth grid is supplied. Channel masks and 3 × 3 off-channel sensitivity require additional spatial processing. |
| Damage and uncertainty | Estimated probabilities and sampled frequencies, failed equipment counts through time, and draw-level results. The wind report includes the range of failed circuits, with directional fragility applied when geographic wind directions are supplied. | Conditional uncertainty covers equipment damage for the supplied storm. Separate wind or flood forcings are needed to quantify weather uncertainty. |
| Electrical service and timing | Three-hour shortfalls in MW, total and daily unserved MWh, peaks and percentiles across draws, and the portion at flooded stations versus elsewhere on the network. | To attribute an incremental loss to one hazard, compare intact, wind-only, flood-only and combined runs under matching operating conditions. |
| Geographic service impacts | A Texas Census block-group map of mean unserved energy in MWh, mapped and unresolved totals, an interactive map and underlying tables. | Reference maps expressed as percentages of local requested energy need compatible geographic demand denominators. |
| Houston customer outages | The PDF maps supported Houston ZIPs and lists their full-run electrical losses. For supported windows it also lists estimated customer outage rates by ZIP and counts ZIPs at or above 5% on the highest-mean day. Flood and combined estimates apply the fitted estimator to ensemble-mean shortfall and observed or modeled input depths. | ZIP difference maps, scenario-to-scenario threshold crossings and comparison with measured customer outages require matched scenario outputs and independent observations for validation. Display boundaries for the Houston ZIPs are included. |
| Resolution and sensitivity comparisons | Numbered draws, interval results and totals support paired comparisons. | Run each grid resolution, domain or fragility separately, then compare the matched draws. A single PDF does not estimate cross-case differences or their Monte Carlo error. |

## Release checks

The 200-draw Houston comparison used the first 72 hours of the archived 30 m Harvey station-depth series, two-bay fragility, DC dispatch and HiGHS. The run reproduced Case B’s mean unserved energy (25.01 GWh), mean individual peak (1,117.81 MW), and mean final number of failed stations (8.355). This comparison checks the electrical calculation for that input and window.

A six-hour wind test set one circuit’s cumulative failure probability to 25% and then 65%. It failed in 52 and then 125 of 200 draws. Wind-only and combined runs produced identical wind failures for each draw, and a single-draw replay reproduced its combined SCUC result. Run `python check_ensemble.py` for repeatable checks of sampling, persistent failure, and the effect on service when a failed line disconnects demand in DC and SCUC.

The geographic input checks exercised time-stamped gauge and gust CSVs, rectilinear and curvilinear NetCDF fields, and GeoTIFFs in geographic and projected coordinates. Smoke runs used raw inputs through SCUC and DC with both substation fragilities. A localized gust 3.86 km from a straight endpoint chord reached the modeled circuit on its corrected corridor. Only static locations, route samples, and vulnerability parameters ship with this release.

A fresh Python 3.10 environment on Apple Silicon installed the listed dependencies and ran the extracted package without CPLEX. Short tests exercised both models in all four scenarios, using external synthetic inputs for the hazard cases. The service map, ZIP estimator, blank templates, and rejection of missing or malformed hazard data were checked. The 192-hour intact SCUC and DC baselines completed all 64 intervals with power balance verified under HiGHS and licensed CPLEX 22.2. Both solvers also passed the controlled model checks and short runs with externally supplied flood and wind inputs. Windows and Linux installation steps have not been exercised in this release check.

## If something goes wrong

| Message or symptom | What to do |
|---|---|
| Python command unavailable | Install Python 3.10 and reopen the terminal. Use the installation command for your operating system. |
| Missing software | Activate the environment and run `python -m pip install -r requirements.txt` there. |
| Cannot find simulate.py | Open the terminal in the extracted folder that contains the file. |
| Missing file, column, time or ID | Start with a fresh template, fill the value column, keep the headings, and rerun the same command with `--check`. Enclose paths containing spaces in quotes. |
| Output folder exists | Choose another name with `--output`. |
| SCUC takes longer than the practice run | SCUC solves a scheduling problem for each distinct grid and operating state. A 200-draw storm run can take much longer than the intact baseline. Progress is printed after each completed period. The DC practice run provides a quick installation check. |

The release includes the synthetic ACTIVSg2000-based grid and operating inputs adapted from the project’s Genesis Texas model, Houston equipment assumptions, prepared service-area weights and frozen estimator parameters. The code and solver run locally. Public redistribution of inherited code and datasets requires confirmation of their licensing terms.
