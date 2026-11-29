# Texas7k Hurricane Power Outage Simulator

The default grid is the August 2021 Texas7k case. It contains 6,717 transmission buses, 9,140 active AC branches, 731 generating units and 4,894 synthetic substations. Of the 5,095 load records, 4,511 connect to 4,501 SMART-DS distribution substations and 584 represent direct transmission loads. The source snapshot requests 74,666.52 MW, including 59,754.42 MW at distribution connections. The included Harvey demand curve scales that snapshot every three hours.

The simulation measures power delivered to the distribution connections. At a bus with multiple loads, each receives its share of the bus's delivered MW in proportion to its requested MW. A shared SMART-DS substation receives the sum from its published connections. The published station masters reference 16,044 downstream feeders. Substation totals are allocated to downstream feeders in proportion to native OpenDSS load kW. This representation supports transmission outage studies. Internal feeder damage, distribution voltage constraints, protection and switching require a feeder power-flow study.

## Statewide transmission routes

Figure 1 shows substations as copper dots over the corrected routes and remaining straight connections. Dots coincide where substations share coordinates. Labeled diamonds mark cities. [Open Figure 1 (PDF)](Texas7k%20statewide%20transmission%20routes.pdf)

The straight line correction was applied to the endpoints and nominal voltages of all 7,173 Texas7k line circuits based on HIFLD transmission data. It selected 1,591 mapped corridor proxies, retained 5,578 straight connections, and recorded four co-located circuits as points. The selected paths are geographic estimates for the synthetic grid. [GIS routes](texas7k_data/transmission_routes.geojson) · [Coverage and method](texas7k_data/transmission_route_summary.json)

Raw geographic wind inputs sample these routes with the existing support count per circuit and the local direction of each segment. The Houston flood-only model samples depth at stations and dispatches on the electrical network.

## Run the simulator

Texas7k includes DC power flow and security-constrained unit commitment (SCUC). The default is DC dispatch with HiGHS. Select `--model scuc` for unit commitment with CPLEX. Flood and combined wind–flood runs use linear whole-station fragility by default.

Open a terminal in the extracted simulator folder with 64-bit Python 3.10. Install the dependencies, check the bundled grid and solver, then run a three-hour practice case using the Houston flood input.

```sh
python -m pip install -r requirements.txt
python simulate.py --model dc --check
python simulate.py --model dc --hours 3 --flood "Harvey inputs/houston_30m.csv" --output "Results/practice"
```

Open `Simulation report.pdf` in `Results/practice` for the outage and damage results, or `Texas geographic outages.html` for the statewide map. Use a new output folder for each run. Omit `--output` to create a timestamped folder under `Results`.

HiGHS comes with SciPy. For SCUC, install IBM ILOG CPLEX Optimization Studio 22.2.0 with a license that supports the full grid size. From the same Python environment, install the matching Python runtime, point it at your Studio installation, and check it against the bundled grid. DC dispatch can also use licensed CPLEX with `--model dc --solver cplex`.

```sh
python -m pip install -r requirements-cplex.txt
docplex config --upgrade "path to your licensed CPLEX Studio"
python simulate.py --model scuc --check
```

### Choose a study

Run without a hazard file for the intact grid. Supply `--flood`, `--wind`, or both for a storm. Texas7k starts August 25, 2017 at 00:00 UTC and uses **hourly dispatch over 192 hours** by default. Choose a whole-hour duration divisible by the dispatch interval. Use `--dispatch-minutes 180` for the three-hour benchmarks below or `--dispatch-minutes 15` for 768 quarter-hour intervals over 192 hours. The archived hourly demand shape preserves the energy of each original three-hour demand block.

The following command runs the 192-hour DC benchmark with the 30 m Houston flood input and all 200 draws.

```sh
python simulate.py --model dc --solver highs --hours 192 --dispatch-minutes 180 --flood "Harvey inputs/houston_30m.csv" --fragility linear --sampling lhs --seed 20261124 --output "Results/Houston"
```

For a combined wind and flood study, check the inputs and solver first. Remove `--check` to run all 200 draws. For a shorter trial, replace `--hours 192` with `--hours 24 --draw 1`.

```sh
python simulate.py --model dc --hours 192 --dispatch-minutes 180 --flood "Harvey inputs/houston_30m.csv" --wind "Harvey inputs/wind_2km.csv" --check
```

The statewide 1 km Harvey flood inputs include an archived 72-hour series and a 192-hour series from the same producer. The first 72 source frames match byte for byte. The 192-hour folder contains the hourly station depths, a peak flood map for the same window and the source checksums. Install the map dependencies with `python -m pip install -r requirements-maps.txt` to use the GeoTIFF overlay. The following command runs the full statewide case with 200 randomized Latin hypercube draws, hourly DC dispatch with HiGHS, and linear whole-station fragility.

```sh
python simulate.py --flood "Harvey inputs/Statewide 1km 192h/texas_native_1000m_192h.csv" --flood-grid "Harvey inputs/Statewide 1km 192h/Texas 1km 192h peak flood depth.tif" --output "Results/statewide DC flood"
```

Use quarter-hour dispatch for more frequent electrical updates.

```sh
python simulate.py --model dc --dispatch-minutes 15 --flood "Harvey inputs/houston_30m.csv" --output "Results/Houston quarter-hour"
```

The legacy 2,000-bus grid retains its 180-minute default. Prepared Harvey wind probabilities keep their original three-hour timing. For a historical Texas7k storm replay, use `--dispatch-minutes 180 --sampling random` and its original fragility and wind settings.

For the archived 72-hour Harvey comparison, run from the extracted simulator folder. Its prepared wind probabilities use the original straight connections. Use a new output folder for each scenario.

```sh
python simulate.py --model dc --hours 72 --dispatch-minutes 180 --output "Results/intact"
python simulate.py --model dc --hours 72 --dispatch-minutes 180 --sampling random --flood "Harvey inputs/houston_30m.csv" --fragility two-bay --output "Results/flood"
python simulate.py --model dc --hours 72 --dispatch-minutes 180 --sampling random --wind "Harvey inputs/wind_2km.csv" --output "Results/wind"
python simulate.py --model dc --hours 72 --dispatch-minutes 180 --sampling random --flood "Harvey inputs/houston_30m.csv" --fragility two-bay --wind "Harvey inputs/wind_2km.csv" --output "Results/combined"
```

Use `--wind-rule threshold-0.5` to reproduce the historical deterministic circuit-failure rule. A fixed threshold for each asset and draw makes its failures persistent.

## Choosing a power system model

Both models use lossless DC transmission flow, balance active power at each bus, and enforce branch thermal limits. A flooded station disconnects its load, generators, and incident branches. A failed transmission circuit removes that connection. Power can reroute over the surviving network up to its ratings. The 7K model measures delivery at transmission loads and feeder connections.

### DC power flow for rapid outage screening

Select `--model dc` for DC dispatch with HiGHS. Each interval independently minimizes total unserved MW. Any available generator can supply between zero and its maximum output immediately. For the same demand and damage, this gives a lower bound on **total statewide unserved MW** before subtracting the flood-free baseline. Use DC dispatch to screen many storm scenarios or compare sampling methods.

### Base-case unit commitment for generator scheduling

Select `--model scuc` to schedule generators with CPLEX. Base-case security is the default for SCUC and was used for both Houston benchmarks. Base-case unit commitment selects which generators run and their output, accounting for minimum output, ramp rates, minimum up and down times, start and stop costs, and production costs. Its objective places a high penalty on unserved energy. At each update it plans the current and next interval where available, using forecast demand and the damage known at the start. It implements the first interval and carries generator status and output forward. Use this formulation when generator operating limits matter to the outage estimate.

After the CPLEX input check above, run a single Houston flood draw on this branch with the following command.

```sh
python simulate.py --model scuc --solver cplex --scuc-security base-case --hours 24 --dispatch-minutes 180 --flood "Harvey inputs/houston_30m.csv" --draw 1 --output "Results/Houston SCUC trial"
```

For the 192-hour, 200-draw Houston base-case study, use the following command.

```sh
python simulate.py --model scuc --scuc-security base-case --hours 192 --dispatch-minutes 180 --flood "Harvey inputs/houston_30m.csv" --fragility linear --sampling lhs --seed 20261124 --scuc-workers 8 --scuc-checkpoint "checkpoints/houston-192h.sqlite" --output "Results/Houston SCUC 192h"
```

Each worker solves one independent scheduling window at a time with one CPLEX thread. To resume an interrupted run, repeat the command using the same simulator version, grid, inputs, settings, and checkpoint path. To study an additional single branch or generator outage, select `--scuc-security n-1` and use a separate checkpoint and output folder.

### Runtime on the 7K Houston flood case

Both models used the same 30 m Hurricane Harvey flood depths and linear whole-station fragility on the Texas7k grid. The benchmark covered 72 simulated hours starting August 25, 2017 at 00:00 UTC, with 200 randomized Latin hypercube draws and 24 three-hour dispatch intervals. Each model also solved a matched flood-free baseline.

| Model | Solver configuration | Total elapsed time |
|---|---|---:|
| DC power flow | HiGHS, 8 worker processes | 18 min 06 sec |
| Base-case unit commitment (SCUC) | CPLEX, 6 worker processes | 3 hr 24 min 40 sec |

With these worker counts, SCUC took **11.3 times as long** as DC power flow. The DC timing covers a fresh run through report generation. The SCUC timing covers the original launch through completion, including one checkpoint restart. The resumed dispatch took 1 hr 21 min 25 sec and reused 1,290 previously solved scheduling windows.

### 192-hour Houston flood outage and runtime comparison

The 192-hour benchmark extended the same 30 m Houston flood case from August 25, 2017 at 00:00 UTC through September 2 at 00:00 UTC. Both models used linear whole-station fragility, the same 200 randomized Latin hypercube damage draws (seed `20261124`), and 64 three-hour dispatch intervals. The statewide figures measure flood-attributable outages. Both flood-free baselines had zero unserved energy.

| 192-hour result | DC power flow (HiGHS) | Base-case SCUC (CPLEX) |
|---|---:|---:|
| Mean statewide unserved energy | 77.44 GWh | 77.87 GWh |
| 5th–95th percentile of unserved energy across draws | 41.34–124.71 GWh | 41.47–125.82 GWh |
| Peak of the mean statewide outage | 688.2 MW | 703.3 MW |
| First three-hour interval at peak (hours from start) | 135–138 | 111–114 |
| Peak estimated Houston customer accounts without power | 71,579 | 72,306 |
| Worker processes | 2 | 6 through hour 72, then 8 |
| Total elapsed runtime across stages | 2 hr 36 min 08 sec | **10 hr 19 min 02 sec** (sum of displayed stage times) |

SCUC estimated **0.43 GWh more unserved energy (+0.55%)** over the event. Its mean outage peaked 24 hours earlier and 15.1 MW higher. The runs used identical station damage histories across all 12,800 draw-intervals.

The first 72 hours of SCUC took **3 hr 24 min 40 sec**, including one restart. **SCUC resumed from the 72-hour checkpoint** and took another **6 hr 54 min 22 sec** to restore 2,354 scheduling windows, solve 8,040 new windows for the remaining 120 hours, and generate the 192-hour report. The total adds those two elapsed times and excludes the idle gap between stages. DC ran concurrently with the resumed SCUC stage, starting with an empty cache. Its elapsed time includes report generation from the saved dispatch solutions.

## Flood-attributable outage

Flood and combined runs pair each draw with a flood-free dispatch at the same demand and with the same wind damage. A flood-only reference uses the intact grid. When wind is also present, its outages occur in both histories.

Flood-attributable MW equals the signed difference in unserved power between the two histories. Before the first flood-caused station failure in each draw, both histories share the same dispatch and the difference is exactly zero at every location. After damage, redispatch can reduce shedding in some areas, and damage at one station can interrupt service elsewhere. Total shedding includes the flood-free baseline.

- `draw_intervals.csv` and `intervals.csv` include `flood_free_unserved_mw`, `flood_attributable_mw` and their duration-weighted MWh. The former gives individual draws and the latter gives their weighted averages. `draw_totals.csv` and `summary.json` give event energy.
- The substation archive adds `flood_attributable_mw_0000`, etc., in the same draw and station order as gross shedding. The ZIP and block-group archives also store signed change by interval and event. Use `read_geographic_interval(archive, t, 'flood_attributable_mw')` to restore all area columns. ZIP event and interval tables include the corresponding per-draw energy and weighted statistics.
- The flood-run PDF shows the signed outage curve and total shedding separately. The statewide ZIP figure and interactive map select the interval and draw affecting the most named ZIPs by flood-attributable increase above 0.000001 MW. Other draws are compared at the same time. `statewide_geography.flood_attributable_zip_coverage` records this selection. The original gross outputs retain their own field names and coverage counts. Historical runs can be read with their original definitions.

## Choose a sampling method

| Command option | Design and interpretation |
| --- | --- |
| `--sampling lhs` (Texas7k default) | Randomized Latin hypercube. Each sampled station or circuit receives one threshold in each of 200 equal probability intervals. The simulator independently shuffles the intervals across draw IDs for each asset. [McKay, Beckman and Conover (1979)](https://doi.org/10.1080/00401706.1979.10489755) |
| `--sampling random` | Independent random thresholds. The original Texas7k random histories can be reproduced with the default seed `20261124` and the same inputs and settings. The historical 2,000-bus grid retains this default. |
| `--sampling control-variate` | Uses the same histories and electrical results as `random` for the same seed. It estimates the mean number of damaged stations and circuits at each dispatch using the known expected total failed at the last dispatch. A full run writes raw and adjusted means, their Monte Carlo standard errors, and the coefficient to `control_variate_damage.csv`. |
| `--sampling importance` | Each stochastic hazard independently uses a 50/50 mixture of the original distribution and one that triples final-dispatch failure odds for up to eight exposed assets. Ranking uses failure probability times survival probability times station base demand or circuit rating. These are proxies for the potential impact on delivery. The run summary records the selected assets and probabilities. [Defensive mixture sampling background](https://doi.org/10.1080/01621459.2000.10473909) |

Set `--seed` to repeat a design or use another nonnegative seed for an independent replication. To replay a realization, supply the original method, seed, hazard inputs, time window and dispatch settings along with `--draw N`. This selects draw N from the original 200-draw design. The intact case and wind-only threshold-rule case each use one deterministic history. In a combined case using the wind threshold rule, the flood histories still use the selected sampler.

**Reading weighted results.** In `draw_totals.csv`, `draw_intervals.csv` and `substation_draw_intervals.npz`, `likelihood_ratio` is the target probability density divided by the sampling density. `normalized_weight` is that draw’s share of their sum. Each saved draw keeps its physical MW and MWh. Multiply each draw’s output by its normalized weight and sum to reproduce an ensemble mean. For the probability of exceeding an outage threshold, sum the normalized weights of the draws exceeding it. In importance runs, the summary reports effective sample size as `1 / sum(normalized_weight**2)`. The self-normalized estimates can have finite-sample bias. A single-draw replay has unit normalized weight and retains its original likelihood ratio.

The control-variate coefficient uses persistent failures and independent asset thresholds. If an asset has failure probability `p_t` at a dispatch and `p_T` at the last dispatch, their failure indicators have covariance `p_t * (1 - p_T)`. Dividing the sum of these covariances for an asset group by the variance of final total failures gives the group’s coefficient. The adjusted estimate subtracts the coefficient times the difference between observed and expected final total failures from the raw mean. When the final count is deterministic, the coefficient is zero. Standard errors in this file measure uncertainty in an estimated **mean**. The outage bands in the report describe variation **across draws**. For uncertainty in a Latin hypercube mean, compare independent seeds.

## Asset fragility models

Flood fragility gives the probability of complete station failure at the running maximum depth above local ground. A station retains the same sampled threshold throughout a draw.

| Texas7k flood option | Probability of complete station loss |
| --- | --- |
| `--fragility linear` (default) | Zero through 0.20 m, increasing linearly to 50% at 1.60 m and 100% at 3.00 m, then constant. This is the project’s reconstruction of the Italian high-voltage station curve in section 2.2.3 and Figure 3. [Asaridis et al. (2025)](https://doi.org/10.1016/j.ijdrr.2025.105353) |
| `--fragility lognormal` | Zero at zero depth. At positive depth `h` in metres, the probability is the standard normal CDF of `ln(h / 1.20) / 0.40`. The project uses 1.20 m as the median and 0.40 as the log dispersion, following the paper’s assumed substation parameters and Figure 8. [Tiwari and Wang (2025)](https://doi.org/10.1109/NAPS66256.2025.11272345) |
| `--fragility two-bay` | Both bays must fail to disconnect the station. The model combines control-room, panel, transformer and electrical-clearance responses and accounts for their protection elevations. Credit to Ge Ou’s lab at the University of Florida. This model is under development and calibration. |

Historical commands using `--fragility whole-station` select the same lognormal model. Use `--whole-station-median`, `--whole-station-lower-beta` and `--whole-station-upper-beta` to set the lognormal median and dispersions for a sensitivity run. For Texas7k two-bay runs, the default `--design design-2ft` raises the designated equipment target to the design depth plus two feet at 146 sites. Other choices are `prototype`, `design-0ft` and `design-6ft`.

For geographic wind input, each modeled transmission support uses the original directional tower–line failure table. The software interpolates the speed curve for the nearest available angle (0°, 30°, 45°, 60° or 90°). Without supplied direction it uses the largest probability across the angles. Probabilities along a circuit combine through the product of support survival probabilities. Xue et al. derived the curves for mean wind at 10 m. The geographic gust reader uses the supplied gust speed directly, so using a short-duration gust as the intensity is a modeling assumption. Prepared circuit probabilities enter directly. [Xue, Mohammadi, Li, Sahraei-Ardakani, Ou and Pu (2020)](https://doi.org/10.1016/j.ress.2020.107079) · [RHIMAL-UF’s original tower fragility table](https://github.com/RHIMAL-UF/DataEngine_HurricanePower/blob/Online-Version/TL_Fragility.xlsx)

To apply the tower curves to **product-supplied mean wind at 10 m above ground**, select `--wind-intensity mean-10m` with a native NetCDF file. This option confirms the averaging statistic and height from the product documentation when metadata is absent. The reader checks a declared height and time statistic for consistency. It selects a `wind_speed` field or `wind_speed_mps`; use `--wind-variable NAME` for a custom field or to resolve ambiguity. Supply the speed magnitude with its original units. The simulator converts speed units and applies the tabulated curve directly.

```sh
python simulate.py --wind forecast.nc --wind-intensity mean-10m --hours 24 --grid-only --check
```

The default `gust-proxy` mode applies a supplied gust directly as the curve intensity. Geographic CSV and GeoTIFF inputs use this gust mode. Prepared circuit CSVs already contain failure probabilities. The run summary records the selected native intensity and peak assigned speed, and its source-field map labels that wind quantity. A separate `--wind-grid` companion retains its own field and label.

## Inputs and assumptions

- The importer joins the original AUX load records to the LoadMap workbook by bus number and load ID. It verifies every connection, including repeated SMART-DS substation names. The base case uses the August 4, 2021 electrical files.
- The 30 m Houston flood series uses above-ground depth after channel-carve removal. It samples hourly endpoint snapshots at 570 synthetic stations and assigns each snapshot to the preceding hour. The remaining 4,324 stations are held available for this Houston-only flood scenario. Resolution and study-footprint choices affect the result.
- The prepared wind series uses the archived 2 km Harvey field and its angle convention. Straight synthetic line corridors carry support proxies at approximately 0.2-mile spacing. Wind samples farther than 2 km from a field location contribute zero in this scenario. Eighteen three-hour snapshots begin at hour 12, assuming UTC. Transformer wind exposure is zero. These are modeled corridors.
- The archived 180-minute scenarios use the existing three-hour demand factors. They represent a synthetic demand history. The Houston customer-outage estimate was refitted using the Texas7k whole-station flood run and 933 ZIP-days from August 27–31. On September 1, its mean absolute error was 1.162 percentage points across 163 ZIPs. A zero-outage prediction had an error of 1.061 points. The feeder delivery tables report the electrical results directly.

## Use your own storm fields

For NetCDF or GeoTIFF inputs, install the map dependencies from the extracted folder with `python -m pip install -r requirements-maps.txt`. Set `--start-utc` to the effective start of your study and `--hours` to its duration. Supply either hazard or both together. For example, with local files covering the same 24 hours:

```sh
python simulate.py --start-utc 2017-08-25T00:00:00Z --hours 24 --wind gusts.nc --flood hourly_ground_depth.tif --outside-coverage zero --grid-only --check
```

Remove `--check` to run. The default coverage check flags an asset outside the field. Use `--outside-coverage zero` only when you intend to assign zero exposure outside a regional study. Flood inputs need an observation in every simulated hour. Wind damage persists between observations and after the final supplied wind field. The run summary records the observed wind time range so coverage can be checked against the requested duration.

| Geographic input | How assets receive values |
| --- | --- |
| NetCDF surface field | The reader decodes geographic coordinates, units, and valid times for a time series or single forecast cycle. It uses the containing cell on rectilinear latitude/longitude grids and the nearest center within `--point-radius-km` on curvilinear grids. Use `--flood-depth-variable`, `--wind-variable` or `--direction-variable` to identify a field. Flood depth is inundation above ground. Rainfall needs a flood model to produce that depth. |
| Timestamped GeoTIFF | Each georeferenced band supplies one field at one time. Provide a dataset `field` such as `depth_m`, `depth_ft`, `gust_mps` or `gust_mph`, compatible `units`, and an ISO timestamp with UTC offset in each band description or band `time_utc` tag. The reader converts WGS84 asset locations to the native raster CRS and samples the containing cell. |
| Dated GeoTIFF manifest | Supply a CSV with `time_utc` or `start_hour` and `depth_m_file` or `gust_mps_file` naming one-band rasters. Wind can also include `wind_from_deg_file`. Paths resolve relative to the manifest. |
| Geographic point CSV | Supply `time_utc` or `start_hour`, WGS84 `latitude,longitude`, and a quantity such as `depth_m` or `gust_mps`. Wind can include `wind_from_deg`. The default maximum assignment distance is 10 km. |
| Prepared asset CSV | Use `python make_templates.py inputs --hours 72` for the selected grid. Flood requires `station_id,start_hour,depth_m` for every assessed station and hour. Wind requires `from_bus,to_bus,circuit,start_hour,failure_probability` for every circuit at each supplied snapshot. |

Flood depths are assigned at station coordinates. Geographic wind fields are sampled at **modeled support locations** along the selected routes. At hourly and quarter-hour dispatch, the first eligible electrical interval starts at or after the field’s effective timestamp. The documented Houston Inunda hourly end snapshots describe the preceding hour. The reader recognizes the project’s tagged depth GeoTIFFs, applies that one-hour shift, and honors the modeled-domain mask. Other timestamped rasters default to instantaneous observations. An explicit `hourly_end_snapshot` temporal statistic selects the same shift. Unmarked interior NoData is an input error. A series with a declared `mask_meaning=outside_coverage` applies the chosen footprint policy to its mask.

Flood damage uses the observations effective by the start of each dispatch, including at three-hour resolution. An observation between dispatches first affects service at the next dispatch start. Three-hour wind runs retain the historical maximum within each three-hour native wind exposure block. At finer dispatch, tower wind exposure uses the running maximum within that block without adding an independent damage trial at each dispatch. Flood risk at the end of the supplied window and risk at the final electrical dispatch start are recorded separately in `station_exposure.csv`.

## Read a run

| Output | What to read |
|---|---|
| `intervals.csv`, `daily_energy.csv` | Ensemble mean unserved power by dispatch interval (MW) and daily unserved energy (MWh). Multiply interval MW by its duration in hours to get MWh. |
| `draw_intervals.csv`, `draw_totals.csv` | Statewide shortfall by draw and interval, each draw’s event total and peak, and its sampling weight. |
| `grid_results.npz` | Bus-level unserved MW and generator output by interval, averaged across draws using the sampling weights. SCUC also saves generator commitment for a single draw or the weighted fraction of draws committed for each generator. |
| `summary.json` | Run settings and event totals. `dispatch_wall_seconds` measures dispatch for that invocation. The benchmark tables above use elapsed time through report generation. |

**Simulation report.pdf** follows the same five sections as the 2K edition. They cover the software workflow, hazard inputs, fragility functions, simulated asset damage and power-grid performance. For mapped runs, the performance section shows statewide unserved energy by census block group and Houston feeder shortfall by ZIP. The Houston ZIP map and detail tables use the same values saved in **Houston ZIP electrical outages.csv**. Grid loss is the share of requested feeder energy unserved over the full run. The Texas7k appendix covers the feeder connections, available hazard and damage maps, and statewide ZIP outage scenarios.

**Houston customer outages.** The PDF plots estimated accounts without power in the 198 Houston-area ZIP codes. Each ZIP’s share of electrical demand unserved is multiplied by its 2017 customer count. The table pairs each in-window DOE CenterPoint count with the estimate for the dispatch interval containing that snapshot, including the report number, Houston local time and signed difference. The bundled series covers August 26 through September 1, 2017. DOE counts all causes of interruption across CenterPoint’s service territory. The same figures are available in `Houston customer outages by interval.csv` and `DOE CenterPoint customer outage comparison.csv`. [DOE Harvey reports](https://www.energy.gov/ceser/articles/hurricanes-maria-irma-and-harvey-situation-reports-archived-august-26-2017-september) · [HARC / CenterPoint ZIP account data](https://harcresearch.org/research/hurricane-harvey-datasets/)

**load_interface_service.csv** reconciles requested, delivered and unserved MWh at every published connection. **Texas feeder connections.html** maps delivery by dispatch interval. **Texas feeder service.csv** gives downstream feeder totals. **Houston ZIP delivery.html** and **Houston ZIP feeder service.csv** show daily shortfalls for the local distribution connections, allocated by OpenDSS load-bus coordinates and nominal kW. The statewide ZIP results below cover both distribution-connected and direct transmission demand. These are alternative views with overlapping load. To reproduce the separate historical three-hour Houston flood ZIP-rate estimator, select `--estimate-houston-customers`. The run also saves ensemble-mean bus and generator arrays, every draw's interval totals, and a JSON summary.

`station_exposure.csv` gives each assessed station’s ID, WGS84 coordinates, peak depth and end-of-window failure probability. It reports the raw fraction of failed draws (`observed_draw_fraction`) and the estimate using the run’s weights (`estimated_draw_fraction`). The corresponding last-dispatch columns show damage at the final dispatch start. An observation later in the final interval can raise the end-of-window risk before the next dispatch is due. The circuit exposure table also reports the raw and weighted fractions.

### Statewide hazard overlays

**Texas flood hazard overlay.png** and **Texas wind hazard overlay.png** show the highest available intensity at each location during the simulation window. The maps use the corrected Texas7k routes and retain straight connections where a correction is unavailable. All maps use the same statewide extent. The legend distinguishes zero intensity from missing coverage. Combined runs produce a separate figure for each hazard. Both figures also appear in **Simulation report.pdf**.

Geographic storm inputs supply the map directly. Geographic point CSVs are drawn at their reported locations, NetCDF grids use their cell geometry, and projected rasters use the maximum of contributing native cells in each statewide display pixel. The saved hazard archive retains the native values and the run window. A change of raster geometry during the run produces a separate figure for each source grid.

The bundled **houston_30m.csv** station input automatically includes the native Houston flood map for the 72-hour and 192-hour windows starting August 25, 2017 at 00:00 UTC. Section 2 uses the same map, depth bands and cell statistics as the 2K report. Prepared inputs can carry a sibling **<station input stem>.maps** directory with a peak grid per UTC start and duration. The report verifies the station file’s checksum before using a paired grid. The result folder keeps the grid for later report rebuilds.

For other prepared station-depth or circuit-probability inputs, supply the matching geographic storm field with `--flood-grid` or `--wind-grid`. The release includes map companions for the **72-hour statewide 1 km Harvey flood** and the **archived 2 km Harvey wind**. For example, to update a completed statewide flood report from its saved dispatch results, install `requirements-maps.txt` and run the following from the simulator folder.

```sh
python run_report.py "Results/statewide flood" --flood-grid "Harvey inputs/Texas 1km 72h peak flood depth.tif"
```

For the archived wind example, use `--wind-grid "Harvey inputs/Harvey 2km wind speed at 10 m.nc"`. The same options work with `simulate.py`. A peak GeoTIFF companion must identify its quantity, units, start time, duration, and snapshot count. `summary.json` lists the overlay filenames or identifies a missing geographic input. A subsequent report rebuild can reuse the saved hazard archive. New raster archives from mapped runs include their statewide display grid.

### Facility counts by failure probability

Flood, wind and combined runs, including `--grid-only` runs, save **Facility counts by failure probability.png** and **facility_probability_counts.csv**. The damage section of **Simulation report.pdf** includes the chart and the last-dispatch failure statistics from the draws. To add the chart to an existing run, use `python run_report.py "Results/your run"` from the simulator folder.

Each bar counts facilities whose saved `final_loss_probability` falls in **(0, 0.2]**, **(0.2, 0.4]**, **(0.4, 0.6]**, **(0.6, 0.8]** or **(0.8, 1]**. For example, a probability of exactly 0.20 falls in the first bar. Zero-probability facilities appear in the caption and the first CSV row. Adding that row to the five positive counts gives the assessed inventory.

Flood counts each assessed substation once, using its modeled probability of complete failure over the study window. Wind counts assessed transmission circuits using their cumulative failure probabilities at the final dispatch. New runs with geographic wind fields also count individual modeled tower positions. Each position contributes its peak probability within a three-hour exposure block. Its survival probabilities multiply across blocks through the final dispatch. The chart shows towers and their parent circuits as separate series. On Texas7k the circuit series includes only circuits with modeled supports.

Prepared circuit probabilities and older wind archives support circuit counts only. For new geographic wind runs the support counts are saved in `summary.json` under `hazard_inputs.assignment.wind.support_failure_probability_counts`. Runs that differ only in their Monte Carlo sampling method give the same counts.

### Statewide facility damage maps

Mapped Texas7k runs save **Texas substation damage probability.png** for flood and **Texas circuit damage probability.png** for wind. Geographic wind runs also save **Texas tower damage probability.png**. Combined runs use a separate page per facility type in **Simulation report.pdf**. All maps share the same statewide extent and the five positive probability bands from the facility-count chart. Gray marks zero probability. The legend counts every assessed facility once, including facilities that overlap on the map.

Substation colors show the modeled probability of complete failure over the study window. The map uses the station coordinates saved with the run, or the matching station IDs in the case inventory for older reports. Wind colors show cumulative failure probability at the final dispatch. Circuits use the corrected transmission routes and the remaining straight connections. Where a straight chord duplicates a corrected connection it is suppressed and that circuit is represented by a terminal dot. Archived circuit probabilities retain the exposure assumptions of their original run.

New Texas7k geographic wind runs preserve **wind_tower_exposure.csv.gz**. Each row gives the modeled tower ID (one-based position in the case’s wind sampling geometry), circuit keys (`from_bus`, `to_bus`, `circuit`), WGS84 longitude and latitude, and `final_loss_probability`. These are synthetic support positions. Prepared wind probabilities are supplied per circuit. Older archives containing only circuit values or tower band totals can reproduce the circuit map. A geographic wind run with saved individual probabilities can reproduce the tower map as well.

Use `python run_report.py "Results/your run"` to regenerate the maps from saved exposure and dispatch results. `summary.json` lists the outputs under `statewide_facility_damage_maps`. Grid-only runs keep the exposure tables and skip the statewide maps.

### Per-draw substation outages

Every new run, including `--grid-only` and single-draw replays, writes **substation_draw_intervals.npz**. It records the unserved MW summed across all transmission buses at each substation for every draw and dispatch interval. Zero means full delivery of the requested load (including a station with zero demand). A shortfall can occur at a surviving station. Each interval is compressed separately so a reader can load one interval at a time.

The array `unserved_mw_0000` covers the first interval, `unserved_mw_0001` the second, and so on. Rows follow `draw_ids` and columns follow `station_ids`. Diagnostic replays retain their original draw ID. The arrays `start_utc`, `start_hour` and `duration_h` give the interval timing. Multiply interval MW by its duration in hours for MWh. Station IDs join to the selected case’s station location table where coordinates are available.

```python
import numpy as np

with np.load("substation_draw_intervals.npz") as result:
    interval = 0
    mw = result[f"unserved_mw_{interval:04d}"]
    system_mw_per_draw = mw.sum(axis=1)
    station_mwh_per_draw = mw * result["duration_h"][interval]

    # Extract draw 37's exact station values from a completed ensemble.
    draw_row = result["draw_ids"].tolist().index(37)
    station_ids = result["station_ids"]
    draw_37_mw = mw[draw_row]  # one value for each entry in station_ids
```

Use the saved ensemble file to retrieve the original station allocation. A separate DC solve can allocate the same total shortfall differently among substations when several dispatch solutions are equally optimal. For runs completed before this file was introduced, a rerun produces a new set of station allocations.

### Statewide block-group and ZIP outages

Every bundled Texas7k run assigns each bus's solved unserved MW to its synthetic service area at every dispatch, before averaging the draws. The output covers **15,800 census block groups in all 254 Texas counties** and **1,939 Census ZIP Code Tabulation Areas (ZCTAs)**. ZCTAs are Census geographic approximations of postal ZIP codes. Blocks without a ZCTA and any uncovered share of a service area stay in a separate `UNASSIGNED` ZIP row. An area with no allocated demand remains in the output with zero requested MWh. Sum either geographic layer separately, including its unassigned row when present, to reproduce the statewide electrical result. [Census explanation of ZCTAs](https://www.census.gov/programs-surveys/geography/guidance/geo-areas/zctas.html)

The assignment follows the Texas service-area study. A block goes to the nearest eligible modeled load site within 25 km when the utility territory is unambiguous. Other blocks use the nearest statewide modeled load site. Within each site, the number of 2010 housing units plus 2017 workplace jobs at each block sets its share of demand and shortfall. The 24 sites without those proxies use service-area overlap by land area. Census block IDs provide the link to 2010 ZCTAs, displayed with 2017 cartographic boundaries. These are estimates for the synthetic network. The bundled weights and polygons work offline. [Coverage, methods and source checksums](texas7k_data/geography/provenance.json) · [Census block-to-ZCTA crosswalk](https://lehd.ces.census.gov/data/lodes/LODES7/tx/tx_xwalk.csv.gz)

| Run output | Contents |
| --- | --- |
| `zip_draw_events.csv.gz` | One record for every draw and ZIP area, including zero outcomes and the unassigned row. Contains event unserved energy (MWh), maximum interval shortfall (MW), draw ID and sampling weights. |
| `zip_event_summary.csv`, `block_group_event_summary.csv` | One row per area. The total-shedding comparison fields are `fewest_zip_draw_unserved_mw`, `mean_at_widest_zip_outage_mw` and `most_zip_draw_unserved_mw`. Demand for that interval is `requested_mw_at_widest_zip_outage`. The tables also retain the separate peak-MW statistics, event MWh statistics and mean of draw peaks. |
| `zip_interval_statistics.csv.gz` | One record per ZIP area and dispatch time, with UTC start, duration, requested MW, mean unserved MW, standard deviation, minimum, P05, P50, P95 and maximum. |
| `zip_draw_intervals.npz`, `block_group_draw_intervals.npz` | Unserved MW for every draw and dispatch, per-draw event MWh and peak MW, requested load, draw IDs, sampling weights, area IDs and timing. |
| **Texas geographic outages.html**, **Texas ZIP outage scenarios.png** | The rightmost panel shows the outage affecting the most Texas ZIP areas at once. The left panel shows the fewest affected ZIP areas in that interval, and the center shows the mean across draws. Each panel displays ZIP coverage and statewide MW and maps local unserved MW on the same scale. The PDF includes the ZIP figure. |

For total shedding, the simulator counts named Texas Census ZIP Code Tabulation Areas (ZCTAs) with positive unserved MW in each draw and dispatch interval. The `UNASSIGNED` row contributes to statewide MW and is excluded from the ZIP count. The rightmost panel maximizes the number of simultaneously affected ZIP areas. Ties go to the larger statewide MW, then the earliest interval, then the lowest draw ID. Within that interval the left panel minimizes the ZIP count, with ties going to the smaller statewide MW and then the lowest draw ID. Both geographic layers use those same draws. The center averages the per-draw ZIP count and each area's MW using the normalized sampling weights. Its shading can include areas from different draws. In `summary.json`, `statewide_geography.zip_coverage` gives the chosen interval, draw IDs, counts and statewide MW. The separate `maximum_statewide_unserved_mw` field gives the highest physical shortfall over the run.

To refresh the maps and PDF in an existing run that saved per-draw geographic intervals, run `python run_report.py "Results/Houston"` from the simulator folder. The command reads the saved dispatch results. A `--grid-only` run retains its geographic tables, per-draw archives and substation results and skips the map and feeder breakdowns.

For example, from the simulator folder, retrieve the shortfall for ZIP area 77002 from draw 37. Read geographic IDs as text. The interval reader restores columns with zero shortfall in every draw. Multiply interval MW by the saved duration in hours to get interval MWh.

```python
from pathlib import Path
import numpy as np
from statewide_outages import read_geographic_interval

run = Path("Results/Houston")
with np.load(run / "zip_draw_intervals.npz") as result:
    area = result["area_ids"].tolist().index("77002")
    draw = result["draw_ids"].tolist().index(37)
    first_interval_mw = read_geographic_interval(result, 0)[draw, area]
    event_mwh = result["unserved_mwh"][draw, area]
```

## Package readiness

From the simulator folder, run `python simulate.py --check` for the default DC inputs and `python simulate.py --model scuc --check` to check the CPLEX runtime and license on the bundled grid. Use `python check_models.py` for DC dispatch and `python check_ensemble.py` for draw aggregation and the per-draw substation archive. With licensed CPLEX, `python check_scuc_models.py` checks generator scheduling and `python check_scuc_security.py` checks contingencies and checkpoint reuse.

| Requirement | Current Texas7k release |
| --- | --- |
| Hazard input and spatial assignment | Reads the geographic formats described above for individual and combined hazards. The original hourly Houston 1 km flood raster was checked over 192 hours against the prepared series at the 570 stations in their common footprint. |
| Facility fragility | Three substation functions are selectable. The two-bay model is under calibration. Geographic wind runs use the original directional curves and save per-circuit results, individual modeled tower probabilities with IDs and coordinates, and counts by probability band. |
| Dispatch | DC dispatch defaults to HiGHS. SCUC uses CPLEX with base-case or N−1 security. Both support 15-, 60- and 180-minute dispatch intervals. |
| Sampling | Four methods are selectable for 200-draw storm runs. Randomized Latin hypercube is the Texas7k default. Run outputs retain the sampling design, seed, raw draws and weights. |
| Outage and geography | Each draw preserves statewide, substation, block-group and ZIP electrical shortfalls. Statewide ZIP tables include per-draw event results and interval and event statistics. Both geographic layers reconcile with statewide demand and shortfall. |
| Figures | Figure 1 shows all modeled substations and the corrected statewide transmission routes. The package also includes geographic hazard overlays, facility counts and statewide facility maps in the five failure-probability bins, the outage time series with variation, and the ZIP comparison at the interval of widest coverage. |

## Data sources

Texas A&M's combined test case pairs the Texas7k transmission model with SMART-DS distribution circuits. The bundled case includes the transmission interface and compact feeder data derived from the published OpenDSS definitions. [Combined case and research citation](https://electricgrids.engr.tamu.edu/texas7k-td/) · [Transmission release](https://electricgrids.engr.tamu.edu/texas7k/)

C. Mateo and colleagues, “Building and validating a large-scale combined transmission & distribution synthetic electricity system of Texas,” *International Journal of Electrical Power and Energy Systems*, vol. 159, 2024.
