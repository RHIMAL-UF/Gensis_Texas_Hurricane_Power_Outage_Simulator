"""Run the Hurricane Texas Power System Simulator on a synthetic Texas grid."""
import argparse
from datetime import datetime
from time import perf_counter
from pathlib import Path

DEFAULT_CASE = Path(__file__).resolve().parent/'texas7k_data'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--model', choices=['dc','scuc'], default='dc',
                        help='Use DC dispatch (default) or unit commitment with CPLEX.')
    parser.add_argument('--scuc-security',choices=['base-case','n-1'],
                        help='Use the realized grid (default: base-case), or check one additional transmission or generator outage (n-1).')
    parser.add_argument('--reserve-response-minutes',type=float,
                        help='Select N-1 and set its reserve response time in minutes (default for N-1: 10).')
    parser.add_argument('--scuc-workers',type=int,default=1,
                        help='Local processes for distinct draw schedules. Parallel workers each use one CPLEX thread.')
    parser.add_argument('--scuc-checkpoint',type=Path,
                        help='Save verified SCUC windows to this file for reuse if the run is interrupted.')
    parser.add_argument('--solver', type=str.lower, choices=['highs','cplex'],
                        help='SCUC requires CPLEX. DC defaults to HiGHS and also supports CPLEX.')
    parser.add_argument('--dispatch-minutes', type=int, choices=[15,60,180],
                        help='Dispatch interval. Texas7k defaults to 60 minutes. The legacy grid defaults to 180.')
    parser.add_argument('--hours',type=int,default=192,help='Duration in whole hours (default 192)')
    parser.add_argument('--case',choices=['combined','flood','wind','intact'],help='Defaults to the scenario implied by the supplied hazard files')
    parser.add_argument('--whole-station-median',type=float,help='Depth in metres at 50 percent whole-station loss (default 1.2)')
    parser.add_argument('--whole-station-lower-beta',type=float,help='Log dispersion below the median depth (default 0.4)')
    parser.add_argument('--whole-station-upper-beta',type=float,help='Log dispersion above the median for whole-station fragility (default 0.4)')
    parser.add_argument('--fragility', choices=['linear','lognormal','two-bay','whole-station'],
                        help='Station flood model. Texas7k defaults to linear whole-station fragility. The historical whole-station name selects lognormal.')
    parser.add_argument('--wind-rule',choices=['sampled','threshold-0.5'],default='sampled',
                        help='Sample circuit thresholds or replay the historical deterministic 0.5 rule')
    parser.add_argument('--design',choices=['prototype','design-0ft','design-2ft','design-6ft'],
                        help='Texas7k two-bay equipment elevation scenario (default design-2ft)')
    parser.add_argument('--draw',type=int,help='Diagnostic only: select one hazard realization (default: all 200)')
    parser.add_argument('--sampling', choices=['lhs','random','control-variate','importance'],
                        help='Sampling method for the 200 damage histories. Texas7k defaults to randomized Latin hypercube (lhs).')
    parser.add_argument('--seed', type=int, default=20261124,
                        help='Nonnegative sampling seed. Use the same seed and method to replay a draw.')
    parser.add_argument('--data',type=Path,default=DEFAULT_CASE)
    parser.add_argument('--output',type=Path,help='New results directory (default Results/run timestamp)')
    parser.add_argument('--flood', type=Path, help='Flood NetCDF, timestamped GeoTIFF, raster manifest, geographic CSV, or prepared station CSV')
    parser.add_argument('--wind', type=Path, help='Wind NetCDF, gust GeoTIFF, raster manifest, geographic CSV, or prepared circuit CSV')
    parser.add_argument('--point-radius-km', type=float, default=10., help='Maximum nearest point assignment distance, default 10 km')
    parser.add_argument('--outside-coverage', choices=['error','zero'], default='error',
                        help='How to handle assets outside the geographic source footprint')
    parser.add_argument('--wind-variable', help='NetCDF wind intensity variable with speed units')
    parser.add_argument('--wind-intensity', choices=['gust-proxy','mean-10m'], default='gust-proxy',
                        help='Use gusts as a proxy (default), or confirm a native NetCDF field is mean wind at 10 m above ground')
    parser.add_argument('--direction-variable', help='NetCDF wind-from direction variable, degrees clockwise from north')
    parser.add_argument('--flood-depth-variable', help='NetCDF above-ground flood depth variable with length units')
    parser.add_argument('--start-utc', default='2017-08-25T00:00:00Z', help='UTC time for hour zero')
    parser.add_argument('--check',action='store_true',help='Check inputs and solver availability without running')
    parser.add_argument('--grid-only', action='store_true',
                        help='Skip service maps and feeder breakdowns. Bundled Texas7k area tables and draw archives are still saved.')
    parser.add_argument('--estimate-houston-customers', action='store_true',
                        help='Also run the historical Houston customer estimator for a 180-minute Texas7k flood study.')
    for hazard in ('flood','wind'):
        parser.add_argument(f'--{hazard}-grid',type=Path,help='Companion geographic field for the report map')
        parser.add_argument(f'--{hazard}-grid-variable',help='Variable name for a companion NetCDF field')
    args = parser.parse_args()
    texas7k = (args.data/'load_interfaces.csv').is_file()
    if args.scuc_workers<1 or (args.model!='scuc' and (args.scuc_workers!=1 or args.scuc_checkpoint is not None)):
        parser.error('Worker and checkpoint options require SCUC and a positive worker count.')
    if args.model!='scuc' and (args.scuc_security is not None or args.reserve_response_minutes is not None):
        parser.error('Contingency security options apply only to SCUC.')
    if args.seed < 0:
        parser.error('--seed must be a nonnegative integer.')
    if args.wind_intensity=='mean-10m' and (not args.wind or args.wind.suffix.lower() not in ('.nc','.nc4','.cdf')):
        parser.error('--wind-intensity mean-10m requires a native NetCDF --wind input.')
    map_sources={}
    for hazard,source,variable in [('flood',args.flood,args.flood_depth_variable),('wind',args.wind,args.wind_variable)]:
        companion=getattr(args,hazard+'_grid')
        if companion and source is None:
            parser.error(f'--{hazard}-grid requires --{hazard}.')
        if source:
            map_sources[hazard]=(companion or source,getattr(args,hazard+'_grid_variable') if companion else variable,
                                 companion is not None)
    if args.case is None:
        args.case = ('combined' if args.flood and args.wind else 'flood' if args.flood
                     else 'wind' if args.wind else 'intact')
    if args.sampling is None:
        args.sampling = 'lhs' if texas7k else 'random'
    stochastic = args.case in ('flood','combined') or (args.case=='wind' and args.wind_rule=='sampled')
    sampling_method = args.sampling if stochastic else 'deterministic'
    if args.case in ('flood', 'combined') and args.fragility is None:
        if not texas7k:
            parser.error('Choose --fragility for a flood run on the legacy grid.')
        args.fragility = 'linear'
    if args.case in ('wind', 'intact') and args.fragility is not None:
        parser.error('--fragility applies only to flood and combined runs.')
    if args.draw is not None and args.case=='intact':
        parser.error('--draw applies to wind, flood or combined cases.')
    if args.dispatch_minutes is None:
        args.dispatch_minutes = 60 if (args.data/'load_interfaces.csv').is_file() else 180
    if args.estimate_houston_customers and (not texas7k or args.grid_only or args.dispatch_minutes != 180
                                             or args.case not in ('flood','combined')):
        parser.error('--estimate-houston-customers requires a Texas7k flood or combined run with maps and 180-minute dispatch.')
    if args.hours<=0 or (args.hours*60) % args.dispatch_minutes:
        parser.error('Choose a positive whole-hour duration divisible by the dispatch interval.')
    if args.case in ('flood','combined') and args.flood is None:
        parser.error('Supply --flood PATH for this case. See Flood input in README.md.')
    if args.case in ('wind','combined') and args.wind is None:
        parser.error('Supply --wind PATH for this case. See Wind input in README.md.')
    if args.flood and args.case not in ('combined','flood'):
        parser.error('--flood requires --case flood or combined.')
    if args.wind and args.case not in ('combined','wind'):
        parser.error('--wind requires --case wind or combined.')
    try:
        import numpy as np
        import pandas as pd
        from simulation_inputs import read_case
        from ensemble import STATION_DRAW_FILE, solve_run
        from estimators import control_variate_damage
        from run_report import write_report
        from solver_backends import check_solver, resolve_solver, resolve_scuc_security
    except ImportError as error:
        parser.exit(2,f'Missing software ({error}). Follow Install in README.md.\n')
    try:
        args.solver = resolve_solver(args.model,args.solver)
        if args.model=='scuc':
            args.scuc_security = resolve_scuc_security(args.scuc_security,args.reserve_response_minutes)
    except ValueError as error:
        parser.error(str(error))
    if args.design is not None and (not texas7k or args.fragility!='two-bay'):
        parser.error('--design applies to Texas7k flood cases with two-bay fragility.')
    if texas7k and args.fragility=='two-bay' and args.design is None:
        args.design = 'design-2ft'
    curve = {key:getattr(args,'whole_station_'+key) for key in ('median','lower_beta','upper_beta') if getattr(args,'whole_station_'+key) is not None}
    if curve and args.fragility not in ('lognormal','whole-station'):
        parser.error('Lognormal parameters require --fragility lognormal or its historical name whole-station.')
    wind_detail, sampling_info = {}, {}
    assignment = dict(dispatch_minutes=args.dispatch_minutes,wind_rule=args.wind_rule,design=args.design,audit={}, wind_detail=wind_detail, radius=args.point_radius_km, allow_outside=args.outside_coverage=='zero',
                      wind_var=args.wind_variable, direction_var=args.direction_variable, wind_intensity=args.wind_intensity,
                      flood_var=args.flood_depth_variable, sampling=args.sampling, seed=args.seed,
                      sampling_info=sampling_info)
    assignment.update(curve)
    if texas7k and args.wind and not args.check:
        assignment['tower_detail'] = {}
    try:
        grid, blocks, starts, hourly = read_case(args.data,args.hours,args.case,args.draw,args.flood,args.wind,args.start_utc, fragility=args.fragility, include_depths=True, assignment=assignment, model=args.model)
    except (ValueError,KeyError,OSError,AttributeError) as error:
        parser.exit(2,f'Input check failed: {error}\n')
    buses,gen,lines,_,_ = grid
    geographic_data = texas7k and (args.data.resolve() == DEFAULT_CASE or (args.data/'geography').exists())
    if geographic_data:
        from statewide_outages import GeographicOutages
        try:
            geography = GeographicOutages(args.data,None,buses)
            if not args.grid_only:
                for name in ('zctas.geojson','block_groups.geojson'):
                    if not (args.data/'geography'/name).is_file():
                        raise ValueError(f'Missing statewide map boundaries: {name}')
        except (ValueError, OSError, KeyError) as error:
            parser.exit(2,f'Geographic input check failed: {error}\n')
    else:
        geography = None
    try:
        check_solver(args.solver, len(buses))
    except RuntimeError as error:
        parser.exit(2, f'Solver check failed: {error}\n')
    realizations = max(len(np.atleast_2d(mask)) for mask in blocks[0][1:])
    draw_label = f'  |  {args.fragility}  |  {realizations} realization(s)' if args.fragility else f'  |  {realizations} realization(s)'
    print(f'{args.model.upper()}  |  {args.solver}  |  {args.hours} hours  |  {args.dispatch_minutes}-minute dispatch  |  {args.case}{draw_label}  |  {sampling_method}',flush=True)
    if args.model=='scuc':
        print(f'SCUC security: {args.scuc_security}',flush=True)
    print(f'{len(buses)} buses, {len(gen)} generators, {len(lines)} lines. Input check passed.',flush=True)
    if args.check:
        if geography is not None:
            groups = sum(geography.ids['block_group'] != 'UNASSIGNED')
            zips = sum(geography.ids['zip'] != 'UNASSIGNED')
            print(f'Statewide allocation checked for {groups:,} block groups and {zips:,} ZCTAs.',flush=True)
        from tempfile import TemporaryDirectory
        from hazard_maps import build_hazard_map
        with TemporaryDirectory() as temporary:
            for hazard,(path,variable,companion) in map_sources.items():
                if companion:
                    build_hazard_map(path,hazard,dict(start_utc=args.start_utc,hours=args.hours),
                                     Path(temporary),variable,companion=True)
        return
    from tempfile import TemporaryDirectory
    import json
    out = args.output or Path('Results')/datetime.now().strftime('%Y%m%d-%H%M%S-%f')
    if out.exists():
        parser.error('That results folder exists. Choose a new --output folder.')
    out.parent.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(dir=out.parent) as temporary:
        stage = Path(temporary)/'results'
        stage.mkdir()
        if geography is not None:
            geography.stage = stage
        dispatch_start = perf_counter()
        table, shedding, generation, commitments, traces = solve_run(
            grid,blocks,starts,args.model,args.solver,args.draw, station_output=stage/STATION_DRAW_FILE,
            likelihood_ratios=sampling_info['likelihood_weights'], geographic_output=geography,
            scuc_security=args.scuc_security,response_minutes=args.reserve_response_minutes,
            workers=args.scuc_workers,checkpoint=args.scuc_checkpoint,flood_attribution=args.case in ('flood','combined'))
        dispatch_seconds = perf_counter()-dispatch_start
        draws = traces.groupby('draw').agg(unserved_mwh=('unserved_mwh','sum'),
            peak_unserved_mw=('unserved_mw','max'), final_failed_stations=('flood_failed_stations','last'),
            direct_station_mwh=('direct_station_mwh','sum'), final_failed_lines=('wind_failed_lines','last'),
            likelihood_ratio=('likelihood_ratio','first'), normalized_weight=('normalized_weight','first'))
        np.testing.assert_array_equal(draws.index, sampling_info['draw_ids'])
        final_damage = draws.final_failed_stations + draws.final_failed_lines
        np.testing.assert_array_equal(final_damage, sampling_info['control_values'])
        if 'flood_attributable_mwh' in traces:
            for field in ('flood_attributable_mwh','flood_free_unserved_mwh'):
                draws[field] = traces.groupby('draw')[field].sum()
        draws.to_csv(stage/'draw_totals.csv')
        traces.to_csv(stage/'draw_intervals.csv',index=False)
        pd.DataFrame(table).to_csv(stage/'intervals.csv',index=False)
        arrays = dict(bus_ids=buses.bus.to_numpy(),unserved_mw=shedding,generator_mw=generation)
        if commitments:
            if realizations==1:
                arrays['commitment'] = np.asarray(commitments,dtype=bool)
            else:
                arrays['commitment_fraction'] = np.asarray(commitments)
        np.savez_compressed(stage/'grid_results.npz',**arrays)
        energy = sum(r['unserved_mwh'] for r in table)
        summary = dict(dispatch_minutes=args.dispatch_minutes,dispatch_wall_seconds=dispatch_seconds,model=args.model,solver=args.solver,case=args.case,hours=args.hours,
                       fragility=args.fragility,realizations=realizations,
                       mean_draw_peak_mw=float(draws.normalized_weight @ draws.peak_unserved_mw),
                       draw=args.draw,
                       start_utc=starts[0].isoformat(),unserved_mwh=energy,
                       peak_unserved_mw=max(r['unserved_mw'] for r in table))
        summary['sampling_method'] = sampling_method
        if 'flood_attributable_mwh' in draws:
            summary['flood_attribution'] = dict(
                reference='same wind damage without flooding' if args.case=='combined' else 'intact grid',
                mean_flood_attributable_mwh=float(draws.normalized_weight @ draws.flood_attributable_mwh),
                mean_flood_free_unserved_mwh=float(draws.normalized_weight @ draws.flood_free_unserved_mwh))
        if args.model=='scuc':
            summary['damage_lookahead'] = 'Use currently realized damage with forecast demand in the next interval.'
        summary['grid_only'] = args.grid_only
        if args.model=='scuc':
            summary['scuc_security'] = traces.attrs['scuc_security']
            if 'scuc_execution' in traces.attrs:
                summary['scuc_execution'] = traces.attrs['scuc_execution']
        summary['sampling_design'] = sampling_info['design']
        if sampling_method=='importance' and args.draw is None:
            summary['importance_effective_sample_size'] = float(1. / (draws.normalized_weight @ draws.normalized_weight))
        if sampling_method=='control-variate' and args.draw is None:
            damage, summary['control_variate'] = control_variate_damage(traces,sampling_info)
            damage.to_csv(stage/'control_variate_damage.csv', index=False)
        summary.update({'whole_station_'+key:value for key,value in curve.items()})
        if 'independent_solver_retries' in traces.attrs:
            summary['independent_solver_retries'] = traces.attrs['independent_solver_retries']
        if args.wind:
            summary['wind_rule'] = args.wind_rule
        if args.design:
            summary['equipment_design'] = args.design
        if args.flood or args.wind:
            summary['hazard_inputs'] = dict(flood=args.flood.name if args.flood else None,
                                            wind=args.wind.name if args.wind else None,
                                            point_radius_km=args.point_radius_km,
                                            outside_coverage=args.outside_coverage,
                                            assignment=assignment['audit'])
        if not args.grid_only and not texas7k:
            from service_map import publish
            from distribution_power_outage_estimator import write_run_estimates
            label = f"Texas {args.case} · {args.model.upper()}"
            if args.case in ('flood', 'combined'):
                label += f" · {args.fragility}"
            if args.case != 'intact':
                label += f" · {realizations} realization(s)"
            publish(stage / "Service map", arrays["bus_ids"], shedding,
                    [row["duration_h"] for row in table], label=label, start=summary["start_utc"], realizations=realizations)
            summary["service_map"] = "Service map/Outage map.html"
            demand = [load for load, _, _ in blocks]
            if args.case in ('flood', 'combined'):
                from houston_flood_estimator import write_flood_estimates
                summary["zip_estimator"] = "Houston station flood depth and grid shortfall, by local day"
                summary["zip_estimates"] = write_flood_estimates(stage, buses, shedding, demand, starts, hourly)
            else:
                summary["zip_estimates"] = write_run_estimates(
                    stage, arrays["bus_ids"], shedding, demand, starts)
        if wind_detail:
            circuits = lines[['from_bus','to_bus','circuit']].copy()
            for column, values in wind_detail.items():
                circuits[column] = values
            circuits.to_csv(stage/'wind_circuit_exposure.csv',index=False)
        if assignment.get('tower_detail'):
            summary['tower_exposure'] = 'wind_tower_exposure.csv.gz'
            pd.DataFrame(assignment['tower_detail']).to_csv(stage/summary['tower_exposure'],index=False)
        if hourly is not None:
            stations = pd.DataFrame(dict(station_id=hourly.columns, peak_depth_m=hourly.max().to_numpy(),
                final_loss_probability=hourly.attrs['final_probability'],
                observed_draw_fraction=hourly.attrs['empirical_probability'],
                estimated_draw_fraction=hourly.attrs['estimated_draw_fraction'],
                last_dispatch_loss_probability=hourly.attrs['last_dispatch_probability'],
                last_dispatch_draw_fraction=hourly.attrs['last_dispatch_draw_fraction'],
                last_dispatch_estimated_fraction=hourly.attrs['last_dispatch_estimated_fraction']))
            locations_path = args.data/'station_locations.csv'
            if locations_path.is_file():
                locations = pd.read_csv(locations_path, usecols=['station_id','longitude','latitude'])
                stations = stations.merge(locations, on='station_id', how='left', validate='one_to_one')
            stations.to_csv(stage/'station_exposure.csv',index=False)
            if hourly.attrs['expected_partial'] is not None:
                summary['expected_one_bay_stations'] = hourly.attrs['expected_partial']
        summary['substation_draw_intervals'] = STATION_DRAW_FILE
        summary['report'] = 'Simulation report.pdf'
        if texas7k:
            from texas7k_service import geographic_outputs, write_results
            write_results(stage,args.data,buses,blocks,shedding,pd.DataFrame(table),summary)
            if geography is not None:
                summary['statewide_geography'] = geography.summary
                if args.grid_only:
                    from statewide_outages import ensure_maximum_outage
                    ensure_maximum_outage(stage,summary)
            if not args.grid_only:
                geographic_outputs(stage,args.data,buses,blocks,shedding,starts,hourly,summary,
                                   estimate_customers=args.estimate_houston_customers)
                if geography is not None:
                    from statewide_outage_map import PNG_NAME, write_statewide_outage_map
                    geography.summary['map'] = write_statewide_outage_map(stage,args.data,summary)
                    geography.summary['zip_figure'] = PNG_NAME
            if geography is None:
                summary['statewide_geography'] = {'status': 'No statewide allocation supplied with this case.'}
        write_report(stage,summary,pd.DataFrame(table),draws,traces,args.data,map_sources)
        (stage/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
        stage.rename(out)
    print(f'Finished. Estimated unserved energy: {energy:,.1f} MWh. Open {out.resolve() / "Simulation report.pdf"}')


if __name__=='__main__':
    main()
