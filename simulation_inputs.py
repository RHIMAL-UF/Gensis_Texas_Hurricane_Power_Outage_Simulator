"""Read grid and hazard tables and create aligned dispatch intervals."""
from dataclasses import replace
from pathlib import Path
import json
import numpy as np
import pandas as pd
from hazard_assignment import assigned_flood, assigned_wind, is_prepared
from sampling import DEFAULT_SEED, DRAW_COUNT, SamplingDesign, independent_wind_thresholds
from mechanism_fragility import (Prototype, Ingress, event_peak, linear_station_probability,
                                service_probabilities, whole_station_probability)


def numeric(values, label, maximum=np.inf):
    array = np.asarray(values, dtype=float)
    if not np.isfinite(array).all() or (array < 0).any() or (array > maximum).any():
        raise ValueError(f'{label} contains a missing, negative or out-of-range value.')
    return array


def station_probabilities(folder, fragility, peak_depth, targets, upper_beta=0.4, median=1.2, lower_beta=0.4):
    if fragility == 'linear':
        return None, linear_station_probability(peak_depth)
    if fragility in ('lognormal', 'whole-station'):
        return None, whole_station_probability(peak_depth,upper_beta,median,lower_beta)
    if fragility != 'two-bay':
        raise ValueError('Choose a flood fragility: linear, lognormal (whole-station), or two-bay.')
    profile = json.loads((folder/'geometry.json').read_text())
    geometry = profile['profiles'][profile['reference']]
    floor = geometry['floor_above_grade']
    origin = floor + (geometry['plinth_above_floor'] if geometry['reference_surface']=='housing' else 0)
    model = replace(Prototype.read(folder/'prototype.json'),
                    room=Ingress(floor,origin+geometry['block_above_reference']))
    return service_probabilities(model,peak_depth,targets,topology='separate')


def station_inventory(folder,design=None):
    stations = pd.read_csv(folder/'stations.csv').set_index('station_id',verify_integrity=True)
    if design and design!='prototype':
        levels = pd.read_csv(folder/'station_design.csv').set_index('station_id',verify_integrity=True)
        column = {'design-0ft':'target_0ft_m','design-2ft':'target_2ft_m','design-6ft':'target_6ft_m'}[design]
        stations['target_m'] = numeric(levels.loc[stations.index,column],'Design target')
    return stations


def default_sampling(folder):
    return 'lhs' if (folder/'load_interfaces.csv').is_file() else 'random'


def flood_outages(folder, path, buses, hours, draw, *, fragility, options, include_depths=False, compact=False):
    texas7k = (folder/'load_interfaces.csv').is_file()
    if fragility is None and texas7k:
        fragility = 'linear'
    design = options.get('design')
    if texas7k and fragility == 'two-bay' and design is None:
        design = 'design-2ft'
    stations = station_inventory(folder, design)
    if not stations.index.isin(buses.station).all():
        raise ValueError('stations.csv contains a station missing from buses.csv.')
    minutes = options.get('dispatch_minutes',180)
    updates = None
    if is_prepared(path,'flood'):
        readings = pd.read_csv(path)
        numeric(readings.depth_m, 'depth_m')
        times = numeric(readings.start_hour, 'Flood start_hour')
        if (times != np.floor(times)).any():
            raise ValueError('Flood times must be whole elapsed hours.')
        if readings.duplicated(['start_hour','station_id']).any():
            raise ValueError('Duplicate flood rows. Supply each station once per hour.')
        depth = readings.pivot(index='start_hour', columns='station_id', values='depth_m')
        missing_hours = pd.RangeIndex(hours).difference(depth.index)
        if len(missing_hours):
            raise ValueError(f'The {hours}-hour run needs hourly flood depths starting at elapsed hour 0. '
                             f'{Path(path).name} is missing {len(missing_hours)} requested hours, '
                             f'starting at elapsed hour {missing_hours[0]}.')
        if set(depth.columns) != set(stations.index):
            raise ValueError('Flood station IDs must match stations.csv.')
        hourly = numeric(depth.reindex(index=range(hours), columns=stations.index), 'Hourly flood coverage')
    else:
        updates = {0: np.zeros(len(stations))}
        hourly = assigned_flood(path,folder,stations.index,hours,options,dispatch_updates=updates)
    if updates is not None:
        boundaries = np.array(sorted(updates))
        peaks = np.stack([updates[step] for step in boundaries])
        dispatch_index = boundaries.searchsorted(np.arange(hours*60//minutes), side='right') - 1
    else:
        peaks = hourly
        dispatch_index = np.arange(hours*60//minutes)*minutes//60
    if 'audit' in options:
        alignment = ('first dispatch start at or after the effective timestamp' if updates is not None else
                     {15:'held across four quarters',60:'hourly snapshot',180:'observations through the dispatch start'}[minutes])
        options['audit'].setdefault('flood', {}).update(hourly_depth_summary_minutes=60,
                                                      dispatch_alignment=alignment)
        if updates is None:
            options['audit']['flood']['depth_interval_minutes'] = 60
    sampler = options.get('_sampler')
    if sampler is None:
        sampler = SamplingDesign(options.get('sampling',default_sampling(folder)),options.get('seed',DEFAULT_SEED),draw)
    archived = None
    if (not (folder/'load_interfaces.csv').is_file() and sampler.method in ('random','control-variate')
            and sampler.seed == DEFAULT_SEED):
        draws = pd.read_csv(folder/'station_threshold_draws.csv')
        if draw is None and len(draws) != DRAW_COUNT:
            raise ValueError('An ensemble run requires exactly 200 station threshold rows.')
        if draw is not None and not 1 <= draw <= len(draws):
            raise ValueError(f'Choose a flood draw from 1 to {len(draws)}.')
        archived = draws.loc[:,stations.index].to_numpy()
    peak_depth = event_peak(peaks, stations.prewindow_m)
    partial, probability = station_probabilities(folder,fragility,peak_depth,stations.target_m,options.get("upper_beta",0.4),options.get("median",1.2),options.get("lower_beta",0.4))
    last_dispatch = dispatch_index[-1]
    last_p = probability[last_dispatch]
    base_load = (buses.groupby('station').base_mw.sum().reindex(stations.index).to_numpy()
                 if sampler.method == 'importance' else None)
    thresholds = sampler.thresholds('flood',stations.index,last_p,base_load,archived=archived)
    station = stations.index.get_indexer(buses.station)
    covered = station>=0
    # A fixed threshold and rising event peak give each simulated asset one failure onset.
    onset = np.empty(thresholds.shape, dtype=np.int32)
    for j in range(len(stations)):
        onset[:,j] = np.searchsorted(probability[:,j], thresholds[:,j], side='right')
    bus_onset = np.full((len(thresholds),len(buses)),len(peaks),dtype=onset.dtype)
    bus_onset[:,covered] = onset[:,station[covered]]
    if draw is not None:
        bus_onset = bus_onset[0]
    failed = [FailureMask(bus_onset, i) for i in range(len(peaks))]
    if not compact:
        failed = np.stack([np.asarray(state) for state in failed])
    dispatch_states = onset <= last_dispatch
    sampler.add_control(dispatch_states,last_p.sum())
    if sampler.method == 'control-variate':
        options['_control_cov_stations'] = (probability @ (1.-last_p))[dispatch_index]
    if include_depths:
        window_states = onset < len(peaks)
        # Keep these masks until the wind sampler has contributed its factor to
        # the joint likelihood. They are released with the local read_case options.
        options['_flood_states'] = window_states,dispatch_states
        depths = pd.DataFrame(hourly, columns=stations.index)
        depths.attrs['dispatch_state_index'] = dispatch_index
        depths.attrs['final_probability'] = probability[-1]
        depths.attrs['empirical_probability'] = window_states.mean(axis=0)
        depths.attrs['last_dispatch_probability'] = last_p
        depths.attrs['last_dispatch_draw_fraction'] = dispatch_states.mean(axis=0)
        depths.attrs['estimated_draw_fraction'] = sampler.fraction(window_states)
        depths.attrs['last_dispatch_estimated_fraction'] = sampler.fraction(dispatch_states)
        depths.attrs['expected_partial'] = None if partial is None else float(partial[-1].sum())
        return failed, depths
    return failed


def wind_probabilities(path, lines, hours, audit=None, *, dispatch_minutes=180):
    keys = ['from_bus','to_bus','circuit']
    readings = pd.read_csv(path)
    times = numeric(readings.start_hour, 'Wind start_hour')
    if not len(times):
        raise ValueError('Supply at least one wind probability snapshot.')
    readings['start_hour'] = times
    if readings.duplicated(['start_hour',*keys]).any():
        raise ValueError('Duplicate wind rows. Supply each circuit once per snapshot.')
    snapshots = readings.pivot(index='start_hour',columns=keys,values='failure_probability')
    branches = pd.MultiIndex.from_frame(lines[keys])
    if not snapshots.columns.sort_values().equals(branches.sort_values()):
        raise ValueError('Wind circuit IDs must match lines.csv at every snapshot.')
    probabilities = numeric(snapshots.reindex(columns=branches), 'Wind probability or coverage', 1)
    starts = np.arange(0,hours*60,dispatch_minutes)/60
    input_hours = snapshots.index[snapshots.index<hours].to_numpy()
    if audit is not None:
        audit['wind'] = dict(snapshots=len(input_hours),
                             first_input_hour=float(input_hours[0]) if len(input_hours) else None,
                             last_input_hour=float(input_hours[-1]) if len(input_hours) else None,
                             max_snapshot_gap_hours=float(max(np.diff(input_hours),default=0.)),
                             snapshots_after_last_dispatch_start=int(np.sum(input_hours>starts[-1])),
                             simulation_hours=hours, dispatch_minutes=dispatch_minutes,
                             dispatch_alignment='first dispatch start at or after observation')
    cumulative = np.maximum.accumulate(probabilities, axis=0)
    indices = snapshots.index.searchsorted(starts, side='right') - 1
    return np.where(indices[:,None]>=0,cumulative[indices],0.)


WIND_SEED = DEFAULT_SEED


def wind_thresholds(lines, draw):
    """One independent uniform threshold per circuit and draw, fixed through the event."""
    return independent_wind_thresholds(lines[['from_bus','to_bus','circuit']].to_numpy(),draw)


def wind_realizations(probabilities, lines, draw):
    thresholds = wind_thresholds(lines,draw)
    return probabilities[:,None,:] > thresholds if draw is None else probabilities > thresholds


class FailureMask:
    """Materialize one dispatch mask from a shared array of persistent failure onsets."""
    def __init__(self, onset, step):
        self.onset = onset
        self.step = step
        self.shape = onset.shape

    def __len__(self):
        return len(self.onset)

    def __getitem__(self, key):
        return self.onset[key] <= self.step

    def __array__(self, dtype=None, copy=None):
        return np.asarray(self.onset <= self.step,dtype=dtype)


def wind_dispatch_masks(probabilities, lines, draw, rule, sampler=None):
    # Multiple dispatch intervals may share a probability state. Search each
    # monotone circuit history once per draw and retain only its first failure.
    changes = np.r_[True, np.any(probabilities[1:] != probabilities[:-1],axis=1)]
    distinct = probabilities[changes]
    if rule=='threshold-0.5':
        onsets = (distinct<.5).sum(axis=0)
    else:
        if sampler is None:
            sampler = SamplingDesign('random',draw=draw)
        keys = lines[['from_bus','to_bus','circuit']].to_numpy()
        impact = lines.limit_mw.to_numpy() if sampler.method == 'importance' else None
        thresholds = sampler.thresholds('wind',keys,probabilities[-1],impact)
        if draw is not None:
            thresholds = thresholds[0]
        onsets = np.empty(thresholds.shape, dtype=np.min_scalar_type(len(distinct)))
        for i in range(len(lines)):
            onsets[...,i] = np.searchsorted(distinct[:,i], thresholds[...,i], side='right')
    masks = [FailureMask(onsets, i) for i in range(len(distinct))]
    return [masks[i] for i in np.cumsum(changes)-1]


def read_case(folder, hours, case, draw, flood_path=None, wind_path=None, start_utc='2017-08-25T00:00:00Z', *, fragility=None, include_depths=False, assignment=None, model='dc'):
    options = {'radius':10., 'allow_outside':False, **(assignment or {}), 'start':start_utc}
    if not np.isfinite(options['radius']) or options['radius']<=0:
        raise ValueError('Point assignment radius must be positive and finite.')
    if case not in ('flood','combined') and fragility is not None:
        raise ValueError('Flood fragility applies only to flood and combined cases.')
    buses = pd.read_csv(folder/'buses.csv')
    gen = pd.read_csv(folder/'generators.csv')
    lines = pd.read_csv(folder/'lines.csv')
    demand = pd.read_csv(folder/'demand.csv')
    minutes = options.get('dispatch_minutes',180)
    if minutes not in (15,60,180) or hours <= 0 or hours*60 % minutes:
        raise ValueError('Duration must contain complete 15-, 60- or 180-minute intervals.')
    count = (hours+2)//3
    if lines.duplicated(['from_bus','to_bus','circuit']).any():
        raise ValueError('Each line needs a unique from_bus, to_bus and circuit triple.')
    numeric(lines.limit_mw,'limit_mw')
    if not np.isfinite(lines.x_pu).all() or (lines.x_pu == 0).any():
        raise ValueError('Lines require finite, nonzero reactance and a valid MW limit.')
    if model == 'scuc':
        values = gen[['min_mw','max_mw','ramp_mw_h','min_up_h','min_down_h','start_cost',
                      'stop_cost','fixed_cost_h','price1','price2','price3','price4','initial_mw']]
        numeric(values,'Generator parameters')
        if ((gen.min_mw > gen.max_mw).any() or (gen.initial_mw > gen.max_mw).any()
                or not gen.status.isin(['Closed','Open']).all()
                or (gen.loc[gen.status.eq('Open'),'initial_mw'] > 0).any()):
            raise ValueError('Check generator capacities, initial output and Open/Closed status.')
    else:
        numeric(gen.max_mw, 'Generator capacity')
    if buses.bus.isna().any() or buses.bus.duplicated().any() or buses.station.isna().any():
        raise ValueError('Each grid connection needs one unique bus ID and one station.')
    index = pd.Index(buses.bus)
    generators_at = index.get_indexer(gen.bus)
    ends = np.column_stack([index.get_indexer(lines[k]) for k in ('from_bus','to_bus')])
    if (ends<0).any() or (generators_at<0).any():
        raise ValueError('A generator or line refers to an unknown bus.')
    if not np.array_equal(demand.start_hour[:count], np.arange(0,hours,3)):
        raise ValueError('Demand must cover consecutive three-hour periods from hour zero.')
    factors = numeric(demand.load_factor[:count],'load_factor')
    elapsed_minutes = np.arange(0, hours*60, minutes)
    demand_index = elapsed_minutes//180
    shape_file = folder/'hourly_demand_shape.csv'
    if minutes<=60 and shape_file.is_file():
        shape = pd.read_csv(shape_file)
        if not np.array_equal(shape.hour, np.arange(24)):
            raise ValueError('The daily demand shape must cover hours 0 through 23.')
        daily = numeric(shape.load_factor, 'Hourly demand shape')
        averages = daily.reshape(8,3).mean(axis=1)
        if np.any(averages<=0):
            raise ValueError('Hourly shape must have positive mean in each three-hour block.')
        # Preserve each input block's energy, including user-supplied demand factors.
        factors = np.repeat(factors,3) * np.resize(daily/np.repeat(averages,3),count*3)
        demand_index = elapsed_minutes//60
    loads = factors[:,None]*numeric(buses.base_mw,'base_mw')
    starts = pd.date_range(pd.to_datetime(start_utc,utc=True),periods=len(elapsed_minutes),freq=f'{minutes}min')
    fixed_wind = options.get('wind_rule') == 'threshold-0.5'
    stochastic = case in ('flood','combined') or (case=='wind' and not fixed_wind)
    sampler = SamplingDesign(options.get('sampling',default_sampling(folder)),options.get('seed',DEFAULT_SEED),
                             draw,stochastic=stochastic)
    options['_sampler'] = sampler
    failed_bus = np.zeros((count,len(buses)),bool)
    failed_line = [np.zeros(len(lines),bool)] * len(starts)
    hourly = None
    if case in ('combined','flood'):
        failed_bus, hourly = flood_outages(folder, Path(flood_path), buses, hours, draw, fragility=fragility,
                                           options=options, include_depths=True, compact=True)
    if case in ('combined','wind'):
        if is_prepared(wind_path,'wind'):
            probabilities = wind_probabilities(wind_path,lines,hours,options.get('audit'),dispatch_minutes=minutes)
            inventory_file = folder/'wind_route_inventory.csv'
            if inventory_file.is_file():
                keys = ['from_bus', 'to_bus', 'circuit']
                inventory = pd.read_csv(inventory_file)
                included = pd.MultiIndex.from_frame(inventory.loc[inventory.sample_count > 0, keys])
                excluded = ~pd.MultiIndex.from_frame(lines[keys]).isin(included)
                ignored = int(np.any(probabilities[:, excluded] > 0, axis=0).sum())
                probabilities[:, excluded] = 0.
                if 'audit' in options:
                    options['audit']['wind'].update(excluded_branches=int(excluded.sum()),
                                                    excluded_with_input_probability=ignored)
                if ignored:
                    print(f'The wind inventory excludes {ignored} branches with supplied nonzero probabilities.')
        else:
            probabilities = assigned_wind(Path(wind_path),folder,lines,hours,options)
        failed_line = wind_dispatch_masks(probabilities,lines,draw,options.get('wind_rule'),sampler)
        final_wind = np.atleast_2d(failed_line[-1])
        expected = int(final_wind[0].sum()) if fixed_wind else float(probabilities[-1].sum())
        sampler.add_control(final_wind,expected)
        if fixed_wind:
            sampler.design['hazards']['wind'] = dict(threshold_rule=.5)
        elif sampler.method == 'control-variate':
            options['_control_cov_lines'] = probabilities @ (1.-probabilities[-1])
        if 'wind_detail' in options:
            # A fixed wind history broadcasts to all flood draws in a combined run.
            estimated = final_wind[0].astype(float) if fixed_wind else sampler.fraction(final_wind)
            options['wind_detail'].update(final_loss_probability=probabilities[-1],
                observed_draw_fraction=final_wind.mean(axis=0),estimated_draw_fraction=estimated)
        if 'audit' in options:
            options['audit'].setdefault('wind',{}).update(
                damage_seed=sampler.seed, expected_final_failed_circuits=float(probabilities[-1].sum()))
    if hourly is not None and case=='combined':
        window_states, dispatch_states = options['_flood_states']
        hourly.attrs['estimated_draw_fraction'] = sampler.fraction(window_states)
        hourly.attrs['last_dispatch_estimated_fraction'] = sampler.fraction(dispatch_states)
    if 'sampling_info' in options:
        info = options['sampling_info']
        info.update(method=sampler.design['method'],draw_ids=sampler.draw_ids,design=sampler.design,
                    likelihood_weights=sampler.likelihood_weights,control_values=sampler.control_values,
                    control_expectation=sampler.control_expectation)
        if sampler.method == 'control-variate':
            info.update(control_cov_stations=options.get('_control_cov_stations',np.zeros(len(starts))),
                        control_cov_lines=options.get('_control_cov_lines',np.zeros(len(starts))))
    flood_index = hourly.attrs['dispatch_state_index'] if hourly is not None else elapsed_minutes//180
    # Blocks within one native input interval share immutable arrays.
    blocks = [(loads[d],failed_bus[f],wind)
              for d,f,wind in zip(demand_index,flood_index,failed_line)]
    result = (buses,gen,lines,generators_at,ends), blocks, starts
    return (*result, hourly) if include_depths else result
