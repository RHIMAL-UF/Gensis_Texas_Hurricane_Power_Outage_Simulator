"""Dispatch the actual grid state in each realization and then average its outputs."""
from collections import OrderedDict
from contextlib import ExitStack
from zipfile import ZIP_DEFLATED, ZipFile
from functools import partial
import numpy as np
import pandas as pd
from power_models import dispatch
from solver_backends import resolve_scuc_security, resolve_solver
from estimators import normalized_draw_weights


STATION_DRAW_FILE = 'substation_draw_intervals.npz'


def _save_array(archive, name, data):
    with archive.open(name+'.npy', 'w', force_zip64=True) as stream:
        np.lib.format.write_array(stream, np.asarray(data), allow_pickle=False)


def solve_run(grid, blocks, starts, model='dc', solver=None, draw=None, *, station_output=None, likelihood_ratios=None,
              geographic_output=None, scuc_security=None, response_minutes=None, workers=1, checkpoint=None,
              implemented_intervals=None, flood_attribution=False):
    """Forecast demand with currently realized damage. Optionally pair each draw with its flood-free history."""
    solver = resolve_solver(model, solver)
    if implemented_intervals is not None:
        if not isinstance(implemented_intervals,(int,np.integer)) or not 1<=implemented_intervals<=len(starts):
            raise ValueError('Choose a positive number of implemented intervals within the supplied horizon.')
    if workers<1 or (model!='scuc' and (workers!=1 or checkpoint is not None)):
        raise ValueError('Parallel windows and checkpoint files require SCUC and a positive worker count.')
    with ExitStack() as stack:
        archive = None
        if station_output is not None:
            archive = stack.enter_context(ZipFile(station_output, 'x', compression=ZIP_DEFLATED,
                                                   compresslevel=1))
        if geographic_output is not None:
            stack.enter_context(geographic_output)
        dispatcher = dispatch
        if model=='dc' and solver=='cplex' and 'unit_id' in grid[1] and 'device' in grid[2]:
            from solver_backends import cplex_session
            from texas7k_dispatch import Dispatch
            _, engine = stack.enter_context(cplex_session())
            dispatcher = Dispatch(engine,grid)
        security = None
        batch = None
        if model=='scuc':
            from scuc_security import Security
            scuc_security = resolve_scuc_security(scuc_security,response_minutes)
            response_minutes = 10. if response_minutes is None else response_minutes
            security = Security(response_minutes) if scuc_security=='n-1' else False
            if workers>1 or checkpoint is not None:
                from scuc_batch import BatchSCUC
                batch = BatchSCUC(stack,grid,workers,checkpoint,scuc_security,response_minutes)
        result = _solve_run(grid,blocks,starts,model,solver,draw,dispatcher,archive,likelihood_ratios,geographic_output,
                            security,batch,implemented_intervals,flood_attribution)
        if model=='scuc':
            result[-1].attrs['scuc_security'] = security.audit if security else dict(mode='base-case')
            if batch:
                result[-1].attrs['scuc_execution'] = dict(workers=workers,cplex_threads_per_worker=1,
                    windows_computed=batch.computed,windows_restored=batch.reused)
        if dispatcher is not dispatch:
            result[-1].attrs['independent_solver_retries'] = dispatcher.fallbacks
        return result


def _solve_run(grid,blocks,starts,model,solver,draw,solve,archive=None,likelihood_ratios=None,geographic_output=None,
               security=None,batch=None,implemented_intervals=None,flood_attribution=False):
    dt = (starts[1]-starts[0])/pd.Timedelta(hours=1) if len(starts)>1 else pd.Timedelta(starts.freq or "3h")/pd.Timedelta(hours=1)
    starts = starts[:implemented_intervals]
    if solve is dispatch:
        solve = partial(dispatch,duration_h=dt,security=security)
    buses, gen = grid[:2]
    n = max(len(np.atleast_2d(mask)) for mask in blocks[0][1:])
    initial = None
    if model == 'scuc':
        initial = (gen.status.eq('Closed').to_numpy(), gen.initial_mw.to_numpy(),
                   np.full(len(gen), 1_000_000))
    # Reference histories have their own commitments and retain the corresponding draw's wind.
    reference_count = 0
    if flood_attribution:
        # Flood-only studies and common wind histories need a single chronological reference.
        wind_shapes = (np.shape(block[2]) for block in blocks[:len(starts)])
        reference_count = n if any(len(shape)==2 and shape[0]>1 for shape in wind_shapes) else 1
    histories = n + reference_count
    previous = [initial]*histories
    dry = np.zeros(len(buses), dtype=bool)
    ever_flooded = np.zeros(n, dtype=bool)
    station_ids, first_bus, station_index = np.unique(buses.station, return_index=True, return_inverse=True)
    draw_ids = np.array([draw]) if draw is not None else np.arange(1,n+1)
    weight_columns = {}
    weights = np.full(n, 1/n)
    if likelihood_ratios is not None:
        ratios = np.asarray(likelihood_ratios, dtype=float)
        weights = normalized_draw_weights(ratios, n)
        weight_columns = dict(likelihood_ratio=ratios, normalized_weight=weights)
    # Scale unequal contributions relative to an ordinary draw, then divide by n.
    # Equal-weight histories take the same accumulation path as historical ensembles.
    multiplier = weights*n
    if geographic_output is not None:
        geographic_output.start(draw_ids, weights, weight_columns.get('likelihood_ratio',np.ones(n)), starts, dt)
    if geographic_output is not None or flood_attribution:
        bus_shed = np.empty((n,len(buses)), dtype=np.float64)
    if flood_attribution:
        reference_shed = np.empty((reference_count,len(buses)))
    if archive is not None:
        _save_array(archive, 'station_ids', station_ids.astype(str))
        _save_array(archive, 'draw_ids', draw_ids)
        for key, values in weight_columns.items():
            _save_array(archive, key, values)
        _save_array(archive, 'start_utc', [t.isoformat() for t in starts])
        _save_array(archive, 'start_hour', np.arange(len(starts))*dt)
        _save_array(archive, 'duration_h', np.full(len(starts), dt))
        station_shed = np.empty((n, len(station_ids)), dtype=np.float64)
    traces, rows, shedding, generation, commitment = [], [], [], [], []
    cache = OrderedDict()
    for t,(load, failed, wind) in enumerate(blocks[:len(starts)]):
        window = blocks[t:t+(2 if model=='scuc' else 1)]
        failed = np.broadcast_to(failed,(n,len(buses)))
        wind = np.broadcast_to(wind,(n,len(grid[2])))
        if model=='scuc':
            cache.clear()
        total_shed = np.zeros(len(buses))
        total_gen = np.zeros(len(gen))
        total_on = np.zeros(len(gen))
        counts = failed[:,first_bus].sum(axis=1)
        line_counts = wind.sum(axis=1)
        losses, direct, trips = [], [], []
        common = (load.tobytes(),) if model=='dc' else ()
        # Realized and reference draws with equal inputs share one dispatch, including before first damage.
        masks = list(failed) + [dry]*reference_count
        winds = list(wind) + list(wind[:reference_count])
        keys = [common + (mask.tobytes(),)*len(window)
                + (line.tobytes(),)*len(window) for mask,line in zip(masks,winds)]
        if model=='scuc':
            keys = [key+tuple(a.tobytes() for a in prior) for key,prior in zip(keys,previous)]
        def actual_window(i):
            return [(b[0],masks[i],winds[i]) for b in window]
        if batch:
            unique = {}
            for i,key in enumerate(keys):
                if key not in unique:
                    unique[key] = (actual_window(i),previous[i])
            cache.update(batch.evaluate(t,window,unique,dt,security.audit if security else {}))
        for i,key in enumerate(keys):
            if key not in cache:
                if security:
                    # Match the worker path: cuts learned for another draw must not affect this schedule.
                    for topology in security.cache.values():
                        topology.learned.clear()
                cache[key] = solve(grid,actual_window(i),model,previous[i],solver=solver)
                if len(cache)>max(512,histories):
                    cache.popitem(last=False)
            shed, power, new_on, tripped = cache[key]
            cache.move_to_end(key)
            if new_on is not None:
                on, _, tenure = previous[i]
                previous[i] = (new_on,power,np.where(new_on==on,tenure+1,1))
            lost = shed.sum()
            if abs(load.sum()-lost-power.sum())>.01:
                raise RuntimeError(f'Power balance failed at hour {dt*t}, schedule {i+1}.')
            if i >= n:
                reference_shed[i-n] = shed
                continue
            if new_on is not None:
                total_on += multiplier[i]*new_on
            if archive is not None:
                station_shed[i] = np.bincount(station_index, weights=shed, minlength=len(station_ids))
            if geographic_output is not None or flood_attribution:
                bus_shed[i] = shed
            losses.append(lost)
            direct.append(load[failed[i]].sum())
            trips.append(tripped)
            total_shed += multiplier[i]*shed
            total_gen += multiplier[i]*power
        impact = None
        trace_impact, mean_impact = {}, {}
        if flood_attribution:
            ever_flooded |= failed.any(axis=1)
            impact = bus_shed-reference_shed
            if np.any(impact[~ever_flooded] != 0):
                raise RuntimeError('A flood-free draw diverged from its matched reference before first damage.')
            for name,values in [('flood_free_unserved',reference_shed),('flood_attributable',impact)]:
                mw = np.broadcast_to(values.sum(axis=1),(n,))
                trace_impact[name+'_mw'],trace_impact[name+'_mwh'] = mw,mw*dt
                mean_impact[name+'_mw'],mean_impact[name+'_mwh'] = weights@mw,(weights@mw)*dt
            if archive is not None:
                signed = np.stack([np.bincount(station_index,weights=row,minlength=len(station_ids)) for row in impact])
                np.testing.assert_allclose(signed.sum(axis=1),trace_impact['flood_attributable_mw'],rtol=1e-10,atol=1e-7)
                _save_array(archive,f'flood_attributable_mw_{t:04d}',signed)
        if archive is not None:
            np.testing.assert_allclose(station_shed.sum(axis=1), losses, rtol=1e-10, atol=1e-7)
            _save_array(archive, f'unserved_mw_{t:04d}', station_shed)
        if geographic_output is not None:
            if flood_attribution:
                geographic_output.interval(t, bus_shed, load, losses, flood_impact=impact)
            else:
                geographic_output.interval(t, bus_shed, load, losses)
        shedding.append(total_shed/n)
        generation.append(total_gen/n)
        if model=='scuc':
            commitment.append(total_on/n)
        traces.append(pd.DataFrame(dict(draw=draw_ids, **weight_columns, **trace_impact,
            start_hour=dt*t, duration_h=dt, unserved_mw=losses, unserved_mwh=dt*np.array(losses),
            direct_station_mwh=dt*np.array(direct), flood_failed_stations=counts,wind_failed_lines=line_counts, emergency_unit_trips=trips)))
        lost = weights @ losses
        direct_mean = weights @ direct
        rows.append(dict(start_utc=starts[t].isoformat(),start_hour=dt*t,duration_h=dt,**mean_impact,
            demand_mw=load.sum(),served_mw=load.sum()-lost,unserved_mw=lost,unserved_mwh=dt*lost,
            direct_station_mwh=dt*direct_mean,additional_mwh=dt*(lost-direct_mean),
            flood_failed_stations=weights @ counts,emergency_unit_trips=weights @ trips,wind_failed_lines=weights @ line_counts))
        print(f'Completed {dt*(t+1)} of {dt*len(starts)} hours across {n} realization(s).',flush=True)
    if geographic_output is not None:
        geographic_output.finish()
    return rows,shedding,generation,commitment,pd.concat(traces,ignore_index=True)
