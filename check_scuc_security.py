"""Verify N−1 schedules against independent post-outage DC power-balance equations."""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

from power_models import dispatch
from scuc_security import Security, Topology, TOL_MW


def case(bus_count, branches, ratings, gen_bus, prices, *, capacities=None, ramps=None):
    ends = np.asarray(branches, dtype=int).reshape((-1, 2))
    lines = pd.DataFrame(dict(x_pu=np.full(len(ends), .1), limit_mw=ratings))
    gen = pd.DataFrame(dict(bus=gen_bus, min_mw=0., max_mw=100. if capacities is None else capacities,
                            ramp_mw_h=600. if ramps is None else ramps, min_up_h=0., min_down_h=0.,
                            fixed_cost_h=.01, start_cost=.01, stop_cost=.01,
                            **{f'price{i}': prices for i in range(1, 5)}))
    return pd.DataFrame(index=range(bus_count)), gen, lines, np.array(gen_bus), ends


def block(grid, load, *, failed_bus=(), failed_line=()):
    failed = np.zeros(len(load), dtype=bool)
    failed[list(failed_bus)] = True
    opened = np.zeros(len(grid[2]), dtype=bool)
    opened[list(failed_line)] = True
    return np.array(load, dtype=float), failed, opened


def verify_post_outages(grid, state, solution, minutes):
    """Open each branch or trip each unit and independently solve post-event nodal balance."""
    buses, gen, lines, gen_bus, ends = grid
    load, failed, opened = state
    shed, power, on, _ = solution
    served = load-shed
    active = ~(opened | failed[ends].any(axis=1))
    degree = np.bincount(ends[active].ravel(), minlength=len(buses))
    supply = ~failed[gen_bus] & (gen.max_mw.to_numpy()>0)
    def components(pairs):
        graph = csr_matrix((np.ones(len(pairs)),pairs.T),shape=(len(buses),len(buses)))
        return connected_components(graph,directed=False)[1]
    original = components(ends[active])
    gen_map = np.eye(len(buses))[:,gen_bus]
    ramp = gen.ramp_mw_h.to_numpy()*minutes/60
    upper = np.minimum(on*gen.max_mw.to_numpy(), power+ramp)
    events = [(None, [g]) for g in np.flatnonzero(on)]
    for k in np.flatnonzero(active):
        terminal = [b for b in ends[k] if degree[b]==1 and load[b]==0 and np.any(gen_bus==b)]
        trips = np.flatnonzero(gen_bus==terminal[0]).tolist() if terminal else []
        events.append((k, trips))
    for k, trips in events:
        live = active.copy()
        if k is not None:
            live[k] = False
        pairs = ends[live]
        incidence = np.eye(len(buses))[pairs[:,0]]-np.eye(len(buses))[pairs[:,1]]
        branch = (100./lines.x_pu.to_numpy()[live])[:,None]*incidence
        shift = lines.get('shift_rad', pd.Series(np.zeros(len(ends)))).to_numpy()[live]
        bias = (100./lines.x_pu.to_numpy()[live])*shift
        ratings = lines.limit_mw.to_numpy()[live]
        lower_p, upper_p = power.copy(), upper.copy() if trips else power.copy()
        lower_p[trips] = upper_p[trips] = 0.
        demand_after = served.copy()
        if k is not None:
            after = components(pairs)
            a,b = ends[k]
            if after[a]!=after[b]:
                has_supply = np.isin(after[[a,b]],after[gen_bus[supply]])
                if has_supply.sum()==1:
                    disconnected = after==(after[b] if has_supply[0] else after[a])
                    demand_after[disconnected] = 0.
                    # The remaining island loses precisely the pocket's served demand.
                    peers = supply & (original[gen_bus]==original[a])
                    lower_p,upper_p = power.copy(),power.copy()
                    lower_p[peers] = np.maximum(on[peers]*gen.min_mw.to_numpy()[peers],power[peers]-ramp[peers])
                    # The disconnected source-free pocket is de-energized.
                    deenergized = disconnected[pairs[:,0]]
                    bias[deenergized] = 0.
        # Independent nodal formulation with free angles and explicit post-event unit bounds.
        balance = np.column_stack([incidence.T @ branch, -gen_map])
        thermal = np.column_stack([branch, np.zeros((len(branch), len(gen)))])
        bounds = [(None, None)]*len(buses) + list(zip(lower_p, upper_p))
        result = linprog(np.zeros(len(bounds)), A_eq=balance, b_eq=incidence.T @ bias-demand_after,
                         A_ub=np.vstack([thermal, -thermal]), b_ub=np.r_[ratings+bias, ratings-bias],
                         bounds=bounds, method='highs')
        assert result.success, (k, trips, result.message)


def run(grid, states, solver, *, security=None, hours=1., prior_output=None):
    g = len(grid[1])
    previous = (np.ones(g, bool), np.zeros(g) if prior_output is None else np.array(prior_output),
                np.full(g, 100))
    if security is None:
        security = Security()
    solution = dispatch(grid, states, 'scuc', previous, solver=solver, duration_h=hours, security=security)
    if security is not False:
        verify_post_outages(grid, states[0], solution, security.response_minutes)
    return solution


def check_schedules(solver):
    grid = case(2, [(0,1), (0,1)], [40.,40.], [0,1], [1.,15.])
    intact = block(grid, [0,60])
    for hours in (.25, 1., 3.):
        base = run(grid, [intact], solver, security=False, hours=hours)
        secure = run(grid, [intact], solver, hours=hours)
        np.testing.assert_allclose(base[1], [60,0], atol=1e-6)
        np.testing.assert_allclose(secure[1], [40,20], atol=1e-6)
    opened = block(grid, [0,60], failed_line=[1])
    security = Security()
    run(grid, [intact, opened], solver, security=security)
    assert security.audit['verified_interval_solves']==2
    assert security.audit['branch_outages_checked']==3
    assert security.audit['islanding_branch_outages_checked']==1
    np.testing.assert_allclose(run(grid,[opened],solver,security=security)[0].sum(), 20., atol=1e-6)

    grid = case(1, [], [], [0,0], [1.,15.], ramps=[600.,60.])
    for minutes in (10.,30.):
        solution = run(grid,[block(grid,[60])],solver,security=Security(minutes),prior_output=[30,30])
        np.testing.assert_allclose(solution[1], [minutes,60-minutes], atol=1e-6)

    grid = case(2, [(0,1), (0,1)], [10.,10.], [1,0], [1.,15.])
    limited = run(grid,[block(grid,[0,70])],solver)
    np.testing.assert_allclose(limited[0], [0,50], atol=1e-6)
    grid = case(2, [(0,1), (0,1)], [10.,10.], [1,0,1], [1.,12.,20.], capacities=[100.,100.,60.])
    # Keep the remote backup committed, so proportional response to the local loss
    # overloads the corridor. More local response can keep all 70 MW served.
    grid[1].loc[:, 'min_up_h'] = 200.
    security = Security()
    deliverable = run(grid,[block(grid,[0,70])],solver,security=security)
    np.testing.assert_allclose(deliverable[1], [70,0,0], atol=1e-6)
    assert security.audit['security_resolves']>=1

    grid = case(2, [(0,1)], [100.], [0,0,1], [1.,2.,15.], capacities=[40.,40.,30.])
    np.testing.assert_allclose(run(grid,[block(grid,[0,70])],solver)[0], [0,40], atol=1e-6)
    grid = case(3, [(0,1)], [100.], [0,0,2], [1.,2.,15.])
    # No local supply on the radial load bus. A separate island has just one generator.
    np.testing.assert_allclose(run(grid,[block(grid,[0,30,40])],solver)[0], [0,0,40], atol=1e-6)
    # A radial pocket can include transit buses, parallel lines and multiple loads.
    # Put the generators last in the DFS order and reverse two branch directions.
    grid = case(4,[(0,1),(1,0),(2,1),(2,3)],[60.]*4,[3,3],[1.,2.])
    radial = Security()
    np.testing.assert_allclose(run(grid,[block(grid,[12,8,7,5])],solver,security=radial)[0],0,atol=1e-6)
    assert radial.audit['radial_load_outages_checked']==2
    np.testing.assert_allclose(run(grid,[block(grid,[12,8,7,5],failed_line=[2])],solver)[0],
                               [12,8,0,0],atol=1e-6)
    # Fast downward redispatch limits each individual load rejection to 40 MW.
    grid = case(3,[(0,1),(0,2)],[120.,120.],[0]*4,[1.,2.,3.,4.],ramps=[60.]*4)
    np.testing.assert_allclose(run(grid,[block(grid,[40,80,0])],solver)[0],[0,40,0],atol=1e-6)
    np.testing.assert_allclose(run(grid,[block(grid,[30,30,30])],solver)[0],0,atol=1e-6)
    # Rejection of the 50 MW pocket would make the cheap, slow unit export too
    # much through the two surviving 10 MW circuits. A different allocation
    # of downward response must serve the pocket and respect the export limit.
    class RadialCheck(Security):
        def certify(self,intervals,x,rounds):
            super().certify(intervals,x,rounds)
            assert any(interval.down_rows for interval in intervals)
    grid = case(3,[(0,1),(1,0),(1,2)],[10.,10.,100.],[0,0,1,1,1],
                [5.,6.,1.,20.,21.],ramps=[600.,600.,60.,600.,600.])
    result = run(grid,[block(grid,[50,10,50])],solver,security=RadialCheck(),prior_output=[30,20,40,10,10])
    np.testing.assert_allclose(result[0],0,atol=1e-6)
    assert result[1][2]<=40.+TOL_MW
    # Damage disconnects an entire generator bus and its incident circuits.
    grid = case(2, [(0,1), (0,1)], [40.,40.], [0,1], [1.,15.])
    damaged = block(grid,[10,60],failed_bus=[0])
    np.testing.assert_allclose(run(grid,[damaged],solver)[0], [10,60], atol=1e-6)


def check_branch_screen():
    # Directly re-solve DC angles with a phase shifter after every individual outage.
    ends = np.array([(0,1),(1,2),(2,0),(2,3),(3,0),(1,3),(1,3)])
    x = np.array([.1,.14,.17,.21,.09,.31,.29])
    shift = np.array([.005,0.,-.012,0.,0.,0.,0.])
    demand = np.array([55.,10.,-13.,-52.])
    incidence = np.eye(4)[ends[:,0]]-np.eye(4)[ends[:,1]]
    def flows(active):
        incidence_live = incidence[active]
        b = 100/x[active]
        laplacian = incidence_live.T @ (b[:,None]*incidence_live)
        rhs = demand+incidence_live.T @ (b*shift[active])
        theta = np.r_[0., np.linalg.solve(laplacian[1:,1:],rhs[1:])]
        return b*(incidence_live@theta-shift[active])

    all_lines = np.ones(len(ends),bool)
    base = flows(all_lines)
    rating = np.maximum(1., abs(base)*1.12)
    net = Topology(ends,x,rating,np.zeros(4,int),np.array([0,1]))
    excess = np.full((len(ends),len(ends)),-np.inf)
    for k in range(len(ends)):
        live = all_lines.copy()
        live[k] = False
        excess[live,k] = abs(flows(live))-rating[live]
    violations = net.branch_violations(base)
    expected = np.flatnonzero(excess.max(axis=1)>TOL_MW)
    np.testing.assert_array_equal(sorted(violations),expected)
    for m in expected:
        k,_,amount = violations[m]
        np.testing.assert_allclose([amount,excess[m,k]],excess[m].max(),atol=1e-8)

    # Every interaction is below the storage threshold. At high loading those
    # small transfers still cause overloads and must be screened exactly.
    ends = np.tile([[0,1]],(101,1))
    net = Topology(ends,np.ones(101),np.full(101,10.),np.zeros(2,int),np.array([0]))
    assert len(net.factor)==0
    violations = net.branch_violations(np.full(101,9.95))
    assert len(violations)==101
    np.testing.assert_allclose([e for _,_,e in violations.values()],9.95*101/100-10)


def check_draw_outputs(solver):
    from ensemble import solve_run

    grid = case(2, [(0,1), (0,1)], [40.,40.], [0,1], [1.,15.])
    grid[0]['station'] = ['A','B']
    grid[1]['initial_mw'] = [40.,20.]
    grid[1]['status'] = 'Closed'
    time = pd.date_range('2017-08-25', periods=2, freq='15min', tz='UTC')
    intact = block(grid,[0,60])
    storm = (intact[0], intact[1], np.array([[False,False],[False,True]]))
    with TemporaryDirectory() as temp:
        archive = Path(temp)/'substation_draw_intervals.npz'
        _,_,_,_,traces = solve_run(grid,[storm,storm],time,'scuc',solver,None,station_output=archive,scuc_security='n-1')
        assert traces.attrs['scuc_security']['mode']=='n-1'
        with np.load(archive) as results:
            np.testing.assert_array_equal(results['draw_ids'],[1,2])
            np.testing.assert_array_equal(results['station_ids'],['A','B'])
            for t in range(2):
                station = results[f'unserved_mw_{t:04d}']
                np.testing.assert_allclose(station,[[0,0],[0,20]],atol=1e-6)
                total = traces.loc[traces.start_hour==t/4].sort_values('draw').unserved_mw
                np.testing.assert_allclose(station.sum(axis=1),total,atol=1e-6)
        checkpoint = Path(temp)/'certified.sqlite'
        for replay in (False,True):
            *_, parallel = solve_run(grid,[storm,storm],time,'scuc',workers=2,checkpoint=checkpoint,scuc_security='n-1')
            np.testing.assert_allclose(parallel.unserved_mw,traces.unserved_mw,atol=1e-6)
            assert parallel.attrs['scuc_security']['verified_interval_solves']==6
            counts = parallel.attrs['scuc_execution']
            assert counts['windows_restored']==(4 if replay else 0)
            assert counts['windows_computed']==(0 if replay else 4)
        # The default mode must neither accept the N-1 checkpoint nor screen contingencies.
        with np.testing.assert_raises_regex(ValueError, 'different grid, solver or formulation'):
            solve_run(grid,[storm,storm],time,'scuc',checkpoint=checkpoint)
        base_checkpoint = Path(temp)/'base.sqlite'
        for replay in (False,True):
            *_, base = solve_run(grid,[storm,storm],time,'scuc',workers=2,checkpoint=base_checkpoint)
            assert base.attrs['scuc_security']=={'mode':'base-case'}
            assert base.attrs['scuc_execution']['windows_restored']==(4 if replay else 0)
            np.testing.assert_allclose(base.unserved_mw,0,atol=1e-6)
        # A prefix must retain the original look-ahead, even for an index
        # supplied without frequency metadata, and write just the implemented time.
        prefix = Path(temp)/'prefix.npz'
        dates = pd.DatetimeIndex(time.to_list())
        *_, traces = solve_run(grid,[storm,storm],dates,'scuc',workers=2,checkpoint=checkpoint,
                               station_output=prefix,implemented_intervals=1,scuc_security='n-1')
        assert traces.attrs['scuc_execution']['windows_restored']==2
        with np.load(prefix) as results:
            np.testing.assert_array_equal(results['duration_h'],[.25])
            np.testing.assert_array_equal(results['start_hour'],[0.])
            assert 'unserved_mw_0001' not in results


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--solver',choices=['cplex'],default='cplex')
    solver = parser.parse_args().solver
    check_branch_screen()
    check_schedules(solver)
    check_draw_outputs(solver)
    print(f'Passed N−1 transmission, generator reserve and post-outage DC checks with {solver}.')
