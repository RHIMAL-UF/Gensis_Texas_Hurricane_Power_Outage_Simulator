"""Verify draw-level geographic allocation, including two buses at the same station."""
from pathlib import Path
from tempfile import TemporaryDirectory
import hashlib

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

from ensemble import solve_run
from statewide_outages import (GeographicOutages, PEAK_COLUMNS, PEAK_DEMAND, COVERAGE_COLUMNS,
                              ensure_maximum_outage, read_geographic_interval)


def check(folder):
    buses = pd.DataFrame(dict(bus=[1,2,3], station=['source','site','site'], base_mw=[0.,10.,20.]))
    gen = pd.DataFrame([dict(bus=1, min_mw=0., max_mw=50., initial_mw=30., status='Closed',
                             ramp_mw_h=50., min_up_h=0, min_down_h=0, start_cost=0., stop_cost=0.,
                             fixed_cost_h=0., price1=1., price2=1., price3=1., price4=1.)])
    lines = pd.DataFrame(dict(from_bus=[1,1], to_bus=[2,3], circuit=1, x_pu=.1, limit_mw=50.))
    grid = (buses,gen,lines,np.array([0]),np.array([[0,1],[0,2]]))
    areas = {'zip': ['77001','79901','75001','UNASSIGNED'],
             'block_group': ['480010001001','480010001002','480010001003']}
    # The archive deliberately lists its buses in a different order from the model.
    shares = {'zip': [[0,.75,0,.25],[0,0,0,0],[1,0,0,0]],
              'block_group': [[.25,.75,0],[0,0,0],[1,0,0]]}
    arrays = dict(bus_ids=[3,1,2])
    for key, ids in areas.items():
        m = csr_matrix(shares[key])
        arrays.update({key+'_ids': ids, key+'_data': m.data, key+'_indices': m.indices, key+'_indptr': m.indptr})
    (folder/'geography').mkdir()
    np.savez(folder/'geography/allocation.npz', **arrays)
    no_wind = np.zeros((3,2), dtype=bool)
    wind = np.array([[[1,0],[0,1],[0,0]],[[1,0],[0,1],[1,1]]], dtype=bool)
    blocks = [(buses.base_mw.to_numpy(), np.zeros(3,dtype=bool), w) for w in [no_wind,*wind]]
    starts = pd.date_range('2017-08-25', periods=3, freq='15min', tz='UTC')
    geo = GeographicOutages(folder,folder,buses)
    rows,_,_,_,traces = solve_run(grid,blocks,starts,'dc','highs',None,
                                  likelihood_ratios=[1,6,3],geographic_output=geo)
    weights = np.array([.1,.6,.3])
    for key, ids in areas.items():
        with np.load(folder/f'{key}_draw_intervals.npz') as z:
            np.testing.assert_array_equal(z['area_ids'],ids)
            np.testing.assert_array_equal(z['draw_ids'],[1,2,3])
            np.testing.assert_allclose(z['normalized_weight'],weights)
            np.testing.assert_allclose(z['duration_h'],.25)
            assert z['active_area_index_0000'].size == 0
            event = np.zeros((3,len(ids)))
            for t, w in enumerate([no_wind,*wind]):
                expected = (w * [10,20]) @ np.asarray(shares[key])[[2,0]]
                values = read_geographic_interval(z,t)
                np.testing.assert_allclose(values,expected,atol=1e-8)
                total = traces[traces.start_hour.eq(t*.25)].unserved_mw
                np.testing.assert_allclose(values.sum(1),total)
                np.testing.assert_allclose(weights @ values.sum(1),rows[t]['unserved_mw'])
                event += values*.25
            np.testing.assert_allclose(z['unserved_mwh'],event)
            np.testing.assert_allclose(z['requested_mwh'].sum(),22.5)
        field = 'zip_code' if key=='zip' else 'block_group_id'
        summary = pd.read_csv(folder/f'{key}_event_summary.csv',dtype={field:str}).set_index(field).loc[ids]
        np.testing.assert_allclose(summary.least_draw_unserved_mwh,event[0])
        np.testing.assert_allclose(summary.worst_draw_unserved_mwh,event[1])
        np.testing.assert_allclose(summary.mean_unserved_mwh,weights @ event)
        np.testing.assert_allclose(summary.std_unserved_mwh,np.sqrt(weights @ (event-weights @ event)**2))
        np.testing.assert_allclose(summary.p50_unserved_mwh,event[1])
        np.testing.assert_allclose(summary[list(PEAK_COLUMNS)],np.column_stack((values[0],weights@values,values[2])))
    assert geo.summary['least_draw_id']==1 and geo.summary['worst_draw_id']==2
    assert geo.summary['max_outage_draw_id']==3 and geo.summary['maximum_statewide_unserved_mw']==30
    assert geo.summary['max_outage_start_utc']==starts[-1].isoformat()
    assert geo.summary['allocation_sha256']==hashlib.sha256((folder/'geography/allocation.npz').read_bytes()).hexdigest()
    d = pd.read_csv(folder/'zip_draw_events.csv.gz',dtype={'zip_code':str})
    assert len(d)==12
    np.testing.assert_allclose(d.groupby('draw').unserved_mwh.sum(), [5,10,7.5])
    z = pd.read_csv(folder/'zip_interval_statistics.csv.gz',dtype={'zip_code':str})
    assert len(z)==12
    np.testing.assert_allclose(z.groupby('start_hour').mean_unserved_mw.sum(),[r['unserved_mw'] for r in rows])
    np.testing.assert_allclose(z[z.zip_code=='75001'].requested_mw,0)
    check_maximum_replay(folder, buses)
    check_widest_zip_outage(folder, buses)
    check_flood_change(folder,buses)
    print('Verified weighted ZIP and block-group allocations, unassigned load, and all per-draw intervals.')


def check_flood_change(folder,buses):
    stage = folder/'flood-change'
    stage.mkdir()
    draws = np.array([1,2])
    weights = np.array([.25,.75])
    starts = pd.date_range('2017-08-25',periods=2,freq='1h',tz='UTC')
    baseline = np.array([[0.,6.,5.],[0.,6.,5.]])
    impact = np.array([[0.,4.,-5.],[0.,0.,0.]])
    with GeographicOutages(folder,stage,buses) as geo:
        geo.start(draws,weights,np.ones(2),starts,1.)
        records = []
        for t,delta in enumerate((np.zeros_like(impact),impact)):
            gross = baseline+delta
            geo.interval(t,gross,buses.base_mw.to_numpy(),gross.sum(1),flood_impact=delta)
            records.extend(dict(draw=d,start_hour=t,unserved_mw=total,flood_attributable_mw=net)
                           for d,total,net in zip(draws,gross.sum(1),delta.sum(1)))
        geo.finish()
    pd.DataFrame(records).to_csv(stage/'draw_intervals.csv',index=False)
    ensure_maximum_outage(stage,dict(statewide_geography=geo.summary,flood_attribution={}))
    coverage = geo.summary['flood_attributable_zip_coverage']
    assert (coverage['interval_index'],coverage['most_draw_id'],coverage['most_zip_count'])==(1,1,1)
    for key, matrix in geo.matrix.items():
        expected = (matrix.T @ impact.T).T
        with np.load(stage/f'{key}_draw_intervals.npz') as archive:
            np.testing.assert_array_equal(read_geographic_interval(archive,0,'flood_attributable_mw'),0.)
            np.testing.assert_allclose(read_geographic_interval(archive,1,'flood_attributable_mw'),expected)
            np.testing.assert_allclose(archive['flood_attributable_mwh'],expected)
        area = pd.read_csv(stage/f'{key}_event_summary.csv')
        np.testing.assert_allclose(area.mean_flood_attributable_mwh,weights @ expected)
    zips = pd.read_csv(stage/'zip_interval_statistics.csv.gz')
    np.testing.assert_allclose(zips.groupby('start_hour').mean_flood_attributable_mw.sum(),[0.,-.25])
    draws_table = pd.read_csv(stage/'zip_draw_events.csv.gz')
    np.testing.assert_allclose(draws_table.groupby('draw').flood_attributable_mwh.sum(),[-1.,0.])


def check_maximum_replay(folder, buses):
    # The highest-MWh draw, largest instantaneous statewide MW, and peak of
    # each individual area give different answers in this case.
    draw_ids = np.array([47,5,33])
    demand = buses.base_mw.to_numpy()
    power = np.array([[[9,0],[0,12],[0,12]],
                      [[10,11],[9,12],[0,16]],
                      [[0,20],[10,11],[6,15]],
                      [[10,10],[0,0],[0,0]]])
    starts = pd.date_range('2017-08-25', periods=len(power), freq='15min', tz='UTC')
    for zero in (False, True):
        stage = folder/('zero' if zero else 'ties')
        stage.mkdir()
        with GeographicOutages(folder,stage,buses) as geo:
            geo.start(draw_ids, np.array([.6,.3,.1]), np.array([6,3,1]), starts, .25)
            traces = []
            for t, losses in enumerate(power):
                bus_mw = np.column_stack((np.zeros(len(draw_ids)), np.zeros_like(losses) if zero else losses))
                network = bus_mw.sum(axis=1)
                geo.interval(t, bus_mw, demand, network)
                traces.extend(dict(draw=draw, start_hour=t*.25, unserved_mw=mw) for draw, mw in zip(draw_ids,network))
            geo.finish()
        dt = 0 if zero else 1
        assert geo.summary['max_outage_draw_id']==5
        assert geo.summary['max_outage_interval_index']==dt
        assert geo.summary['max_outage_start_hour']==dt*.25 and geo.summary['max_outage_duration_h']==.25
        assert geo.summary['max_outage_start_utc']==starts[dt].isoformat()
        assert geo.summary['maximum_statewide_unserved_mw']==(0 if zero else 21)
        assert geo.summary['minimum_draw_id_at_peak']==(5 if zero else 33)
        assert geo.summary['minimum_statewide_unserved_mw_at_peak']==(0 if zero else 16)
        np.testing.assert_allclose(geo.summary['mean_statewide_unserved_mw_at_peak'],0 if zero else 20.5)
        if not zero:
            assert geo.summary['worst_draw_id']==47
        expected = {'zip': [[0,12,0,4],[8.7,8.85,0,2.95],[9,9,0,3]],
                    'block_group': [[4,12,0],[11.65,8.85,0],[12,9,0]]}
        expected_demand = {'zip':[10,15,0,5], 'block_group':[15,15,0]}
        # Reorder each event table and scramble the old trace rows to exercise
        # ID-based lookup on historical runs with nonconsecutive draw IDs.
        pd.DataFrame(traces[::-1]).to_csv(stage/'draw_intervals.csv', index=False)
        identifiers = {'zip':'zip_code','block_group':'block_group_id'}
        for key, id_col in identifiers.items():
            path = stage/f'{key}_event_summary.csv'
            table = pd.read_csv(path, dtype={id_col:str})
            np.testing.assert_allclose(table[list(PEAK_COLUMNS)], np.asarray(expected[key]).T * (not zero))
            np.testing.assert_allclose(table[PEAK_DEMAND], expected_demand[key])
            missing_columns = PEAK_COLUMNS if zero else PEAK_COLUMNS[:2]
            table.iloc[::-1].drop(columns=[PEAK_DEMAND,*missing_columns]).to_csv(path,index=False)
        original = geo.summary.copy()
        run_summary = {'statewide_geography': {k:v for k,v in original.items()
                                              if not k.endswith('_at_peak') and not
                                              (zero and k.startswith(('max_outage_', 'maximum_statewide_')))}}
        ensure_maximum_outage(stage, run_summary)
        comparison = run_summary['statewide_geography']['zip_coverage']
        if zero:
            assert comparison['interval_index']==0 and comparison['fewest_draw_id']==comparison['most_draw_id']==5
            assert comparison['fewest_zip_count']==comparison['mean_zip_count']==comparison['most_zip_count']==0
        assert run_summary['statewide_geography']==dict(original,zip_coverage=comparison)
        for key, id_col in identifiers.items():
            path = stage/f'{key}_event_summary.csv'
            restored = pd.read_csv(path,dtype={id_col:str})
            np.testing.assert_allclose(restored[list(PEAK_COLUMNS)].iloc[::-1], np.asarray(expected[key]).T * (not zero))
            np.testing.assert_allclose(restored[PEAK_DEMAND].iloc[::-1], expected_demand[key])
        ensure_maximum_outage(stage, run_summary)


def check_widest_zip_outage(folder, buses):
    stage = folder/'coverage'
    stage.mkdir()
    draws = np.array([47,5,33])
    weights = np.array([.6,.3,.1])
    # The 20 MW peak reaches only one named ZIP. Later, two named ZIPs
    # tie on breadth, then MW, then time and finally draw ID.
    power = np.array([[[0,20],[0,10],[10,0]], [[4,8],[2,10],[5,0]],
                      [[6,8],[7,7],[0,8]], [[6,8],[7,7],[0,8]]])
    starts = pd.date_range('2017-08-25',periods=len(power),freq='15min',tz='UTC')
    with GeographicOutages(folder,stage,buses) as geo:
        geo.start(draws,weights,np.array([6,3,1]),starts,.25)
        traces = []
        for t, raw in enumerate(power):
            mw = np.column_stack((np.zeros(len(draws)),raw))
            total = mw.sum(axis=1)
            geo.interval(t,mw,buses.base_mw.to_numpy(),total)
            traces.extend(dict(draw=d,start_hour=t*.25,unserved_mw=v) for d,v in zip(draws,total))
        geo.finish()
    pd.DataFrame(traces[::-1]).to_csv(stage/'draw_intervals.csv',index=False)
    summary = dict(statewide_geography=geo.summary)
    ensure_maximum_outage(stage,summary)
    c = geo.summary['zip_coverage']
    assert geo.summary['maximum_statewide_unserved_mw']==20 and c['most_draw_statewide_mw']==14
    assert c['interval_index']==2 and (c['fewest_draw_id'],c['most_draw_id'])==(33,5)
    assert (c['fewest_zip_count'],c['most_zip_count'])==(1,2)
    np.testing.assert_allclose([c['mean_zip_count'],c['mean_statewide_mw']],[1.9,13.4])
    zip_table = pd.read_csv(stage/'zip_event_summary.csv',dtype={'zip_code':str}).set_index('zip_code')
    expected = [[0,5.7,7],[6,5.775,5.25],[0,0,0],[2,1.925,1.75]]
    np.testing.assert_allclose(zip_table.loc[['77001','79901','75001','UNASSIGNED'],list(COVERAGE_COLUMNS)],expected)
    group_table = pd.read_csv(stage/'block_group_event_summary.csv')
    np.testing.assert_allclose(group_table[list(COVERAGE_COLUMNS)].sum(),[8,13.4,14])


if __name__ == '__main__':
    with TemporaryDirectory() as tmp:
        check(Path(tmp))
