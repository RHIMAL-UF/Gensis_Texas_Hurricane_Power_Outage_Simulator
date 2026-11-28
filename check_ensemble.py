"""Check reproducible wind sampling and draw-specific service on a three-bus grid."""
from tempfile import TemporaryDirectory
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd

from ensemble import solve_run
from power_models import dispatch
from simulation_inputs import station_probabilities, wind_realizations


def check_flood_curves():
    data = Path(__file__).resolve().parent/'data'
    depths = np.array([0., .2, 1.2, 1.6, 3., 4.])
    targets = np.zeros_like(depths)
    _, linear = station_probabilities(data,'linear',depths,targets)
    np.testing.assert_allclose(linear, [0.,0.,1/2.8,.5,1.,1.])
    _, lognormal = station_probabilities(data,'lognormal',depths,targets)
    _, historical = station_probabilities(data,'whole-station',depths,targets)
    np.testing.assert_array_equal(lognormal, historical)
    np.testing.assert_allclose(lognormal[[0,2]], [0.,.5])
    assert linear[3] < lognormal[3]


def check_sampling():
    circuits = pd.DataFrame({'from_bus': [1, 1, 2], 'to_bus': [2, 2, 3], 'circuit': [1, 2, 1]})
    probability = np.array([[0, .25, 1], [.15, .65, 1], [.8, .65, 1]])
    sampled = wind_realizations(probability, circuits, None)
    assert sampled.shape == (3, 200, 3)
    assert not sampled[0,:,0].any() and sampled[:,:,2].all()
    assert (sampled[1:] >= sampled[:-1]).all()
    for draw in (1, 37, 200):
        np.testing.assert_array_equal(wind_realizations(probability, circuits, draw), sampled[:,draw-1])
    np.testing.assert_array_equal(wind_realizations(probability[:,::-1], circuits.iloc[::-1], None),
                                  sampled[:,:,::-1])
    assert 0 < sampled[0,:,1].sum() < sampled[1,:,1].sum() < 200


def check_dispatch():
    buses = pd.DataFrame({'bus': [1, 2, 3], 'station': ['A', 'B', 'B']})
    generator = pd.DataFrame([dict(bus=1, min_mw=0., max_mw=100., initial_mw=30., status='Closed',
        ramp_mw_h=1., min_up_h=3, min_down_h=3, start_cost=5., stop_cost=5.,
        fixed_cost_h=0., price1=1., price2=2., price3=3., price4=4.)])
    circuit = pd.DataFrame([dict(from_bus=1, to_bus=2, circuit=1, x_pu=.1, limit_mw=100.),
                            dict(from_bus=2, to_bus=3, circuit=1, x_pu=.1, limit_mw=100.)])
    grid = buses, generator, circuit, np.array([0]), np.array([[0, 1], [1, 2]])
    wind = wind_realizations(np.array([[.25, 0.], [.65, 0.]]), circuit, None)
    load = np.array([0., 12., 18.])
    blocks = [(load, np.zeros(3, dtype=bool), lines) for lines in wind]
    starts = pd.date_range('2017-08-25', periods=2, freq='3h', tz='UTC')
    for model in ('dc', 'scuc'):
        with TemporaryDirectory() as temp:
            path = Path(temp)/'stations.npz'
            rows, _, _, _, traces = solve_run(grid, blocks, starts, model, station_output=path)
            if model == 'scuc':
                assert traces.attrs['scuc_security'] == {'mode': 'base-case'}
            with np.load(path) as stations:
                np.testing.assert_array_equal(stations['station_ids'], ['A','B'])
                np.testing.assert_array_equal(stations['draw_ids'], np.arange(1,201))
                for t in range(len(blocks)):
                    mw = stations[f'unserved_mw_{t:04d}']
                    assert mw.shape == (200, 2)
                    np.testing.assert_allclose(mw[:,0], 0)
                    np.testing.assert_allclose(mw[:,1], 30*wind[t,:,0])
        np.testing.assert_allclose([r['unserved_mw'] for r in rows], 30 * wind.mean(axis=1)[:,0])
        np.testing.assert_allclose(traces.unserved_mw, 30 * traces.wind_failed_lines)
        # Replay a draw that disconnects both of station B's buses in the second interval.
        index = np.flatnonzero(wind[1,:,0] & ~wind[0,:,0])[0]
        single = [(demand, stations, lines[index]) for demand, stations, lines in blocks]
        with TemporaryDirectory() as temp:
            path = Path(temp)/'replay.npz'
            *_, replay = solve_run(grid, single, starts, model, draw=index+1, station_output=path)
            with np.load(path) as station_draw:
                np.testing.assert_array_equal(station_draw['draw_ids'], [index+1])
                np.testing.assert_allclose(station_draw['unserved_mw_0000'], [[0., 0.]])
                np.testing.assert_allclose(station_draw['unserved_mw_0001'], [[0., 30.]])
        expected = traces.loc[traces['draw'] == index+1].reset_index(drop=True)
        pd.testing.assert_frame_equal(replay, expected)


def check_flood_attribution():
    buses = pd.DataFrame({'station':['source','first','second']})
    generator = pd.DataFrame([dict(bus=0, status='Closed', initial_mw=23., min_mw=0., max_mw=23.,
        ramp_mw_h=600., min_up_h=0., min_down_h=0., fixed_cost_h=.01, start_cost=.01,
        stop_cost=.01, price1=1., price2=1., price3=1., price4=1.)])
    lines = pd.DataFrame({'x_pu':[.1,.1], 'limit_mw':[100.,100.]})
    grid = buses, generator, lines, np.array([0]), np.array([[0,1],[0,2]])
    starts = pd.date_range('2017-08-25',periods=3,freq='1h',tz='UTC')
    blocks = []
    for t in range(3):
        failed = np.zeros((3,3),bool)
        failed[0,1] = t>=1
        failed[1,1] = t>=2
        wind = np.zeros((3,2),bool)
        wind[1,1] = True
        blocks.append((np.array([0.,10.+t,20.]),failed,wind))
    with TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        def inspect(grid,window,*args,**kwargs):
            if len(window)==2:
                np.testing.assert_array_equal(window[0][1],window[1][1])
                np.testing.assert_array_equal(window[0][2],window[1][2])
                assert window[1][0][1]==window[0][0][1]+1
            return dispatch(grid,window,*args,**kwargs)
        with patch('ensemble.dispatch',side_effect=inspect) as calls:
            *_, serial = solve_run(grid,blocks,starts,'scuc',station_output=tmp/'stations.npz',
                                   flood_attribution=True,likelihood_ratios=[1,2,1])
            assert calls.called
        np.testing.assert_allclose(serial.flood_free_unserved_mw,[7,20,7,8,20,8,9,20,9],atol=1e-6)
        np.testing.assert_allclose(serial.flood_attributable_mw,[0,0,0,3,0,0,3,12,0],atol=1e-6)
        np.testing.assert_array_equal(serial.loc[serial.flood_failed_stations==0,'flood_attributable_mw'],0)
        np.testing.assert_allclose(serial.unserved_mw,serial.flood_free_unserved_mw+serial.flood_attributable_mw)
        with np.load(tmp/'stations.npz') as a:
            for t in range(3):
                ref = serial[serial.start_hour==t]
                delta = a[f'flood_attributable_mw_{t:04d}']
                np.testing.assert_array_equal(delta[ref.flood_failed_stations==0],0)
                np.testing.assert_allclose(delta.sum(axis=1),ref.flood_attributable_mw,atol=1e-6)
        flood_only = [(load,failed,np.zeros(2,bool)) for load,failed,_ in blocks]
        *_, shared = solve_run(grid,flood_only,starts,'dc',flood_attribution=True)
        np.testing.assert_allclose(shared.flood_free_unserved_mw,np.repeat([7.,8.,9.],3))
        np.testing.assert_allclose(shared.flood_attributable_mw,[0,0,0,3,0,0,3,3,0])
        for replay in (False,True):
            *_, parallel = solve_run(grid,blocks,starts,'scuc',flood_attribution=True,
                                     workers=2,checkpoint=tmp/'windows.sqlite')
            np.testing.assert_allclose(parallel.flood_attributable_mw,serial.flood_attributable_mw,atol=1e-6)
            if replay:
                assert parallel.attrs['scuc_execution']['windows_computed']==0


if __name__ == '__main__':
    check_flood_curves()
    check_sampling()
    check_dispatch()
    check_flood_attribution()
    print('Passed 200-draw sampling, persistence, circuit ordering, DC and SCUC dispatch, and individual replay.')
