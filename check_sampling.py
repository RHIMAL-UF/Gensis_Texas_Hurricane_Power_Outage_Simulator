"""Verify damage sampling, draw replay, likelihood ratios and reported outage statistics."""
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from check_raster_timing import make_grid
from ensemble import solve_run
from estimators import control_variate_damage
from run_report import outage_distribution, report_weights
from sampling import SamplingDesign
from simulation_inputs import read_case


def check_thresholds():
    station_ids = ['A','B','C']
    p = np.array([.08,.2,.35])
    def thresholds(method, seed=20261124, draw=None, ids=station_ids, risk=p):
        design = SamplingDesign(method,seed,draw)
        u = design.thresholds('flood',ids,risk,np.ones(len(ids)))
        return u,design.likelihood_weights

    lhs,_ = thresholds('lhs')
    np.testing.assert_array_equal(np.sort((200*lhs).astype(int),axis=0),
                                  np.broadcast_to(np.arange(200)[:,None],lhs.shape))
    permuted,_ = thresholds('lhs',ids=station_ids[::-1],risk=p[::-1])
    np.testing.assert_array_equal(permuted,lhs[:,::-1])
    assert not np.array_equal(lhs[:,0],lhs[:,1])
    assert not np.array_equal(lhs,thresholds('lhs',seed=23)[0])
    random,_ = thresholds('random')
    historical = np.stack([np.random.default_rng([20261124,i]).random(3) for i in range(1,201)])
    np.testing.assert_array_equal(random,historical)
    np.testing.assert_array_equal(thresholds('control-variate')[0],random)

    importance,ratio = thresholds('importance')
    damaged = (importance < p).sum(axis=1)
    # The 50/50 proposal mixes the baseline with a proposal that triples failure odds.
    expected_ratio = 2 / (1 + 3.**damaged/np.prod(1+2*p))
    np.testing.assert_allclose(ratio,expected_ratio)
    assert damaged.mean() > p.sum()
    for method in ('lhs','random','control-variate','importance'):
        full,ratio = thresholds(method)
        for draw in (1,37,200):
            single,one_ratio = thresholds(method,draw=draw)
            np.testing.assert_array_equal(single,full[draw-1:draw])
            np.testing.assert_array_equal(one_ratio,ratio[draw-1:draw])


def check_report_statistics():
    draws = pd.DataFrame({'normalized_weight':[.01,.96,.03]}, index=pd.Index([17,80,3],name='draw'))
    traces = pd.DataFrame(dict(start_hour=[1,0,1,0,0,1],draw=[3,17,80,3,80,17],
                               unserved_mw=[10,0,20,100,1,90]))
    weights = report_weights(draws,{'sampling_method':'importance'})
    summary = outage_distribution(traces,draws.index,weights)
    np.testing.assert_allclose(summary['mean'],[3.96,20.4])
    np.testing.assert_array_equal(summary.lower,[1,20])
    np.testing.assert_array_equal(summary.upper,[1,20])
    np.testing.assert_array_equal(summary.minimum,[0,10])
    np.testing.assert_array_equal(summary.maximum,[100,90])
    unweighted = outage_distribution(traces,draws.index,None)
    np.testing.assert_allclose(unweighted['mean'],[101/3,40])
    np.testing.assert_allclose(unweighted.upper,[90.1,83])


def check_combined(folder):
    make_grid(folder)
    # Use the Texas7k station threshold generator on the three-bus fixture.
    (folder/'load_interfaces.csv').touch()
    stations = pd.read_csv(folder/'stations.csv')
    flood = folder/'depth.csv'
    wind = folder/'circuit_probability.csv'
    depths = [(hour,station,depth) for hour in range(6)
              for station,depth in zip(stations.station_id,[0.,.48,.2+(.1 if hour<3 else .3)*2.8])]
    pd.DataFrame(depths,columns=['start_hour','station_id','depth_m']).to_csv(flood,index=False)
    lines = pd.read_csv(folder/'lines.csv')[['from_bus','to_bus','circuit']]
    pd.concat([lines.assign(start_hour=t,failure_probability=p) for t,p in [(0,[.1,0.]),(3,[.2,.1])]]).to_csv(wind,index=False)
    for method in ('random','lhs','control-variate','importance'):
        info = {}
        def case(draw):
            return read_case(folder,6,'combined',draw,flood,wind,fragility='linear',
                             assignment={'dispatch_minutes':180,'sampling':method,'sampling_info':info})
        grid,blocks,starts = case(None)
        ratios = np.asarray(info['likelihood_weights']).copy()
        station_on = np.asarray(blocks[-1][1])
        circuit_on = np.asarray(blocks[-1][2])
        np.testing.assert_allclose(info['control_expectation'],.1+.3+.2+.1)
        np.testing.assert_array_equal(info['control_values'],station_on.sum(1)+circuit_on.sum(1))
        if method == 'importance':
            # Independent defensive mixtures are applied separately to the two hazards.
            station_ratio = 2/(1+3.**station_on.sum(1)/((1+2*.1)*(1+2*.3)))
            circuit_ratio = 2/(1+3.**circuit_on.sum(1)/((1+2*.2)*(1+2*.1)))
            np.testing.assert_allclose(ratios,station_ratio*circuit_ratio)
        else:
            np.testing.assert_array_equal(ratios,np.ones(200))
        output = folder/(method+'.npz')
        rows,shed,_,_,traces = solve_run(grid,blocks,starts,'dc','highs',None,
                                         station_output=output,likelihood_ratios=ratios)
        weights = ratios/ratios.sum()
        with np.load(output) as archive:
            np.testing.assert_allclose(archive['likelihood_ratio'],ratios)
            np.testing.assert_allclose(archive['normalized_weight'],weights)
            for t in range(len(blocks)):
                values = archive[f'unserved_mw_{t:04d}']
                trace = traces.loc[traces.start_hour==3*t].set_index('draw').loc[archive['draw_ids']]
                np.testing.assert_allclose(values.sum(1),trace.unserved_mw)
                np.testing.assert_allclose(weights @ trace.unserved_mw,rows[t]['unserved_mw'])
                bus_order = grid[0].set_index('station').loc[archive['station_ids'],'bus'].to_numpy()-1
                np.testing.assert_allclose(weights @ values,shed[t][bus_order])
        if method=='control-variate':
            estimates,summary = control_variate_damage(traces,info)
            end = estimates.query("asset_group == 'total'").iloc[-1]
            np.testing.assert_allclose([end.coefficient,end.adjusted_mean,end.adjusted_standard_error],
                                       [1.,.7,0.],atol=1e-12)
            # Recompute the event estimator directly from the unadjusted trace and known covariance.
            counts = traces.assign(total=traces.flood_failed_stations+traces.wind_failed_lines)
            per_draw = counts.groupby('draw').total.mean().to_numpy()
            beta = np.mean(info['control_cov_stations']+info['control_cov_lines']) / summary['control_variance']
            adjusted = per_draw-beta*(info['control_values']-.7)
            estimate = summary['time_average_damaged_facilities']
            np.testing.assert_allclose(estimate['adjusted_mean'],adjusted.mean())
            np.testing.assert_allclose(estimate['adjusted_standard_error'],adjusted.std(ddof=1)/np.sqrt(len(adjusted)))
        _,one,_ = case(37)
        np.testing.assert_allclose(info['likelihood_weights'],ratios[36:37])
        for block,one_block in zip(blocks,one):
            for i in (1,2):
                np.testing.assert_array_equal(np.asarray(block[i])[36],np.asarray(one_block[i]))


if __name__ == '__main__':
    check_thresholds()
    check_report_statistics()
    with TemporaryDirectory() as temp:
        check_combined(Path(temp))
    print('Verified all four sampling designs, archive weights, replay and outage statistics.')
