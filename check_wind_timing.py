"""Check source-time alignment, persistence and three-hour exposure on a small grid."""
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from hazard_assignment import assigned_wind, wind_fragility_curves
from simulation_inputs import read_case, wind_probabilities, wind_realizations


def check(folder):
    lines = pd.DataFrame([dict(from_bus=1,to_bus=2,circuit=1,x_pu=.1,limit_mw=100.)])
    keys = ['from_bus','to_bus','circuit']
    lines.to_csv(folder/'lines.csv',index=False)
    pd.DataFrame(dict(bus=[1,2],station=['A','B'],base_mw=[0.,30.])).to_csv(folder/'buses.csv',index=False)
    pd.DataFrame([dict(bus=1,status='Closed',min_mw=0.,max_mw=100.,initial_mw=30.,ramp_mw_h=100.,
        min_up_h=0,min_down_h=0,start_cost=0.,stop_cost=0.,fixed_cost_h=0.,
        price1=1.,price2=1.,price3=1.,price4=1.)]).to_csv(folder/'generators.csv',index=False)
    pd.DataFrame(dict(start_hour=[0,3,6],load_factor=1.)).to_csv(folder/'demand.csv',index=False)
    xy = [-95.,30.]
    np.savez(folder/'wind_sampling.npz',branch_keys=lines[keys],lon_lat=[xy],branch_index=[0],bearing_deg=[0.])
    curve_path = folder/'wind_fragility.csv'
    copyfile(Path(__file__).with_name('texas7k_data')/'wind_fragility.csv',curve_path)
    speed,curve = wind_fragility_curves(curve_path)
    low,high = (float(curve[speed==v,0][0]) for v in (45.,50.))
    assert 0<low<high<1
    raw = folder/'gusts.csv'
    # The first two observations arrive between the same 15-minute boundaries.
    # The last arrives after the last dispatch start.
    times = [1.09,1.12,2.,2.8,3.,8.95]
    pd.DataFrame(dict(start_hour=times,longitude=xy[0],latitude=xy[1],wind_from_deg=0.,
                      gust_mps=[45.,50.,50.,45.,45.,75.])).to_csv(raw,index=False)
    prepared = folder/'probabilities.csv'
    pd.DataFrame(dict(start_hour=times,from_bus=1,to_bus=2,circuit=1,
                      failure_probability=[.2,.8,.3,.5,.85,1.])).to_csv(prepared,index=False)
    for minutes in (15,60,180):
        starts = np.arange(0,9*60,minutes)/60
        audit = {}
        options = dict(start='2017-08-25',radius=1.,allow_outside=False,dispatch_minutes=minutes,audit=audit)
        assigned = assigned_wind(raw,folder,lines,9,options)
        after_two_blocks = 1-(1-high)*(1-low)
        expected = (np.array([high,after_two_blocks,1.]) if minutes==180 else
                    np.select([starts>=3,starts>=1.12],[after_two_blocks,high],default=0.))
        np.testing.assert_allclose(assigned[:,0],expected)
        bins = audit['wind']['support_failure_probability_counts']
        assert sum(bins.values())==1
        # A single support on this circuit has the same cumulative probability as the circuit.
        edges = [0.,.2,.4,.6,.8,1.]
        p = expected[-1]
        expected_band = 'p = 0' if p==0 else next(f'({a:g}, {b:g}]' for a,b in zip(edges,edges[1:]) if a<p<=b)
        assert bins[expected_band]==1
        assert audit['wind']['last_input_hour']==8.95
        assert audit['wind']['snapshots_after_last_dispatch_start']==1
        for path in (raw,prepared):
            probabilities = (assigned if path==raw else
                             wind_probabilities(path,lines,9,audit,dispatch_minutes=minutes))
            if path==prepared:
                np.testing.assert_allclose(probabilities[:,0],np.select(
                    [starts>=3,starts>=1.12],[.85,.8],default=0.))
            for draw,rule in [(None,'sampled'),(37,'sampled'),(None,'threshold-0.5')]:
                options['wind_rule'] = rule
                detail = options['wind_detail'] = {}
                _,blocks,_ = read_case(folder,9,'wind',draw,wind_path=path,assignment=options)
                masks = np.stack([np.asarray(wind) for _,_,wind in blocks])
                expected_masks = (probabilities>=.5 if rule=='threshold-0.5' else
                                  wind_realizations(probabilities,lines,draw))
                np.testing.assert_array_equal(masks,expected_masks)
                np.testing.assert_array_equal(detail['final_loss_probability'],probabilities[-1])
                np.testing.assert_array_equal(detail['observed_draw_fraction'],
                                              np.atleast_2d(expected_masks[-1]).mean(axis=0))
                assert all(wind.onset is blocks[0][2].onset for _,_,wind in blocks)


if __name__=='__main__':
    with TemporaryDirectory() as temporary:
        check(Path(temporary))
    print('Verified native and prepared wind timing at 15, 60 and 180 minutes.')
