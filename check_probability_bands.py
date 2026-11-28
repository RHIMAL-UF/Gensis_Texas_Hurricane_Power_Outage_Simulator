"""Verify failure-probability endpoints, including values immediately above and below them."""
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from hazard_assignment import assigned_wind
from probability_bands import BAND_LABELS
from run_report import failure_probability_counts


def group(name, probabilities):
    data = pd.DataFrame({'final_loss_probability':probabilities,'observed_draw_fraction':0.})
    return name,data,None


def check_support_aggregation(folder):
    lines = pd.DataFrame([[1,2,1]],columns=['from_bus','to_bus','circuit'])
    np.savez(folder/'wind_sampling.npz',branch_keys=lines.to_numpy(),branch_index=[0,0],
             lon_lat=[[-97.,30.],[-97.001,30.]],bearing_deg=[0.,0.])
    curves = pd.DataFrame({'WindSpeed':[15.,70.]})
    for angle in (0,30,45,60,90):
        curves[f'angle{angle:02d}'] = .25
    curves.to_csv(folder/'wind_fragility.csv',index=False)
    path = folder/'wind.csv'
    pd.DataFrame(dict(start_hour=[0.,1.,3.,5.9],longitude=-97.,latitude=30.,
                      gust_mps=[40.,40.,40.,75.])).to_csv(path,index=False)
    for minutes in (15,60,180):
        audit = {}
        towers = {}
        probabilities = assigned_wind(path,folder,lines,6,dict(start='2017-08-25',radius=1.,
                                      allow_outside=False,dispatch_minutes=minutes,audit=audit,tower_detail=towers))
        # Two distinct blocks at p=.25 give p=.4375 per support and p=.68359375 per circuit.
        # The last 75 m/s sample is eligible only under the three-hour block convention.
        np.testing.assert_allclose(probabilities[-1,0],1. if minutes==180 else 1-.75**4)
        counts = audit['wind']['support_failure_probability_counts']
        assert counts['(0.8, 1]' if minutes==180 else '(0.4, 0.6]']==2 and sum(counts.values())==2
        np.testing.assert_array_equal(towers['modeled_tower_id'],[1,2])
        np.testing.assert_allclose(towers['final_loss_probability'],1. if minutes==180 else .4375)
        np.testing.assert_allclose(towers['longitude'],[-97.,-97.001])
        np.testing.assert_array_equal(towers['to_bus'],[2,2])


def main():
    edges = np.array([.2,.4,.6,.8])
    probabilities = np.r_[0.,-0.,np.nextafter(0.,1.),np.nextafter(edges,0.),
                          edges,np.nextafter(edges,1.),np.nextafter(1.,0.),1.]
    groups = [group('Substations',probabilities),group('Wind circuits',[0.,1.,1.])]
    counts = failure_probability_counts(groups)
    assert counts.index.tolist()==['p = 0','(0, 0.2]','(0.2, 0.4]','(0.4, 0.6]','(0.6, 0.8]','(0.8, 1]']
    np.testing.assert_array_equal(counts['Substations'],[2,3,3,3,3,3])
    np.testing.assert_array_equal(counts['Wind circuits'],[1,0,0,0,0,2])
    supports = dict(zip(BAND_LABELS,[1,0,0,5,0,3]))
    audit = dict(support_failure_probability_counts=supports,sampled_positions=9)
    np.testing.assert_array_equal(failure_probability_counts(groups,audit)['Modeled towers'],list(supports.values()))
    with np.testing.assert_raises_regex(ValueError,'support inventory'):
        failure_probability_counts(groups,dict(audit,sampled_positions=10))
    assert counts['Substations'].sum()==len(probabilities)
    assert failure_probability_counts([group('Substations',[])]).values.sum()==0
    for invalid in [np.nan,np.inf,-np.inf,-.001,1.001]:
        with np.testing.assert_raises_regex(ValueError,'finite failure probabilities'):
            failure_probability_counts([group('Substations',[invalid])])
    with TemporaryDirectory() as example:
        check_support_aggregation(Path(example))
    print('Verified all five right-closed bands, exact zeros, distinct asset groups and invalid inputs.')


if __name__=='__main__':
    main()
