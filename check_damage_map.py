"""Check older station tables and the geometries used to map assessed circuits."""
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from statewide_damage_map import CIRCUIT_KEYS, circuit_shapes, station_points
from statewide_hazard_overlay import display_routes


def check_routes():
    a,b,c,d = [-98,30],[-97,30],[-97.5,30.4],[-96,31]
    def feature(i,coords,kind='LineString',mapped=False):
        return dict(geometry=dict(type=kind,coordinates=coords),
                    properties=dict(from_bus=i,to_bus=i+1,circuit=1,mapped=mapped))
    features = [feature(1,[a,c,b],mapped=True),feature(2,[b,a]),feature(3,[b,d]),feature(4,d,'Point')]
    circuits = pd.DataFrame([(i,i+1,1) for i in (3,1,4,2)],columns=CIRCUIT_KEYS)
    shapes = circuit_shapes(circuits,features,display_routes(features))
    for geometry,expected in zip(shapes,[[b,d],[a,c,b],[d],[a]]):
        np.testing.assert_array_equal(geometry,expected)
    with np.testing.assert_raises_regex(ValueError,'No Texas7k route'):
        circuit_shapes(circuits.iloc[:1],features[:1],display_routes(features[:1]))


def check_stations():
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        locations = pd.DataFrame(dict(station_id=['A','B'],longitude=[-98.,-97.],latitude=[30.,31.]))
        locations.to_csv(folder/'station_locations.csv',index=False)
        archived = pd.DataFrame(dict(station_id=['B','A'],final_loss_probability=[.4,0.])).set_index('station_id')
        np.testing.assert_array_equal(station_points(archived,folder),[[-97.,31.],[-98.,30.]])
        saved = archived.assign(longitude=[-96.5,-98.],latitude=[31.1,30.])
        np.testing.assert_array_equal(station_points(saved,folder),[[-96.5,31.1],[-98.,30.]])


if __name__=='__main__':
    check_routes()
    check_stations()
    print('Verified station ID alignment, corrected routes, shared terminals and co-located circuits.')
