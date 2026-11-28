"""Verify synthetic locations, corridor selections, and raw-wind routing."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from hazard_assignment import FLOOD, WIND, assigned_flood, assigned_wind, netcdf_frames, xyz


def check_netcdf():
    """Exercise decoded geographic coordinates, validity time and physical units."""
    import xarray as xr
    start = '2017-08-25T00:00:00Z'
    origin = np.datetime64('2017-08-24T18:00:00','ns')
    leads = np.array([6,7],dtype='timedelta64[h]').astype('timedelta64[ns]')
    targets = np.array([[-96.,30.],[-95.,29.]])
    grid = np.array([[[100.,200.],[300.,400.]], [[500.,600.],[700.,800.]]])
    coords = dict(
        col_lon=('col',[264.,265.],dict(standard_name='longitude',units='degrees_east')),
        row_lat=('row',[30.,29.],dict(standard_name='latitude',units='degrees_north')),
        time=([],origin,dict(standard_name='forecast_reference_time')),
        lead=('lead',leads,dict(standard_name='forecast_period')))
    with TemporaryDirectory() as temporary:
        folder = Path(temporary)
        path = folder/'forecast.nc'
        depth = xr.Dataset({'inundation':(('lead','row','col'),grid,
                                        dict(standard_name='flood_water_thickness',units='cm'))},coords=coords)
        depth.to_netcdf(path)
        stations = pd.Index(['s1','s2'])
        pd.DataFrame(dict(station_id=stations,longitude=targets[:,0],latitude=targets[:,1])).to_csv(
            folder/'station_locations.csv',index=False)
        options = dict(start=start,radius=2.,allow_outside=False)
        np.testing.assert_array_equal(assigned_flood(path,folder,stations,2,options),[[1.,4.],[5.,8.]])
        frames = list(netcdf_frames(path,None,FLOOD,start,2,2.,None,None))
        np.testing.assert_array_equal([f[0] for f in frames],[0.,1.])
        np.testing.assert_array_equal(np.stack([f[2] for f in frames]),grid*.01)

        # A curvilinear forecast uses a valid_time auxiliary coordinate on the lead axis.
        wind_coords = {k:v for k,v in coords.items() if k not in ('col_lon','row_lat')}
        wind_coords.update(valid_time=('lead',origin + leads),
                           glon=(('row','col'),np.deg2rad([[264.,265.1],[263.9,265.]]),
                                 dict(standard_name='longitude',units='radians')),
                           glat=(('row','col'),np.deg2rad([[30.,30.1],[29.1,29.]]),
                                 dict(standard_name='latitude',units='radians')))
        dims = ('level','lead','row','col')
        wind = xr.Dataset({'peak':(dims,grid[None],dict(standard_name='wind_speed_of_gust',units='knots')),
                           'angle':(dims,np.full_like(grid[None],90.),dict(standard_name='wind_from_direction',units='degree'))},
                          coords=wind_coords)
        wind.to_netcdf(path)
        frames = list(netcdf_frames(path,targets,WIND,start,2,2.,None,None))
        np.testing.assert_array_equal([f[0] for f in frames],[0.,1.])
        for k,(_,key,speed,angle,outside) in enumerate(frames):
            assert key=='gust_mps'
            np.testing.assert_allclose(speed,grid[k,[0,1],[0,1]]*1852/3600)
            np.testing.assert_array_equal(angle,[90.,90.])
            assert not outside.any()

        wind['peak'].attrs['standard_name']='wind_speed'
        wind.to_netcdf(path)
        with np.testing.assert_raises_regex(ValueError, 'gust field'):
            list(netcdf_frames(path,targets,WIND,start,2,2.,'peak',None))
        assert next(netcdf_frames(path,None,WIND,start,2,2.,'peak',None))[1] == 'wind_speed_mps'

        # The storm product contains both quantities. The source-field report
        # must map the same selected quantity as the tower calculation.
        from hazard_maps import build_hazard_map, map_name
        wind = wind.rename(peak='sustained')
        wind['sustained'].attrs['cell_methods']='time: mean'
        wind['gust_mps'] = (dims, np.full_like(grid[None],65.), dict(units='m/s'))
        wind = wind.assign_coords(height=([],10.,dict(standard_name='height',units='m')))
        wind.to_netcdf(path)
        metadata = {}
        frames = list(netcdf_frames(path,targets,WIND,start,2,2.,None,None,
                                    wind_intensity='mean-10m',wind_metadata=metadata))
        assert metadata['input_variable']=='sustained' and metadata['height_basis'].startswith('verified')
        assert frames[0][1]=='mean_wind_10m_mps'
        np.testing.assert_allclose(frames[0][2],grid[0,[0,1],[0,1]]*1852/3600)
        summary=dict(start_utc=start,hours=2,hazard_inputs={'assignment':{'wind':{'wind_intensity':'mean-10m'}}})
        for companion,field,expected in [(False,'mean_wind_10m_mps',grid.max(axis=0)*1852/3600),
                                         (True,'gust_mps',np.full_like(grid[0],65.))]:
            build_hazard_map(path,'wind',summary,folder,companion=companion)
            with np.load(folder/map_name('wind')) as archive:
                assert json.loads(str(archive['metadata']))[0]['field']==field
                np.testing.assert_allclose(archive['peak0'],expected)
        with np.testing.assert_raises_regex(ValueError,'conflicts'):
            list(netcdf_frames(path,targets,WIND,start,2,2.,'gust_mps',None,wind_intensity='mean-10m'))
        wind = wind.assign_coords(height=([],100.,dict(standard_name='height',units='m')))
        wind.to_netcdf(path)
        with np.testing.assert_raises_regex(ValueError,'10 m above ground'):
            list(netcdf_frames(path,targets,WIND,start,2,2.,None,None,wind_intensity='mean-10m'))
        wind = wind.drop_vars('height')
        wind.to_netcdf(path)
        list(netcdf_frames(path,targets,WIND,start,2,2.,None,None,wind_intensity='mean-10m',wind_metadata=metadata))
        assert metadata['height_basis']=='user-confirmed from product'
        wind['sustained'].attrs['cell_methods']='time: maximum'
        wind.to_netcdf(path)
        with np.testing.assert_raises_regex(ValueError,'time statistic'):
            list(netcdf_frames(path,targets,WIND,start,2,2.,None,None,wind_intensity='mean-10m'))
        depth['inundation'].attrs['standard_name']='lwe_thickness_of_precipitation_amount'
        depth.to_netcdf(path)
        with np.testing.assert_raises_regex(ValueError, 'inundation depth'):
            list(netcdf_frames(path,targets,FLOOD,start,2,2.,'inundation',None))
    print('Verified NetCDF cell assignments, forecast validity, gust direction, units and native map values.')


def check_geometry(root):
    data = root/'data'
    locations = pd.read_csv(root/'geography/synthetic_bus_locations.csv').set_index('bus',verify_integrity=True)
    buses = pd.read_csv(data/'buses.csv')
    assert set(locations.index)==set(buses.bus)
    stations = pd.read_csv(data/'station_locations.csv').set_index('station_id',verify_integrity=True)
    checked = buses[buses.station.isin(stations.index)]
    def unit_points(table):
        return xyz(table[['longitude','latitude']].to_numpy())
    def check_match(a,b):
        distances_m = np.linalg.norm(a-b,axis=1)*6371000
        assert distances_m.max()<.001, 'An asset position differs from its synthetic bus by more than 1 mm.'
    check_match(unit_points(stations.loc[checked.station]),unit_points(locations.loc[checked.bus]))

    routes = json.loads((root/'geography/synthetic_transmission_routes.geojson').read_text())['features']
    lines = pd.read_csv(data/'lines.csv')
    keys = ['from_bus','to_bus','circuit']
    lookup = {tuple(k):i for i,k in enumerate(lines[keys].to_numpy())}
    inventory = pd.read_csv(data/'wind_route_inventory.csv').set_index(keys,verify_integrity=True)
    with np.load(data/'wind_sampling.npz') as geometry:
        assert np.array_equal(geometry['branch_keys'],lines[keys])
        points,branches,bearings = geometry['lon_lat'],geometry['branch_index'],geometry['bearing_deg']
    counts = np.bincount(branches,minlength=len(lines))
    route_keys = set()
    probe = None
    for feature in routes:
        props = feature['properties']
        key = tuple(props[k] for k in keys)
        route_keys.add(key)
        circuit = lookup[key]
        ends = np.array(feature['geometry']['coordinates'])[[0,-1]]
        check_match(xyz(ends),unit_points(locations.loc[list(key[:2])]))
        record = inventory.loc[key]
        assert counts[circuit]==record.sample_count
        assert bool(counts[circuit]) == props['represented_in_wind_model'], (
            f'Tower coverage disagrees with the historical wind inventory for {key}.')
        assert (record.wind_geometry!='omitted') == props['represented_in_wind_model']
        assert props['assessment_uses_candidate']==(record.wind_geometry=='corrected corridor')
        if props['assessment_uses_candidate'] and probe is None:
            # Place a localized test gust far enough from the endpoint chord to
            # distinguish corridor sampling from a straight-line implementation.
            xy = points[branches==circuit]
            km_per_degree = 111*np.array([np.cos(np.deg2rad(ends[0,1])),1.])
            vector = (ends[1]-ends[0])*km_per_degree
            offsets = (xy-ends[0])*km_per_degree
            fraction = np.clip(offsets@vector/(vector@vector),0,1)
            distance = np.linalg.norm(offsets-fraction[:,None]*vector,axis=1)
            if distance.max()>2:
                tower = np.flatnonzero(branches==circuit)[distance.argmax()]
                probe = circuit,points[tower],bearings[tower]
    assert len(routes)==len(route_keys)==len(inventory) and route_keys==set(inventory.index)
    assert probe is not None
    circuit,(lon,lat),bearing = probe
    with TemporaryDirectory() as temporary:
        path = Path(temporary)/'gust.csv'
        def probability(gust, angle):
            pd.DataFrame([dict(start_hour=0,longitude=lon,latitude=lat,gust_mps=gust,
                               wind_from_deg=(bearing + angle) % 360)]).to_csv(path,index=False)
            return assigned_wind(path,data,lines,3,dict(start='2017-08-25',radius=.015,allow_outside=True))
        strong = probability(75, 0)
        assert strong[0,circuit] == 1 and not strong.all()
        along, across = probability(25, 0), probability(25, 90)
        assert along[0,circuit] < across[0,circuit] < 1
    print(f'Verified {len(locations)} buses, {len(stations)} station locations, {len(routes)} route pairs, '
          f'{len(points)} modeled wind samples and an off-chord gust assignment.')


def check_texas7k(root):
    data = root/'texas7k_data'
    buses = pd.read_csv(data/'buses.csv')
    stations = pd.read_csv(data/'station_locations.csv').set_index('station_id',verify_integrity=True)
    interfaces = pd.read_csv(data/'load_interfaces.csv')
    native = json.loads((data/'case_summary.json').read_text())
    lines = pd.read_csv(data/'lines.csv')
    assert len(stations)==native['stations'] and len(buses)==native['buses']
    assert buses.station.isin(stations.index).all() and len(interfaces)==native['load_records']
    assert not interfaces.duplicated(['BusNum','LoadID']).any()
    load = interfaces.groupby('BusNum').LoadSMW.sum().reindex(buses.bus,fill_value=0)
    np.testing.assert_allclose(load,buses.base_mw,atol=.00001)
    key = ['from_bus','to_bus','circuit']
    inventory = pd.read_csv(data/'wind_route_inventory.csv')
    with np.load(data/'wind_sampling.npz') as geometry:
        np.testing.assert_array_equal(lines[key],geometry['branch_keys'])
        counts = np.bincount(geometry['branch_index'],minlength=len(lines))
        np.testing.assert_array_equal(counts,inventory.sample_count)
        assert not np.any(counts[lines.device.eq('Transformer')])
        samples = geometry['lon_lat']
        assert np.isfinite(samples).all()
        bearings = geometry['bearing_deg']
        assert np.all((bearings >= 0) & (bearings < 180))
    features = json.loads((data/'transmission_routes.geojson').read_text())['features']
    lookup = {tuple(k): i for i, k in enumerate(lines[key].to_numpy())}
    site_by_bus = stations.loc[buses.station, ['longitude','latitude']].set_axis(buses.bus)
    span = np.r_[0, np.cumsum(counts)]
    seen = set()
    probe = None
    for feature in features:
        props = feature['properties']
        identity = tuple(props[k] for k in key)
        assert identity not in seen
        seen.add(identity)
        i = lookup[identity]
        coords = np.atleast_2d(feature['geometry']['coordinates'])
        ends = coords[[0,-1]]
        np.testing.assert_array_equal(ends, site_by_bus.loc[list(identity[:2])])
        if props['mapped']:
            assert props['candidate_mapped_fraction'] >= .8 and props['candidate_detour_ratio'] <= 3.
            if probe is None and counts[i] > 0:
                pts = samples[span[i]:span[i+1]]
                scale = np.array([111*np.cos(np.deg2rad(ends[0,1])), 111.])
                vector = (ends[1]-ends[0])*scale
                delta = (pts-ends[0])*scale
                t = np.clip(delta@vector/(vector@vector),0,1)
                off_chord_km = np.linalg.norm(delta-t[:,None]*vector,axis=1)
                if off_chord_km.max() > 2:
                    probe = i, pts[off_chord_km.argmax()]
        elif feature['geometry']['type']=='Point':
            assert counts[i] == 0 and props['selected_km'] == 0.
        else:
            np.testing.assert_array_equal(coords, ends)
    assert seen == set(map(tuple, lines.loc[lines.device.eq('Line'),key].values))
    assert probe is not None, 'Expected wind samples on a bent Texas7k corridor'
    circuit, xy = probe
    with TemporaryDirectory() as temporary:
        path = Path(temporary)/'gust.csv'
        pd.DataFrame([dict(start_hour=0,longitude=xy[0],latitude=xy[1],gust_mps=75)]).to_csv(path,index=False)
        probability = assigned_wind(path,data,lines,3,dict(start='2017-08-25',radius=.015,allow_outside=True))
        assert probability[0,circuit]==1 and not probability.all()
    print(f"Verified Texas7k station coordinates, {len(interfaces):,} load connections and {sum(counts):,} synthetic wind supports.")


if __name__=='__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--netcdf', action='store_true', help='Also exercise NetCDF fields (requires requirements-maps.txt).')
    args = parser.parse_args()
    root = Path(__file__).resolve().parent
    check_texas7k(root)
    check_geometry(root)
    if args.netcdf:
        check_netcdf()
