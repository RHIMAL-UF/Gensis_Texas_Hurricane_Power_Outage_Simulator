"""Check flood observation timing and direct, timestamped GeoTIFF inputs."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from hazard_assignment import WIND, assigned_flood, native_frames
from simulation_inputs import read_case


START = pd.Timestamp('2017-08-25T00:00:00Z')
STATIONS = ['early','late','dry']
LONGITUDES = [-95.001,-95.,-94.999]
MINUTES = [0,37,60,120,180,240,300,358]
DEPTH_M = 10 * .3048


def sample_values(minute):
    return [DEPTH_M if minute==37 else 0., DEPTH_M if minute==358 else 0., 0.]


def make_grid(folder):
    pd.DataFrame(dict(station_id=STATIONS,prewindow_m=0.,target_m=0.)).to_csv(folder/'stations.csv',index=False)
    pd.DataFrame(dict(station_id=STATIONS,longitude=LONGITUDES,latitude=30.)).to_csv(
        folder/'station_locations.csv',index=False)
    pd.DataFrame(dict(bus=[1,2,3],base_mw=[0.,1.,1.],station=STATIONS)).to_csv(folder/'buses.csv',index=False)
    pd.DataFrame(dict(from_bus=[1,2],to_bus=[2,3],circuit=1,x_pu=.1,limit_mw=20.)).to_csv(folder/'lines.csv',index=False)
    pd.DataFrame([dict(bus=1,min_mw=0.,max_mw=20.,ramp_mw_h=20.,initial_mw=2.,status='Closed',
                       min_up_h=0,min_down_h=0,start_cost=0.,stop_cost=0.,fixed_cost_h=0.,
                       price1=1.,price2=1.,price3=1.,price4=1.)]).to_csv(folder/'generators.csv',index=False)
    pd.DataFrame(dict(start_hour=[0,3],load_factor=1.)).to_csv(folder/'demand.csv',index=False)
    pd.DataFrame(np.full((200,3),.5),columns=STATIONS).to_csv(folder/'station_threshold_draws.csv',index=False)


def check_timing(folder,path,prepared=False):
    for minutes in (15,60,180):
        audit = {}
        _,blocks,starts,depth = read_case(folder,6,'flood',37,path,start_utc=START.isoformat(),
                                         fragility='linear',include_depths=True,
                                         assignment=dict(dispatch_minutes=minutes,audit=audit))
        first = ((starts-START)/pd.Timedelta(minutes=1)).to_numpy()
        early = first >= (0 if prepared else 37)
        late = first >= (300 if prepared else 358)
        masks = np.stack([np.asarray(station_mask) for _,station_mask,_ in blocks])
        expected = np.column_stack((early,late,np.zeros_like(early)))
        np.testing.assert_array_equal(masks,expected)
        np.testing.assert_allclose(depth.iloc[0], [DEPTH_M,0.,0.])
        np.testing.assert_allclose(depth.iloc[-1],[0.,DEPTH_M,0.])
        np.testing.assert_allclose(depth.attrs['final_probability'],[1.,1.,0.])
        np.testing.assert_allclose(depth.attrs['empirical_probability'],[1.,1.,0.])
        np.testing.assert_allclose(depth.attrs['last_dispatch_probability'],expected[-1])
        np.testing.assert_allclose(depth.attrs['last_dispatch_draw_fraction'],expected[-1])
        if not prepared:
            assert audit['flood']['snapshots']==len(MINUTES)
            assert audit['flood']['sampled_stations']==len(STATIONS)


def check_tables(folder):
    rows = [(minute/60,longitude,30.,depth) for minute in MINUTES
            for longitude,depth in zip(LONGITUDES,sample_values(minute))]
    path = folder/'points.csv'
    pd.DataFrame(rows,columns=['start_hour','longitude','latitude','depth_m']).to_csv(path,index=False)
    check_timing(folder,path)
    path = folder/'prepared.csv'
    values = np.zeros((6,len(STATIONS)))
    values[0,0]=values[-1,1]=DEPTH_M
    rows = [(hour,station,d) for hour,depth in enumerate(values) for station,d in zip(STATIONS,depth)]
    pd.DataFrame(rows,columns=['start_hour','station_id','depth_m']).to_csv(path,index=False)
    check_timing(folder,path,prepared=True)


def check_tagged_rasters(folder):
    import rasterio
    from rasterio.transform import from_origin
    from rasterio.warp import transform
    from hazard_maps import build_hazard_map, map_name

    x,y = transform('EPSG:4326','EPSG:3857',[-95.],[30.])
    grid = dict(driver='GTiff',width=3,height=2,count=1,dtype='int16',nodata=-9999,
                crs='EPSG:3857',transform=from_origin(x[0]-150,y[0]+50,100,100))
    path = folder/'forecast.tif'
    # Out-of-order bands include an intense pre-window and end-boundary field.
    times = [360,*reversed(MINUTES),-60]
    with rasterio.open(path,'w',**dict(grid,count=len(times))) as ds:
        ds.update_tags(field='depth_ft',units='ft')
        ds.scales = [.5]*len(times)
        for band,minute in enumerate(times,1):
            stamp = (START + pd.Timedelta(minutes=minute)).tz_convert('US/Central').isoformat()
            ds.update_tags(band,time_utc=stamp)
            value = np.rint(np.array(sample_values(minute))/.3048/.5).astype('int16')
            ds.write(np.tile(value if minute in MINUTES else [500]*3,(2,1)),band)
    check_timing(folder,path)
    for start,hours,expected,count in [(START,6,[DEPTH_M,DEPTH_M,0.],8),
                                       (START+pd.Timedelta(hours=3),3,[0.,DEPTH_M,0.],4)]:
        build_hazard_map(path,'flood',dict(start_utc=start.isoformat(),hours=hours),folder)
        with np.load(folder/map_name('flood')) as result:
            metadata, = json.loads(result['metadata'].item())
            assert metadata['snapshots']==count and metadata['crs']=='EPSG:3857'
            assert metadata['field']=='depth_m'
            np.testing.assert_allclose(result['peak0'],np.tile(expected,(2,1)))

    path = folder/'one_band.tif'
    with rasterio.open(path,'w',**grid) as ds:
        ds.write(np.array([[0,2,-9999]]*2,dtype='int16'),1)
        ds.update_tags(field='depth_m',units='m',temporal_statistic='hourly_end_snapshot')
        ds.set_band_description(1,(START+pd.Timedelta(hours=1)).isoformat())
    audit = {}
    opts = dict(start=START.isoformat(),allow_outside=True,radius=1.,audit=audit)
    with np.testing.assert_raises_regex(ValueError,'Missing/NoData'):
        assigned_flood(path,folder,STATIONS,1,opts)
    with rasterio.open(path,'r+') as ds:
        ds.update_tags(mask_meaning='outside_coverage')
    with np.testing.assert_raises_regex(ValueError,'outside coverage'):
        assigned_flood(path,folder,STATIONS,1,dict(opts,allow_outside=False))
    np.testing.assert_array_equal(assigned_flood(path,folder,STATIONS,1,opts),[[0.,2.,0.]])
    assert audit['flood']['first_effective_hour']==0 and audit['flood']['max_outside_coverage']==1
    with rasterio.open(path,'r+') as ds:
        ds.set_band_description(1,'2017-08-25T01:00:00')
    with np.testing.assert_raises_regex(ValueError,'UTC offset'):
        assigned_flood(path,folder,STATIONS,1,opts)

    path = folder/'gusts.tif'
    with rasterio.open(path,'w',**dict(grid,count=2)) as ds:
        ds.update_tags(field='gust_mph',units='mph')
        for band in (1,2):
            ds.write(np.full((2,3),100*band,dtype='int16'),band)
            ds.update_tags(band,time_utc=(START+pd.Timedelta(hours=band-1)).isoformat())
    targets = np.column_stack([LONGITUDES,[30.]*3])
    frames = list(native_frames(path,targets,WIND,START.isoformat(),2,1.))
    np.testing.assert_allclose([f[2][0] for f in frames],[44.704,89.408])
    build_hazard_map(path,'wind',dict(start_utc=START.isoformat(),hours=1),folder)
    with np.load(folder/map_name('wind')) as result:
        assert json.loads(result['metadata'].item())[0]['field']=='gust_mps'
        np.testing.assert_allclose(result['peak0'],44.704)
    with rasterio.open(path,'r+') as ds:
        ds.update_tags(2,time_utc=START.isoformat())
    with np.testing.assert_raises_regex(ValueError,'duplicate effective timestamps'):
        list(native_frames(path,targets,WIND,START.isoformat(),2,1.))
    with rasterio.open(path,'r+') as ds:
        ds.update_tags(1,units='m/s')
    with np.testing.assert_raises_regex(ValueError,'units consistent'):
        list(native_frames(path,targets,WIND,START.isoformat(),2,1.))


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--maps',action='store_true',help='Include projected GeoTIFF tests using requirements-maps.txt.')
    args = parser.parse_args()
    with TemporaryDirectory() as temporary:
        folder = Path(temporary)
        make_grid(folder)
        check_tables(folder)
        if args.maps:
            check_tagged_rasters(folder)
    print('Verified flood timing for native observations and prepared hourly inputs at 15, 60 and 180 minutes.')
