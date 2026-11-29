"""Keep the native-cell peak hazard over the reported simulation window."""
import hashlib
import json
import shutil
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

from hazard_assignment import WIND, FLOOD, elapsed, field_name, is_prepared, netcdf_frames

ROOT = Path(__file__).resolve().parent
CITIES = {'Houston':(-95.37,29.76), 'Katy':(-95.82,29.79), 'Baytown':(-94.98,29.74),
          'The Woodlands':(-95.49,30.16), 'Galveston':(-94.80,29.30),
          'Austin':(-97.74,30.27), 'San Antonio':(-98.49,29.42), 'Corpus Christi':(-97.40,27.80)}
FIELDS = {'depth_m':('Flood depth','m'), 'water_surface_navd88_m':('Water-surface elevation (NAVD88)','m'),
          'gust_mps':('Wind gust','m/s'), 'wind_speed_mps':('Wind speed','m/s'),
          'mean_wind_10m_mps':('Mean wind speed at 10 m','m/s')}

# Fixed WGS84 display extent, including the Panhandle, El Paso and the Gulf Coast.
TEXAS_EXTENT = (-106.95, -93.2, 25.55, 36.8)  # west, east, south, north


def texas_raster_peak(peak, meta):
    """Reproject native peaks for display only, preserving narrow high-intensity cells."""
    from rasterio.transform import Affine, from_bounds
    from rasterio.warp import reproject, Resampling
    west,east,south,north = TEXAS_EXTENT
    height,width = 1125,1375
    result = np.full((height,width),np.nan,dtype='float32')
    reproject(np.asarray(peak,dtype='float32'),result,src_transform=Affine(*meta['affine']),
              src_crs=meta['crs'],src_nodata=np.nan,dst_crs='EPSG:4326',dst_nodata=np.nan,
              dst_transform=from_bounds(west,south,east,north,width,height),resampling=Resampling.max)
    return result


def cell_edges(centres):
    """Use adjacent centre midpoints and extrapolate the outer half-cell on each grid axis."""
    edges=np.asarray(centres,dtype=float)
    for axis in range(edges.ndim):
        a=np.moveaxis(edges,axis,0)
        if len(a)<2:
            raise ValueError('Cell boundaries require at least two centres on each spatial axis.')
        edges=np.moveaxis(np.concatenate([a[:1]-(a[1:2]-a[:1])/2,
                          (a[:-1]+a[1:])/2,a[-1:]+(a[-1:]-a[-2:-1])/2]),0,axis)
    return edges


def map_name(hazard):
    return f'{hazard.capitalize()} hazard map.npz'


def reuse_prepared_flood_map(source, start, hours, stage):
    """Reuse a native flood grid paired with this station table and reporting window."""
    stamp = pd.to_datetime(start, utc=True).strftime('%Y%m%dT%H%M%SZ')
    archive = source.parent/(source.stem+'.maps')/f'{stamp}_{hours}h.npz'
    if not archive.is_file():
        return
    digest = hashlib.sha256()
    with source.open('rb') as stream:
        for part in iter(lambda: stream.read(1024*1024), b''):
            digest.update(part)
    with np.load(archive, allow_pickle=False) as saved:
        if str(saved['station_input_sha256']) != digest.hexdigest():
            warnings.warn(f'{archive.name} was prepared for different station input data. '
                          'Supply a matching --flood-grid to include the full flood map.', stacklevel=2)
            return
        grids = json.loads(str(saved['metadata']))
        if not grids or any(grid['field'] != 'depth_m' or grid['hours'] != hours or
                            pd.to_datetime(grid['start_utc'], utc=True) != pd.to_datetime(start, utc=True)
                            for grid in grids):
            raise ValueError(f'{archive.name} does not match the requested flood field and study window.')
    shutil.copyfile(archive, stage/map_name('flood'))


def hazard_classes(field, values):
    """Right-closed intensity classes, shared by statewide and source-footprint maps."""
    if field=='water_surface_navd88_m':
        lower,upper = (float(values.min()),float(values.max())) if len(values) else (0.,1.)
        cuts=np.linspace(lower,max(upper,lower+1),7)[1:-1]
        labels=[f'≤{cuts[0]:.2f}',*[f'>{a:.2f}–{b:.2f}' for a,b in zip(cuts,cuts[1:])],f'>{cuts[-1]:.2f}']
        palette=['#e5f3e7','#b5e3d9','#76c9c4','#35a7ae','#16768e','#21446a']
    else:
        cuts=[0,.05,.15,.30,1,2] if field=='depth_m' else [0,10,20,30,40,50]
        labels=['Zero',*[f'>{a:g}–{b:g}' for a,b in zip(cuts,cuts[1:])],f'>{cuts[-1]:g}']
        palette=['#fbfaf3','#d8eeeb','#9ddbd8','#55b7bc','#228999','#185f82','#382c65']
    return cuts,labels,palette


def geographic_context(crs):
    """Store native map coordinates so report rebuilds only need the base installation."""
    def project(points):
        xy = np.asarray(points)
        if crs == 'EPSG:4326':
            return xy
        from rasterio.warp import transform
        return np.column_stack(transform('EPSG:4326',crs,xy[:,0],xy[:,1]))
    features=json.loads((ROOT/'geography/hazard_map_states.geojson').read_text())['features']
    outlines=[]
    for feature in features:
        geom=feature['geometry']
        polygons=geom['coordinates'] if geom['type']=='MultiPolygon' else [geom['coordinates']]
        for polygon in polygons:
            outlines.extend([project(polygon[0]), [[np.nan,np.nan]]])
    return np.concatenate(outlines), project(list(CITIES.values()))


def raster_space(ds):
    a=ds.transform
    return dict(kind='raster',affine=[a.a,a.b,a.c,a.d,a.e,a.f],crs=ds.crs.to_string(),
                axis_unit='degrees' if ds.crs.is_geographic else ds.crs.linear_units)


def raster_values(path):
    from hazard_geotiff import open_raster, read_band
    with open_raster(path) as ds:
        if ds.count!=1 or ds.crs is None:
            raise ValueError(f'{path} needs one georeferenced band.')
        return read_band(ds,1),raster_space(ds),ds.tags()


def point_peak(table,choices):
    key=field_name(table,choices)
    values=table[key].to_numpy(dtype=float)*choices[key]
    if key.startswith('stage_'):
        values+=table['gauge_zero_navd88_m'].to_numpy(dtype=float)
    field=('gust_mps' if choices is WIND else 'depth_m' if key.startswith('depth_') else 'water_surface_navd88_m')
    by_location=table.assign(value=values).groupby(['latitude','longitude']).value.max()
    y,x=(by_location.index.get_level_values(k).unique().sort_values() for k in ['latitude','longitude'])
    if min(len(y),len(x))>1 and len(x)*len(y)==len(by_location):
        matrix=by_location.unstack().reindex(index=y,columns=x).to_numpy()
        return matrix,field,dict(kind='mesh',crs='EPSG:4326'),x.to_numpy(),y.to_numpy()
    return (by_location.to_numpy(),field,dict(kind='points',crs='EPSG:4326'),
            by_location.index.get_level_values('longitude').to_numpy(),
            by_location.index.get_level_values('latitude').to_numpy())


def build_hazard_map(path,hazard,summary,stage,variable=None,*,companion=False,texas_overlay=False):
    """Aggregate every finite cell, grouping differing raster geometries without resampling."""
    path=Path(path)
    start,hours=summary['start_utc'],summary['hours']
    choices=WIND if hazard=='wind' else FLOOD
    groups={}
    def add(data,field,space,x=(),y=(),count=1,time_range=None):
        data=np.asarray(data)
        if field!='water_surface_navd88_m' and np.any(np.isfinite(data)&(data<0)):
            raise ValueError(f'{path.name} contains negative {field} values. Mark missing cells as NoData.')
        key=(json.dumps(space,sort_keys=True),data.shape,field)
        if key not in groups:
            peak=np.where(np.isfinite(data),data,np.nan)
            groups[key]=[peak,dict(space,field=field,snapshots=count),x,y]
        else:
            peak,meta,_,_=groups[key]
            np.fmax(peak,np.where(np.isfinite(data),data,np.nan),out=peak)
            meta['snapshots']+=count
        if time_range is not None:
            meta=groups[key][1]
            first,last=map(float,time_range)
            meta['first_source_hour']=min(first,meta.get('first_source_hour',first))
            meta['last_source_hour']=max(last,meta.get('last_source_hour',last))

    suffix=path.suffix.lower()
    if suffix in ('.nc','.nc4','.cdf'):
        if companion and hazard=='wind' and not variable:
            import xarray as xr
            with xr.open_dataset(path) as ds:
                if 'wind_speed_mps' in ds and not any(k in ds for k in WIND):
                    variable='wind_speed_mps'
        wind_settings=summary.get('hazard_inputs',{}).get('assignment',{}).get('wind',{})
        intensity='gust-proxy' if companion else wind_settings.get('wind_intensity','gust-proxy')
        for hour,field,data,x,y in netcdf_frames(path,None,choices,start,hours,0.,variable,None,wind_intensity=intensity):
            add(data,field,dict(kind='mesh',crs='EPSG:4326'),(x+180)%360-180,y,time_range=(hour,hour))
    elif suffix in ('.tiff','.tif') and not companion:
        from hazard_geotiff import open_raster, raster_series, read_band
        with open_raster(path) as ds:
            for hour, band, key, _ in raster_series(ds,start,hours,choices):
                field='gust_mps' if hazard=='wind' else ('depth_m' if key.startswith('depth_') else 'water_surface_navd88_m')
                add(read_band(ds,band)*choices[key],field,raster_space(ds),time_range=(hour,hour))
    elif companion and suffix in ('.tiff','.tif'):
        data,space,tags=raster_values(path)
        field=tags.get('field')
        allowed=('gust_mps','wind_speed_mps') if hazard=='wind' else ('depth_m','water_surface_navd88_m')
        if field not in allowed or tags.get('units')!=FIELDS[field][1]:
            raise ValueError(f'Companion GeoTIFF needs field and units tags matching {hazard}.')
        if ('start_utc' not in tags or pd.to_datetime(tags['start_utc'],utc=True)!=pd.to_datetime(start,utc=True)
                or float(tags.get('hours',-1))!=hours or int(tags.get('snapshots',0))<1):
            raise ValueError('Companion peak GeoTIFF needs matching start_utc, hours and a positive snapshots tag.')
        if tags.get('source'):
            space['source_note']=tags['source']
        add(data,field,space,count=int(tags['snapshots']))
    elif is_prepared(path,hazard):
        if companion:
            raise ValueError('Supply a geographic source for the companion hazard map.')
        if hazard == 'flood':
            reuse_prepared_flood_map(path,start,hours,stage)
        return
    else:
        table=pd.read_csv(path)
        table['_time']=elapsed(table,start)
        table=table[(table._time>=0)&(table._time<hours)]
        if not table.empty and {'latitude','longitude'}<=set(table):
            data,field,space,x,y=point_peak(table,choices)
            add(data,field,space,x,y,table._time.nunique(),(table._time.min(),table._time.max()))
        elif not table.empty:
            key=field_name(table,choices,'_file')
            field='gust_mps' if hazard=='wind' else ('depth_m' if key.startswith('depth_') else 'water_surface_navd88_m')
            for hour,filename in zip(table._time,table[key+'_file']):
                data,space,_=raster_values(path.parent/filename)
                add(data*choices[key],field,space,time_range=(hour,hour))
    if not groups:
        raise ValueError(f'No {hazard} map snapshots fall in this simulation window.')
    arrays={}
    metadata=[]
    for i,(peak,meta,x,y) in enumerate(groups.values()):
        if meta['kind']=='mesh' and min(peak.shape)<2:
            if np.ndim(x)==1:
                x,y=np.meshgrid(x,y)
            peak,x,y=peak.ravel(),np.ravel(x),np.ravel(y)
            meta['kind']='points'
        outline,cities=geographic_context(meta['crs'])
        meta.update(source=path.name,start_utc=start,hours=hours,cities=list(CITIES))
        arrays.update({f'peak{i}':peak,f'x{i}':x,f'y{i}':y,f'outline{i}':outline,f'cities{i}':cities})
        if texas_overlay and meta['kind']=='raster':
            arrays[f'texas_peak{i}'] = texas_raster_peak(peak,meta)
            meta['texas_display_extent'] = TEXAS_EXTENT
        metadata.append(meta)
    np.savez_compressed(stage/map_name(hazard),metadata=json.dumps(metadata),**arrays)
