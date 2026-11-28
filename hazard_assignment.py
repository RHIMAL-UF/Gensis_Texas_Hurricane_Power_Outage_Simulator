"""Assign geographic storm observations and maps to synthetic grid equipment."""
from pathlib import Path
import re

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator
from scipy.spatial import cKDTree

WIND = {'gust_mps': 1., 'gust_mph': .44704}
FLOOD = {'depth_m': 1., 'depth_ft': .3048, 'water_surface_navd88_m': 1.,
         'water_surface_navd88_ft': .3048, 'stage_ft': .3048, 'stage_m': 1.}
ANGLES = np.array([0, 30, 45, 60, 90])


def elapsed(table, start):
    keys = set(table) & {'start_hour', 'time_utc'}
    if len(keys) != 1:
        raise ValueError('Supply exactly one time column: start_hour or time_utc.')
    if 'start_hour' in keys:
        hours = pd.to_numeric(table.start_hour).to_numpy(dtype=float)
    else:
        hours = ((pd.to_datetime(table.time_utc, utc=True) - pd.to_datetime(start, utc=True))
                 .dt.total_seconds().to_numpy() / 3600)
    if not np.isfinite(hours).all():
        raise ValueError('Observation times must be finite.')
    return hours


def xyz(points):
    if not np.isfinite(points).all() or np.any(np.abs(points) > [180, 90]):
        raise ValueError('Expected WGS84 longitude/latitude in degrees.')
    lon, lat = np.deg2rad(points).T
    return np.column_stack((np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)))


def nearest(points, targets, radius):
    distance, indices = cKDTree(xyz(points)).query(xyz(targets))
    km = 12742 * np.arcsin(np.minimum(distance/2, 1))
    return indices, km > radius


def field_name(names, choices, suffix=''):
    found = [key for key in choices if key+suffix in names]
    if len(found) != 1:
        raise ValueError(f'Expected exactly one field from {", ".join(k+suffix for k in choices)}.')
    return found[0]


def point_frames(table, targets, choices, radius):
    key = field_name(table, choices)
    cached_points = None
    for t, group in table.groupby('_time', sort=True):
        group = group.sort_values(['longitude','latitude'])
        points = group[['longitude','latitude']].to_numpy(dtype=float)
        if group.duplicated(['longitude','latitude']).any():
            raise ValueError(f'Duplicate coordinates at hour {t:g}.')
        if not np.array_equal(points, cached_points):
            idx, outside = nearest(points, targets, radius)
            cached_points = points
        values = group[key].to_numpy(dtype=float) * choices[key]
        if key.startswith('stage_'):
            if 'gauge_zero_navd88_m' not in group:
                raise ValueError('Gauge stage needs gauge_zero_navd88_m at each gauge.')
            values += group.gauge_zero_navd88_m.to_numpy(dtype=float)
        direction = group.wind_from_deg.to_numpy(dtype=float)[idx] if 'wind_from_deg' in group else None
        yield t, key, values[idx], direction, outside


def raster_sample(path, targets):
    from hazard_geotiff import open_raster, read_band, sample_cells
    with open_raster(path) as dataset:
        if dataset.count != 1:
            raise ValueError(f'{path} needs one band when used in a GeoTIFF manifest.')
        return read_band(dataset, 1, sample_cells(dataset, targets))


def raster_frames(table, targets, choices, folder):
    key = field_name(table, choices, '_file')
    if key.startswith('stage_'):
        raise ValueError('For gauge stage use a point CSV with the gauge datum.')
    if table._time.duplicated().any():
        raise ValueError('Supply one map per timestamp.')
    for _, row in table.sort_values('_time').iterrows():
        values,outside = raster_sample(folder/str(row[key+'_file']),targets)
        direction = None
        if 'wind_from_deg_file' in table:
            direction, off_direction = raster_sample(folder/str(row.wind_from_deg_file),targets)
            if np.any(off_direction & ~outside):
                raise ValueError('Wind-direction map does not cover the gust footprint.')
        yield row['_time'], key, values*choices[key], direction, outside


def coordinate_index(axis, targets):
    axis = np.asarray(axis,dtype=float)
    if len(axis)<2 or not np.isfinite(axis).all():
        raise ValueError('NetCDF coordinate axes need two or more finite cell centres.')
    order = np.argsort(axis)
    sorted_axis = axis[order]
    if not (np.all(order==np.arange(len(axis))) or np.all(order==np.arange(len(axis))[::-1])) or np.any(np.diff(sorted_axis)<=0):
        raise ValueError('NetCDF longitude and latitude axes must be strictly monotone.')
    edges = np.r_[sorted_axis[0]-(sorted_axis[1]-sorted_axis[0])/2,
                  (sorted_axis[:-1]+sorted_axis[1:])/2,
                  sorted_axis[-1]+(sorted_axis[-1]-sorted_axis[-2])/2]
    pos = np.searchsorted(edges,targets,side='right')-1
    return order[pos.clip(0,len(axis)-1)], (pos<0)|(pos>=len(axis))


def netcdf_coordinate(field, standard, aliases):
    matches = [v for v in field.coords.values() if v.attrs.get('standard_name') == standard]
    if len(matches) > 1:
        raise ValueError(f'Ambiguous NetCDF {standard} coordinates on {field.name}.')
    if matches:
        return matches[0]
    for name in aliases:
        if name in field.coords and field[name].attrs.get('standard_name') in (None,standard):
            return field[name]
    return None


def geographic_axis(field, standard, alias, suffixes):
    axis = netcdf_coordinate(field, standard, (standard,alias))
    if axis is None:
        raise ValueError(f'NetCDF needs a geographic {standard} coordinate on {field.name}.')
    unit = str(axis.attrs.get('units','degree')).lower().replace('_','').replace(' ','')
    if unit in ('rad','radian','radians'):
        return np.rad2deg(axis)
    if unit not in {base+suffix for base in ('degree','degrees') for suffix in ('',*suffixes)}:
        raise ValueError(f'Unsupported units {unit} on geographic {standard}.')
    return axis


def valid_times(field):
    """Use forecast validity rather than the time at which the forecast was issued."""
    time = netcdf_coordinate(field, 'time', ('valid_time','time_utc','time'))
    if time is None or time.ndim == 0:
        reference = netcdf_coordinate(field, 'forecast_reference_time', ('forecast_reference_time','time'))
        period = netcdf_coordinate(field, 'forecast_period', ('forecast_period','step'))
        if reference is not None and reference.size == 1 and period is not None:
            if not np.issubdtype(reference.dtype, np.datetime64) or not np.issubdtype(period.dtype, np.timedelta64):
                raise ValueError('Forecast reference time and forecast period need CF-decodable time units.')
            time = period + reference.values.ravel()[0]
    if time is not None and time.ndim > 1:
        time = time.squeeze(drop=True)
    if time is None or time.ndim != 1 or not np.issubdtype(time.dtype,np.datetime64):
        raise ValueError('NetCDF requires a one-dimensional decoded validity time axis. Select one forecast cycle.')
    return time


def surface_field(field, dims):
    extra = [dim for dim in field.dims if dim not in dims]
    if not set(dims) <= set(field.dims) or any(field.sizes[dim] != 1 for dim in extra):
        raise ValueError(f'Select a single time-dependent surface field for {field.name}.')
    return field.isel({dim:0 for dim in extra}).transpose(*dims)


def mean_wind_height(field):
    """Validate the supplied 10 m above-ground height when the product declares it."""
    height = netcdf_coordinate(field,'height',('height','heightAboveGround','height_above_ground'))
    if height is None:
        for coordinate in field.coords.values():
            if (str(coordinate.attrs.get('axis','')).upper()=='Z' or
                coordinate.attrs.get('standard_name') in ('altitude','air_pressure','depth') or
                coordinate.name in ('altitude','isobaricInhPa','isobaricInPa')):
                raise ValueError('The vertical coordinate does not identify 10 m above ground.')
        return 'user-confirmed from product'
    unit = str(height.attrs.get('units','')).lower()
    scales = {'m':1.,'meter':1.,'meters':1.,'metre':1.,'metres':1.,'cm':.01,'ft':.3048,'feet':.3048}
    if (height.size!=1 or unit not in scales or height.attrs.get('positive')=='down' or
            not np.isclose(float(height.values.item())*scales[unit],10.,rtol=0,atol=.001)):
        raise ValueError('Mean-wind fragility requires a single height of 10 m above ground.')
    return 'verified from NetCDF height coordinate'


def netcdf_frames(path, targets, choices, start, hours, radius, variable, direction_variable, *,
                  wind_intensity='gust-proxy', wind_metadata=None):
    try:
        import xarray as xr
    except ImportError as error:
        raise ValueError('Install requirements-maps.txt to read NetCDF files.') from error
    with xr.open_dataset(path) as ds:
        wind = choices is WIND
        mean = wind and wind_intensity=='mean-10m'
        standards = ({'wind_speed'} if mean else {'wind_speed_of_gust'}) if wind else {'flood_water_thickness','flood_water_depth'}
        names = ('wind_speed_mps','mean_wind_speed_10m') if mean else choices
        if variable:
            name = variable
        elif any(key in ds.data_vars for key in names):
            name = field_name(ds.data_vars, names)
        else:
            matches = [k for k in ds.data_vars if ds[k].attrs.get('standard_name') in standards]
            if len(matches)!=1:
                flag = '--wind-variable' if wind else '--flood-depth-variable'
                raise ValueError(f'Cannot identify a unique field. Specify {flag} with the surface variable name.')
            name = matches[0]
        a = ds[name]
        standard = a.attrs.get('standard_name')
        if mean:
            if ('gust' in name.lower() or name.lower() in ('u10','v10','10u','10v') or
                    (standard and standard!='wind_speed')):
                raise ValueError(f'{name} conflicts with the selected 10 m mean wind speed intensity.')
            methods = str(a.attrs.get('cell_methods','')).lower()
            time_methods = re.findall(r'\b(?:time|valid_time|forecast_period):\s*(\w+)',methods)
            if any(method!='mean' for method in time_methods):
                raise ValueError(f'{name} has a time statistic inconsistent with mean wind.')
            height_basis = mean_wind_height(a)
            if wind_metadata is not None:
                wind_metadata.update(height_basis=height_basis,
                                     mean_statistic=methods if time_methods else 'user-confirmed from product')
        elif wind and targets is not None and (name == 'wind_speed_mps' or standard == 'wind_speed'):
            raise ValueError(f'{name} is wind speed. Supply a gust field or select --wind-intensity mean-10m for 10 m mean wind.')
        if wind and wind_metadata is not None:
            wind_metadata['input_variable'] = name
        if not wind and standard and ('precipitation' in standard or 'rainfall' in standard):
            raise ValueError(f'{name} is precipitation. Supply above-ground inundation depth for flood fragility.')
        lon = geographic_axis(a, 'longitude', 'lon', ('e','east'))
        lat = geographic_axis(a, 'latitude', 'lat', ('n','north'))
        time = valid_times(a)
        if lat.ndim==lon.ndim==1:
            dims = [time.dims[0],lat.dims[0],lon.dims[0]]
            if targets is not None:
                lon_target = targets[:,0]%360 if float(lon.max())>180 else targets[:,0]
                x,off_x = coordinate_index(lon,lon_target)
                y,off_y = coordinate_index(lat,targets[:,1])
                outside = off_x | off_y
        elif lat.ndim==lon.ndim==2 and lat.dims==lon.dims:
            dims = [time.dims[0],*lat.dims]
            if targets is not None:
                points = np.column_stack((((lon.values.ravel()+180)%360)-180,lat.values.ravel()))
                idx,outside = nearest(points,targets,radius)
                y,x = np.unravel_index(idx,lat.shape)
        else:
            raise ValueError('Expected rectilinear axes or matching 2-D longitude/latitude coordinates.')
        if len(set(dims))!=3:
            raise ValueError('Time and both horizontal grid axes need distinct dimensions.')
        a = surface_field(a, dims)
        units = str(a.attrs.get('units','')).lower().replace(' ','').replace('**','').replace('^','')
        scales = ({'m/s':1.,'ms-1':1.,'mph':.44704,'km/h':1/3.6,'kmh-1':1/3.6,
                   'kt':1852/3600,'knot':1852/3600,'knots':1852/3600} if wind else
                  {'m':1.,'meter':1.,'meters':1.,'metre':1.,'metres':1.,'ft':.3048,'foot':.3048,'feet':.3048,
                   'mm':.001,'cm':.01})
        name_scale = 1. if wind and name=='wind_speed_mps' else choices.get(name)
        scale = scales.get(units) if units else name_scale
        if scale is None or (name_scale is not None and scale!=name_scale):
            raise ValueError(f'Missing, conflicting or unsupported units on {name}.')
        if name.startswith('stage_'):
            raise ValueError('Gauge stage needs a point CSV and gauge datum.')
        key = 'gust_mps' if wind else ('water_surface_navd88_m' if name.startswith('water_surface_navd88') else 'depth_m')
        if mean:
            key = 'mean_wind_10m_mps'
        direction_name = direction_variable
        if wind and targets is not None and not direction_name:
            if 'wind_from_deg' in ds:
                direction_name = 'wind_from_deg'
            else:
                directions = [k for k in ds.data_vars if ds[k].attrs.get('standard_name') == 'wind_from_direction'
                              and set(dims) <= set(ds[k].dims)]
                if len(directions) > 1:
                    raise ValueError('Multiple wind directions. Select one with --direction-variable.')
                direction_name = next(iter(directions),None)
        if wind and targets is not None and direction_name:
            direction = ds[direction_name]
            angular_units = str(direction.attrs.get('units','degrees' if direction_name=='wind_from_deg' else '')).lower()
            if angular_units not in ('degree','degrees','deg','degrees_true','degree_true'):
                raise ValueError('Convert wind direction to degrees clockwise from true north.')
            direction = surface_field(direction,dims)
        times = elapsed(pd.DataFrame({'time_utc':time.values}),start)
        if np.unique(times).size!=len(times):
            raise ValueError('Duplicate NetCDF time coordinates.')
        for i in np.argsort(times):
            if 0<=times[i]<hours:
                image = a.isel({dims[0]:int(i)}).values
                if targets is None:
                    field = 'wind_speed_mps' if wind and not mean and (name=='wind_speed_mps' or standard=='wind_speed') else key
                    yield times[i],field,image*scale,lon.values,lat.values
                    continue
                angles = None
                if wind and direction_name:
                    angles = direction.isel({dims[0]:int(i)}).values[y,x]
                yield times[i],key,image[y,x]*scale,angles,outside


def native_frames(path, targets, choices, start, hours, radius, variable=None, direction_variable=None, *,
                  wind_intensity='gust-proxy', wind_metadata=None):
    if path.suffix.lower() in ('.nc','.nc4','.cdf'):
        yield from netcdf_frames(path,targets,choices,start,hours,radius,variable,direction_variable,
                                 wind_intensity=wind_intensity,wind_metadata=wind_metadata)
        return
    if choices is WIND and wind_intensity=='mean-10m':
        raise ValueError('The 10 m mean wind input requires a native NetCDF product.')
    if path.suffix.lower() in ('.tif','.tiff'):
        from hazard_geotiff import open_raster, raster_series, read_band, sample_cells
        with open_raster(path) as dataset:
            cells = sample_cells(dataset, targets)
            for time, band, key, mask_is_outside in raster_series(dataset, start, hours, choices):
                values, outside = read_band(dataset, band, cells, mask_is_outside)
                yield time, key, values*choices[key], None, outside
        return
    table = pd.read_csv(path)
    table['_time'] = elapsed(table,start)
    table = table[(table._time>=0)&(table._time<hours)]
    if {'latitude','longitude'} <= set(table):
        yield from point_frames(table,targets,choices,radius)
    else:
        yield from raster_frames(table,targets,choices,path.parent)


def is_prepared(path, hazard):
    path=Path(path)
    if path.suffix.lower() in ('.nc','.nc4','.cdf','.tif','.tiff'):
        return False
    columns = set(pd.read_csv(path,nrows=0))
    return ('station_id' in columns if hazard=='flood' else 'failure_probability' in columns)


def checked_values(values, outside, allow_outside):
    if np.any(outside) and not allow_outside:
        raise ValueError(f'{int(outside.sum())} sampling locations outside coverage. Check coordinates, '
                         'map extent or point radius. Use --outside-coverage zero only for assumed zero exposure.')
    if not np.isfinite(values[~outside]).all():
        raise ValueError('Missing/NoData at a covered location. Supply valid measurements or a dry value.')
    return np.where(outside,0,values)


def assigned_flood(path, folder, stations, hours, options, *, dispatch_updates=None):
    locations = pd.read_csv(folder/'station_locations.csv').set_index('station_id',verify_integrity=True).loc[stations]
    targets = locations[['longitude','latitude']].to_numpy()
    depths = np.full((hours,len(stations)),np.nan)
    outside_max = 0
    frames = 0
    for t,key,values,_,outside in native_frames(path,targets,FLOOD,options['start'],hours,
                                               options['radius'],options.get('flood_var')):
        if key.startswith(('stage_','water_surface_')):
            covered = locations.loc[~outside]
            if not covered.vertical_datum.eq('NAVD88').all() or not np.isfinite(covered.ground_elevation_m).all():
                raise ValueError('Water elevations require finite station ground elevations in NAVD88 at covered sites.')
            values = np.maximum(0,values-locations.ground_elevation_m.to_numpy())
        values = checked_values(values,outside,options['allow_outside'])
        if (values<0).any():
            raise ValueError('Flood depth must be nonnegative.')
        frames += 1
        depths[int(t)] = np.fmax(depths[int(t)],values)
        if dispatch_updates is not None:
            step = int(np.ceil(t * 60 / options['dispatch_minutes']))
            if step in dispatch_updates:
                np.maximum(dispatch_updates[step], values, out=dispatch_updates[step])
            else:
                dispatch_updates[step] = values.copy()
        if frames == 1:
            first_hour = float(t)
        outside_max = max(outside_max,int(outside.sum()))
    if np.isnan(depths).any():
        raise ValueError('Supply at least one flood snapshot in every simulated hour.')
    if 'audit' in options:
        options['audit']['flood'] = dict(sampled_stations=len(stations), snapshots=frames,
                                         first_effective_hour=first_hour, last_effective_hour=float(t),
                                         field=key, max_outside_coverage=outside_max)
    print(f'Assigned flood to {len(stations)} stations. Maximum outside coverage per snapshot: {outside_max}.')
    return depths


def wind_fragility_curves(path):
    """Return the angle-specific probabilities used by both assignment and the run report."""
    curves = pd.read_csv(path)
    interp = PchipInterpolator(curves.WindSpeed,curves[[f'angle{a:02d}' for a in ANGLES]],axis=0)
    speeds = np.arange(150,701)/10
    return speeds, np.clip(interp(speeds),0,1)


def assigned_wind(path, folder, lines, hours, options):
    from probability_bands import BAND_LABELS, count_by_probability

    with np.load(folder/'wind_sampling.npz') as geom:
        if not np.array_equal(geom['branch_keys'],lines[['from_bus','to_bus','circuit']]):
            raise ValueError('Wind sampling geometry does not match the grid circuits.')
        geometry_description = (str(geom['geometry_description']) if 'geometry_description' in geom else
                                'Texas7k straight-corridor support proxies' if (folder/'load_interfaces.csv').is_file()
                                else 'Houston route_fixed_count')
        targets, branch, axis = (geom[k] for k in ('lon_lat','branch_index','bearing_deg'))
    _, curve = wind_fragility_curves(folder/'wind_fragility.csv')
    minutes = options.get('dispatch_minutes',180)
    starts = np.arange(0,hours*60,minutes)/60
    cumulative = np.zeros((len(starts),len(lines)))
    survival = np.ones(len(lines))
    times = []
    prior_block = None
    prior_step = None
    peak_probability = np.zeros(len(targets))
    support_probability = np.zeros(len(targets))
    outside_max = 0
    peak_speed = None
    intensity = options.get('wind_intensity','gust-proxy')
    metadata = {}

    def survival_at_step():
        block_survival = np.ones(len(lines))
        np.multiply.at(block_survival,branch,1-peak_probability)
        return survival * block_survival

    for t,_,values,direction,outside in native_frames(path,targets,WIND,options['start'],hours,
                options['radius'],options.get('wind_var'),options.get('direction_var'),wind_intensity=intensity,
                wind_metadata=metadata):
        times.append(t)
        v = checked_values(values,outside,options['allow_outside'])
        if (v<0).any():
            raise ValueError('Wind speeds must be nonnegative.')
        if np.any(~outside):
            speed = float(np.max(v[~outside]))
            peak_speed = speed if peak_speed is None else max(peak_speed,speed)
        block = int(t)//3
        # Legacy 180-minute dispatch represents its whole three-hour gust block.
        # Finer dispatch may only use observations available at its start.
        step = block if minutes==180 else int(starts.searchsorted(t, side='left'))
        if prior_block is not None and (step!=prior_step or block!=prior_block):
            current = survival_at_step()
            if prior_step<len(starts):
                cumulative[prior_step] = 1-current
                # Commit this block's per-support peak once, up to the last eligible dispatch.
                if block!=prior_block or step>=len(starts):
                    support_probability += (1-support_probability)*peak_probability
            if block!=prior_block:
                survival = current
                peak_probability.fill(0)
        prior_block,prior_step = block,step
        idx = np.rint((np.clip(v,15,70)-15)*10).astype(int)
        if direction is None:
            p = curve[idx].max(axis=1)
        else:
            direction = checked_values(direction,outside,options['allow_outside'])
            if np.any((direction<0)|(direction>360)):
                raise ValueError('wind_from_deg must be degrees clockwise from north, 0 through 360.')
            relative = np.abs((direction-axis+90)%180-90)
            p = curve[idx,np.abs(relative[:,None]-ANGLES).argmin(axis=1)]
        p = np.where(v<15,0,np.where(v>70,1,p))
        np.maximum(peak_probability,p,out=peak_probability)
        outside_max = max(outside_max,int(outside.sum()))
    if not times:
        raise ValueError('No wind snapshots in the requested time window.')
    if prior_step<len(starts):
        cumulative[prior_step] = 1-survival_at_step()
        support_probability += (1-support_probability)*peak_probability
    if 'tower_detail' in options:
        # Preserve the order of the support positions used by the assignment itself.
        options['tower_detail'].update(modeled_tower_id=np.arange(1,len(targets)+1),
                                      longitude=targets[:,0],latitude=targets[:,1],
                                      final_loss_probability=support_probability)
        for key in ('from_bus','to_bus','circuit'):
            options['tower_detail'][key] = lines[key].to_numpy()[branch]
    if 'audit' in options:
        counts = count_by_probability(support_probability,'Modeled towers')
        options['audit']['wind'] = dict(geometry=geometry_description, sampled_positions=len(targets),
                                        support_failure_probability_counts=dict(zip(BAND_LABELS,counts.tolist())),
                                        snapshots=len(times), max_outside_coverage=outside_max,
                                        first_input_hour=float(times[0]), last_input_hour=float(times[-1]),
                                        max_snapshot_gap_hours=float(max(np.diff(times),default=0.)),
                                        snapshots_after_last_dispatch_start=int(np.sum(np.asarray(times)>starts[-1])),
                                        simulation_hours=hours, dispatch_minutes=minutes, exposure_block_hours=3,
                                        dispatch_alignment=('whole three-hour wind block' if minutes==180 else
                                                            'first dispatch start at or after observation'),
                                        wind_intensity=intensity, peak_assigned_speed_mps=peak_speed, **metadata,
                                        angle_method='angle-specific' if direction is not None else 'maximum across angles')
        if intensity=='gust-proxy':
            options['audit']['wind']['peak_assigned_gust_mps'] = peak_speed
    print(f'Assigned wind to {len(targets)} modeled tower positions. Maximum outside coverage per snapshot: {outside_max}.')
    return np.maximum.accumulate(cumulative,axis=0,out=cumulative)
