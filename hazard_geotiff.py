"""Read timestamped hazard GeoTIFF bands with their native grid and timing."""
import numpy as np
import pandas as pd


def open_raster(path):
    try:
        import rasterio
    except ImportError as error:
        raise ValueError('Install requirements-maps.txt to read GeoTIFF files.') from error
    return rasterio.open(path)


def sample_cells(dataset, targets):
    """Locate targets once and share their tile windows across all bands."""
    from rasterio.transform import rowcol
    from rasterio.warp import transform
    if dataset.crs is None:
        raise ValueError(f'{dataset.name} needs a declared coordinate system.')
    x, y = transform('EPSG:4326', dataset.crs, *targets.T)
    row, col = np.asarray(rowcol(dataset.transform, x, y))
    outside = (row < 0) | (row >= dataset.height) | (col < 0) | (col >= dataset.width)
    height, width = dataset.block_shapes[0]
    active = np.flatnonzero(~outside)
    tiles = (row[active] // height) * ((dataset.width + width - 1) // width) + col[active] // width
    order = np.argsort(tiles)
    windows = []
    for group in np.split(order, np.flatnonzero(np.diff(tiles[order])) + 1):
        if group.size:
            idx = active[group]
            top = row[idx[0]] // height * height
            left = col[idx[0]] // width * width
            window = ((top, min(top + height, dataset.height)), (left, min(left + width, dataset.width)))
            windows.append((idx, row[idx] - top, col[idx] - left, window))
    return windows, outside


def read_band(dataset, band, cells=None, mask_is_outside=False):
    scale, offset = dataset.scales[band-1], dataset.offsets[band-1]
    if cells is None:
        data = dataset.read(band, masked=True).astype(float).filled(np.nan)
        return data * scale + offset
    windows, outside = cells
    outside = outside.copy()
    values = np.full(len(outside), np.nan)
    for idx, row, col, window in windows:
        tile = dataset.read(band, window=window, masked=True)
        selected = tile[row, col]
        values[idx] = selected.astype(float).filled(np.nan) * scale + offset
        if mask_is_outside:
            outside[idx] = np.ma.getmaskarray(selected)
    return values, outside


def raster_series(dataset, start, hours, choices):
    """Select bands by their effective UTC timestamps and validate their physical quantity."""
    tags = dataset.tags()
    houston_depth = (tags.get('source') == 'Houston Inunda fp12d hourly snapshots'
                     and tags.get('aggregation') == 'exact overlap-area mean of above-ground depth')
    field = tags.get('field') or ('depth_m' if houston_depth else None)
    if field not in choices or field.startswith('stage_'):
        raise ValueError(f'{dataset.name} needs a compatible field tag (e.g. depth_m or gust_mps), '
                         'or a dated one-band GeoTIFF manifest.')
    if dataset.crs is None:
        raise ValueError(f'{dataset.name} needs a declared coordinate system.')
    accepted_units = {'m': {'m','meter','metre','meters','metres'}, 'ft': {'ft','feet','foot'},
                      'mps': {'m/s','ms-1','ms**-1'}, 'mph': {'mph','mi/h'}}
    unit = field.rsplit('_', 1)[1]
    statistic = tags.get('temporal_statistic', 'instantaneous')
    if statistic not in ('instantaneous','hourly_start_snapshot','hourly_end_snapshot'):
        raise ValueError(f'Unsupported GeoTIFF temporal_statistic {statistic!r}.')
    end_offset = pd.Timedelta(hours=int(statistic == 'hourly_end_snapshot'))
    times = []
    for band in dataset.indexes:
        band_tags = dataset.tags(band)
        units = [u for u in (band_tags.get('units'), dataset.units[band-1], tags.get('units')) if u]
        if not units or any(u.lower().replace(' ','') not in accepted_units[unit] for u in units):
            raise ValueError(f'Band {band} of {dataset.name} needs units consistent with {field}.')
        stamp = band_tags.get('time_utc') or dataset.descriptions[band-1]
        if not stamp and dataset.count == 1:
            stamp = tags.get('time_utc')
        if not stamp:
            raise ValueError(f'GeoTIFF band {band} needs an ISO UTC time in time_utc or its description.')
        try:
            instant = pd.Timestamp(stamp)
            if pd.isna(instant) or instant.tzinfo is None:
                raise ValueError
        except (ValueError, TypeError) as error:
            raise ValueError(f'Invalid GeoTIFF time {stamp!r} at band {band}. Include a UTC offset.') from error
        times.append((instant.tz_convert('UTC') - end_offset - pd.to_datetime(start, utc=True)).total_seconds()/3600)
    if len(set(times)) != len(times):
        raise ValueError('GeoTIFF bands have duplicate effective timestamps.')
    mask_is_outside = tags.get('mask_meaning') == 'outside_coverage' or houston_depth
    for index in np.argsort(times):
        if 0 <= times[index] < hours:
            yield times[index], int(index+1), field, mask_is_outside
