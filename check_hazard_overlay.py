"""Check route selection, hazard classes, and geographic alignment on the Texas overlay."""
import hashlib
import json
import warnings
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from matplotlib.colors import ListedColormap
from matplotlib.figure import Figure
import numpy as np

from hazard_maps import TEXAS_EXTENT, build_hazard_map, hazard_classes, map_name, texas_raster_peak
from statewide_hazard_overlay import display_routes, hazard_artist


def check_routes():
    def line(coords, mapped):
        return {'geometry': {'type': 'LineString', 'coordinates': coords}, 'properties': {'mapped': mapped}}

    path = [[-98,30],[-97.5,30.4],[-97,30]]
    chord, other = [path[-1],path[0]], [[-97,30],[-96,31]]
    features = [line(chord,False),line(path,True),line(path[::-1],True),
                line(other,False),{'geometry': {'type': 'Point'}}]
    routed,straight = display_routes(features)
    assert routed in ([path],[path[::-1]]) and straight==[other]


def check_geographic_fields():
    cuts,_,colors = hazard_classes('depth_m',np.empty(0))
    cmap = ListedColormap(colors)
    for source,kind,x,y,peak in [
            ('samples.csv','points',[-97,-96,-95],[29,30,31],[0,.15,np.nan]),
            ('rows.csv','mesh',[-97,-96],[29,30],[[0,.15],[.3,2.5]]),
            ('grid.nc','mesh',[263,264],[29,30],[[0,.15],[.3,2.5]]),
            ('grid.nc','mesh',[[-97,-96],[-97.1,-96.1]],[[29,29],[30,30]],[[0,.15],[.3,2.5]])]:
        fig = Figure()
        data = np.asarray(peak)
        archive = {'x0':np.asarray(x),'y0':np.asarray(y)}
        artist = hazard_artist(fig.subplots(),archive,0,{'kind':kind,'source':source},data,cmap,cuts)
        classes = artist.get_array().ravel()
        finite = np.isfinite(data.ravel())
        np.testing.assert_array_equal(np.ma.getmaskarray(classes),~finite)
        expected = np.searchsorted(cuts,data.ravel()[finite],side='left')
        np.testing.assert_array_equal(artist.norm(classes[finite]),expected)
        if source.endswith('.csv'):
            assert len(artist.get_offsets())==data.size
        else:
            assert np.allclose(artist.get_coordinates()[...,0].mean(),-96.5,atol=.1)
    # A small regional field straddling the plotting seam must remain outside Texas.
    grid = {'x0':np.array([79.,81.]),'y0':np.array([29.,30.])}
    mesh = hazard_artist(Figure().subplots(),grid,0,{'kind':'mesh','source':'offshore.nc'},
                         np.ones((2,2)),cmap,cuts)
    longitude = mesh.get_coordinates()[...,0]
    assert longitude.max() < TEXAS_EXTENT[0] or longitude.min() > TEXAS_EXTENT[1]


def check_prepared_flood_map():
    with TemporaryDirectory() as directory:
        folder = Path(directory)
        source = folder/'stations.csv'
        source.write_text('start_hour,station_id,depth_m\n0,A,0.25\n')
        paired = folder/'stations.maps'
        paired.mkdir()
        start = '2017-08-26T00:00:00Z'
        window = dict(start_utc=start,hours=72)
        grid = dict(window,field='depth_m')
        archive = paired/'20170826T000000Z_72h.npz'
        digest = hashlib.sha256(source.read_bytes()).hexdigest()
        np.savez_compressed(archive,metadata=json.dumps([grid]),peak0=[0.25],
                            station_input_sha256=digest)
        target = folder/map_name('flood')
        build_hazard_map(source,'flood',dict(window,hours=24),folder)
        build_hazard_map(source,'flood',dict(window,start_utc='2017-08-25T00:00:00Z'),folder)
        assert not target.exists()
        build_hazard_map(source,'flood',window,folder)
        assert target.read_bytes()==archive.read_bytes()
        target.unlink()
        source.write_text('start_hour,station_id,depth_m\n0,A,0.5\n')
        with warnings.catch_warnings(record=True) as recorded:
            warnings.simplefilter('always')
            build_hazard_map(source,'flood',window,folder)
        assert not target.exists() and any('different station input' in str(w.message) for w in recorded)


def check_raster():
    from rasterio.transform import from_bounds, rowcol
    from rasterio.warp import transform_bounds

    west,east,south,north = TEXAS_EXTENT
    projected = transform_bounds('EPSG:4326','EPSG:3857',-96.04,29.96,-96.,30.)
    native_transform = from_bounds(*projected,4,4)
    native = np.full((4,4),np.nan,dtype='float32')
    native[:2,:2] = 0.
    native[2:,2:] = 1.
    meta = {'kind':'raster','affine':list(native_transform)[:6],'crs':'EPSG:3857',
            'texas_display_extent':TEXAS_EXTENT}
    display = texas_raster_peak(native,meta)
    transform = from_bounds(west,south,east,north,display.shape[1],display.shape[0])
    r,c = rowcol(transform,[-96.035,-96.005,-100.],[29.995,29.965,30.])
    np.testing.assert_allclose(display[r,c],[0.,1.,np.nan],equal_nan=True)
    cuts,_,colors = hazard_classes('depth_m',native[np.isfinite(native)])
    with patch('statewide_hazard_overlay.texas_raster_peak',side_effect=AssertionError('Cache bypassed')):
        image = hazard_artist(Figure().subplots(),{'texas_peak0':display},0,meta,native,ListedColormap(colors),cuts)
    assert tuple(image.get_extent())==TEXAS_EXTENT and image.origin=='upper'
    np.testing.assert_array_equal(image.get_array().mask[r,c],[False,False,True])


if __name__=='__main__':
    check_routes()
    check_geographic_fields()
    check_prepared_flood_map()
    check_raster()
    print('Verified corrected routes, point and grid colors, projected cell placement, and cached display.')
