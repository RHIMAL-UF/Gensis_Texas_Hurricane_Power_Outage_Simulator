"""Show geographic storm intensity above the Texas7k transmission routes."""
import json
from pathlib import Path
import textwrap

import numpy as np
import pandas as pd
from matplotlib.collections import LineCollection
from matplotlib.colors import BoundaryNorm, ListedColormap, to_rgba
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.path import Path as MapPath
from matplotlib.patches import Patch, PathPatch
from matplotlib import patheffects

from hazard_maps import FIELDS, TEXAS_EXTENT, cell_edges, hazard_classes, texas_raster_peak

ROOT = Path(__file__).resolve().parent


def display_routes(features):
    """Keep corrected paths, omitting straight duplicates in either direction."""
    corrected, straight, corrected_pairs = {}, {}, set()
    for feature in features:
        geom = feature['geometry']
        if geom['type'] != 'LineString':
            continue
        coords = geom['coordinates']
        ends = tuple(sorted((tuple(coords[0]),tuple(coords[-1]))))
        if feature['properties']['mapped']:
            corrected_pairs.add(ends)
            ordered = coords if tuple(coords[0]) == ends[0] else reversed(coords)
            corrected[tuple(map(tuple,ordered))] = coords
        else:
            straight[ends] = coords
    return list(corrected.values()), [coords for ends,coords in straight.items() if ends not in corrected_pairs]


def texas_outline():
    states = json.loads((ROOT/'geography/hazard_map_states.geojson').read_text())['features']
    rings = []
    for state in states:
        if state['properties']['state']=='TX':
            geom = state['geometry']
            parts = geom['coordinates'] if geom['type']=='MultiPolygon' else [geom['coordinates']]
            rings.extend(MapPath(ring,closed=True) for part in parts for ring in part)
    return MapPath.make_compound_path(*rings)


def draw_texas_network(ax, routes, outline):
    """Draw the common frame, routes and city labels for statewide maps."""
    state = PathPatch(outline,facecolor='white',edgecolor='none',zorder=0)
    ax.add_patch(state)
    for segments,color,width in [(routes[1],'#b3bbc1',.28),(routes[0],'#899b9f',.46)]:
        ax.add_collection(LineCollection(segments,colors=color,linewidths=width,zorder=1,rasterized=True))
    ax.add_patch(PathPatch(outline,fill=False,edgecolor='#65797b',linewidth=.7,zorder=4))
    west,east,south,north = TEXAS_EXTENT
    ax.set(xlim=(west,east),ylim=(south,north),aspect=1/np.cos(np.deg2rad((south+north)/2)))
    ax.set_axis_off()
    for name,x,y in [('El Paso',-106.49,31.76),('Dallas',-96.80,32.78),('Houston',-95.37,29.76),
                     ('San Antonio',-98.49,29.42),('Amarillo',-101.83,35.22)]:
        ax.plot(x,y,'.',color='#344e58',ms=2.7,zorder=5)
        label=ax.annotate(name,(x,y),xytext=(3,3),textcoords='offset points',fontsize=7.2,color='#2a424a',zorder=5)
        label.set_path_effects([patheffects.withStroke(linewidth=1.8,foreground='white')])
    return state


def hazard_artist(ax, archive, i, meta, peak, cmap, cuts):
    def classes(values):
        finite = np.isfinite(values)
        return np.ma.array(np.searchsorted(cuts,values,side='left').astype('uint8'),mask=~finite)

    style = dict(cmap=cmap,norm=BoundaryNorm(np.arange(cmap.N+1)-.5,cmap.N),zorder=3)
    if meta['kind']=='raster':
        key = f'texas_peak{i}'
        if key in archive:
            display,extent = archive[key],meta['texas_display_extent']
        else:
            display,extent = texas_raster_peak(peak,meta),TEXAS_EXTENT
        return ax.imshow(classes(display),extent=extent,origin='upper',interpolation='nearest',**style)
    x,y = archive[f'x{i}'],archive[f'y{i}']
    if meta['kind']=='points' or meta['source'].lower().endswith('.csv'):
        # A rectangular arrangement of point measurements still has no cell boundaries.
        if peak.ndim==2:
            x,y = np.meshgrid(x,y)
        return ax.scatter(x.ravel(),y.ravel(),c=classes(peak.ravel()),s=8,linewidths=0,rasterized=True,**style)
    if x.ndim==1:
        # Cut a regional mesh at the gap outside its footprint, even across the date line.
        # Global grids use a seam opposite Texas.
        x = (x+280)%360-280
        order = np.argsort(x,kind='stable')
        gaps = np.diff(np.r_[x[order],x[order[0]]+360])
        if gaps.max()>1.5*np.median(gaps):
            order = np.roll(order,-(np.argmax(gaps)+1))
        x,peak = x[order],peak[:,order]
        x = x[0]+np.mod(x-x[0],360)
    else:
        x = np.rad2deg(np.unwrap(np.unwrap(np.deg2rad(x),axis=1),axis=0))
    x += 360*round((-100.-np.median(x))/360)
    return ax.pcolormesh(cell_edges(x),cell_edges(y),classes(peak),shading='flat',rasterized=True,**style)


def overlay_pages(pages, archive_path, hazard, summary, routes, stage):
    """Publish one labeled map per source geometry. Each page has its own PNG."""
    outline = texas_outline()
    names = []
    with np.load(archive_path,allow_pickle=False) as archive:
        groups = json.loads(str(archive['metadata']))
        if any(meta['kind']=='raster' and f'texas_peak{i}' not in archive.files for i,meta in enumerate(groups)):
            import rasterio.warp  # Older rasters need one projection before the first page is drawn.
        for i,meta in enumerate(groups):
            start = pd.Timestamp(meta['start_utc'])
            if start != pd.Timestamp(summary['start_utc']) or meta['hours'] != summary['hours']:
                raise ValueError(f'The {hazard} field and electrical study have different time windows.')
            end = start+pd.Timedelta(hours=meta['hours'])
            field = meta['field']
            quantity,unit = FIELDS[field]
            peak = archive[f'peak{i}']
            cuts,labels,colors = hazard_classes(field,peak[np.isfinite(peak)])
            rgba = [to_rgba(c,.82) for c in colors]
            if field!='water_surface_navd88_m':
                rgba[0] = to_rgba('#c1d8d3',.35)
            cmap = ListedColormap(rgba)
            cmap.set_bad((0,0,0,0))
            fig = Figure(figsize=(11,8.5),facecolor='white')
            title = f'{quantity} over the Texas transmission system'
            fig.text(.055,.934,title,fontsize=17 if len(title)>55 else 21,weight='bold',color='#203e49')
            fig.text(.056,.888,f'Peak at each source location  ·  Study window {start:%d %b %Y, %H:%M} – {end:%d %b %Y, %H:%M} UTC',
                     fontsize=10.5,color='#4b616a')
            ax = fig.add_axes([.035,.105,.68,.745],facecolor='#f6f6f2')
            state = draw_texas_network(ax,routes,outline)
            artist = hazard_artist(ax,archive,i,meta,peak,cmap,cuts)
            artist.set_clip_path(state)
            swatches=[Patch(facecolor=color,edgecolor='#abb6b6',linewidth=.35) for color in [*rgba,'white']]
            fig.legend(swatches,[*labels,'No field value'],title=f'{quantity} ({unit})',loc='upper left',
                       bbox_to_anchor=(.71,.835),frameon=False,fontsize=9,title_fontsize=10.5,labelspacing=.65)
            lines=[Line2D([],[],color=c,lw=1.5) for c in ['#899b9f','#b3bbc1']]
            fig.legend(lines,['Corrected route','Straight connection'],title='Texas7k transmission',loc='upper left',
                       bbox_to_anchor=(.71,.425),frameon=False,fontsize=9,title_fontsize=10.5)
            count = meta['snapshots']
            fig.text(.72,.265,f"{count} source snapshot{'s' if count!=1 else ''}",fontsize=9,color='#3c555f')
            if meta['kind']=='raster' and meta.get('axis_unit') in ('metre','meter'):
                a,b,_,d,e,_=meta['affine']
                fig.text(.72,.231,f'Native spacing  {np.hypot(a,d):g} × {np.hypot(b,e):g} m',fontsize=9,color='#3c555f')
            if 'first_source_hour' in meta:
                first = start+pd.Timedelta(hours=meta['first_source_hour'])
                last = start+pd.Timedelta(hours=meta['last_source_hour'])
                fig.text(.72,.19,f'First  {first:%d %b, %H:%M} UTC\nLast  {last:%d %b, %H:%M} UTC',
                         fontsize=8.5,linespacing=1.4,color='#3c555f',va='top')
            source = meta.get('source_note') or meta['source']
            fig.text(.055,.075,'Source  '+textwrap.fill(source,114),fontsize=8.5,color='#4b616a',va='top')
            note = {'raster':'Display pixels use the maximum of contributing source cells.',
                    'mesh':'Colors follow the supplied grid cells.','points':'Dots mark supplied locations.'}[meta['kind']]
            if meta['kind']=='mesh' and meta['source'].lower().endswith('.csv'):
                note = 'Dots mark supplied locations.'
            fig.text(.055,.024,'Hazard colors are clipped to Texas. '+note,fontsize=8,color='#4b616a')
            suffix = '' if len(groups)==1 else f' - grid {i+1}'
            filename = f'Texas {hazard} hazard overlay{suffix}.png'
            fig.savefig(stage/filename,dpi=160,facecolor='white')
            pages.index += 1
            fig.text(.94,.024,str(pages.index),fontsize=8,ha='right',color='#4b616a')
            pages.save(fig)
            names.append(filename)
    return names
