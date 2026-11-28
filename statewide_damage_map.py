"""Map modeled facility failure probabilities on the synthetic Texas7k network."""
import textwrap

import numpy as np
import pandas as pd
from matplotlib.collections import LineCollection
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle

from probability_bands import BAND_LABELS, probability_band_indices
from statewide_hazard_overlay import draw_texas_network, texas_outline


COLORS = ['#adbac0','#e8b13b','#ef892d','#df571f','#b82d25','#741638']
CIRCUIT_KEYS = ['from_bus','to_bus','circuit']


def station_points(stations, data_dir):
    if {'longitude','latitude'}.issubset(stations.columns):
        locations = stations
    else:
        locations = pd.read_csv(data_dir/'station_locations.csv').set_index('station_id',verify_integrity=True)
    return locations.loc[stations.index,['longitude','latitude']].to_numpy(dtype=float)


def circuit_shapes(circuits, features, routes):
    """Join by circuit ID. A suppressed parallel chord is marked at a shared terminal."""
    shapes = {}
    corrected_ends = {tuple(sorted((tuple(path[0]),tuple(path[-1])))) for path in routes[0]}
    for feature in features:
        properties,geom = feature['properties'],feature['geometry']
        key = tuple(properties[k] for k in CIRCUIT_KEYS)
        if key in shapes:
            raise ValueError(f'Duplicate route for circuit {key}.')
        coords = np.array(geom['coordinates'],dtype=float)
        if geom['type']=='Point':
            coords = coords.reshape(1,2)
        elif geom['type']=='LineString':
            ends = tuple(sorted((tuple(coords[0]),tuple(coords[-1]))))
            if not properties['mapped'] and ends in corrected_ends:
                coords = np.array(ends[:1])
        else:
            raise ValueError(f"Unsupported circuit geometry {geom['type']}.")
        if coords.ndim!=2 or coords.shape[1]!=2 or not len(coords) or not np.isfinite(coords).all():
            raise ValueError(f'Invalid coordinates for circuit {key}.')
        shapes[key] = coords
    try:
        return [shapes[key] for key in circuits[CIRCUIT_KEYS].itertuples(index=False,name=None)]
    except KeyError as error:
        raise ValueError(f'No Texas7k route for assessed circuit {error.args[0]}.') from error


def draw_facilities(ax, geometry, bands, facility):
    if facility!='circuit' and (geometry.shape!=(len(bands),2) or not np.isfinite(geometry).all()):
        raise ValueError(f'Each assessed {facility} needs one finite longitude and latitude.')
    for band,color in enumerate(COLORS):
        selected = np.flatnonzero(bands==band)
        zorder = 2+band*.2
        if facility=='circuit':
            paths = [geometry[i] for i in selected if len(geometry[i])>1]
            ax.add_collection(LineCollection(paths,colors=color,linewidths=1.45 if band else .31,
                                             zorder=zorder,rasterized=True))
            points = np.asarray([geometry[i][0] for i in selected if len(geometry[i])==1])
        else:
            points = geometry[selected]
        if len(points):
            size = (3 if band else .18) if facility=='tower' else (18 if band else 2.4)
            ax.scatter(*points.T,s=size,c=color,edgecolors='white' if band and facility!='tower' else 'none',
                       linewidths=.32,zorder=zorder,rasterized=True)


def damage_map_page(pages,stage,summary,routes,outline,facility,data,geometry,expected,source,subtitle,note):
    names = {'substation':'Substations','circuit':'Wind circuits','tower':'Modeled towers'}
    name = names[facility]
    bands = probability_band_indices(data.final_loss_probability,name)
    counts = np.bincount(bands,minlength=len(BAND_LABELS))
    if len(geometry)!=len(bands) or not np.array_equal(counts,expected.loc[BAND_LABELS,name]):
        raise ValueError(f'Map counts for {name} differ from the facility probability chart.')
    start = pd.Timestamp(summary['start_utc'])
    end = start+pd.Timedelta(hours=summary['hours'])
    fig = Figure(figsize=(11,8.5),facecolor='white')
    fig.text(.055,.93,f'{facility.capitalize()} failure probability across Texas',
             fontsize=21,weight='bold',color='#203e49')
    fig.text(.055,.883,subtitle,fontsize=11,color='#405762')
    fig.text(.055,.851,f'Study window  {start:%d %b %Y, %H:%M} – {end:%d %b %Y, %H:%M} UTC',
             fontsize=9,color='#52676f')
    ax = fig.add_axes([.033,.11,.68,.70])
    draw_texas_network(ax,routes,outline)
    draw_facilities(ax,geometry,bands,facility)
    fig.text(.735,.755,'Failure probability',weight='bold',fontsize=11,color='#203e49')
    fig.text(.937,.755,'Count',ha='right',fontsize=9,color='#52676f')
    for i,(label,color,count) in enumerate(zip(BAND_LABELS,COLORS,counts)):
        y = .701-i*.052
        fig.add_artist(Rectangle((.736,y-.001),.018,.014,transform=fig.transFigure,
                                 facecolor=color,edgecolor='none'))
        fig.text(.765,y,label,fontsize=10,color='#314852')
        fig.text(.937,y,f'{count:,}',ha='right',fontsize=10,color='#314852')
    positive = len(bands)-int(counts[0])
    fig.text(.735,.352,f'{len(bands):,} assessed',fontsize=12,weight='bold',color='#203e49')
    fig.text(.735,.313,f'{positive:,} with positive probability',fontsize=9.5,color='#405762')
    hazard = 'flood' if facility=='substation' else 'wind'
    field = summary.get('hazard_inputs',{}).get(hazard)
    if field:
        fig.text(.735,.236,'Hazard input',fontsize=9,weight='bold',color='#405762')
        fig.text(.735,.215,textwrap.fill(field,32,max_lines=3,placeholder='…'),va='top',fontsize=8.5,color='#52676f')
    fig.text(.055,.068,note,fontsize=9,color='#405762')
    fig.text(.055,.032,'Texas A&M synthetic grid. Higher probability bands are drawn on top where facilities overlap.',
             fontsize=8,color='#52676f')
    filename = f'Texas {facility} damage probability.png'
    fig.savefig(stage/filename,dpi=180,facecolor='white')
    pages.index += 1
    fig.text(.941,.032,str(pages.index),ha='right',fontsize=8,color='#52676f')
    pages.save(fig)
    return dict(figure=filename,source=source,assessed=len(bands),positive=positive)


def damage_map_pages(pages,stage,run,data_dir,summary,routes,features,stations,circuits,counts,flood_model):
    outline = texas_outline()
    outputs = {}
    if stations is not None:
        outputs['substation'] = damage_map_page(
            pages,stage,summary,routes,outline,'substation',stations,station_points(stations,data_dir),
            counts,'station_exposure.csv',f'Flood  ·  {flood_model} fragility  ·  Complete station failure over the study window',
            'Each dot marks an assessed substation. The light network shows corrected routes and remaining straight connections.')
    if circuits is not None:
        outputs['circuit'] = damage_map_page(
            pages,stage,summary,routes,outline,'circuit',circuits,circuit_shapes(circuits,features,routes),
            counts,'wind_circuit_exposure.csv','Wind  ·  Cumulative circuit failure probability at the final dispatch',
            'Circuit colors follow the displayed routes. A dot marks a co-located circuit or the terminal of a suppressed parallel chord.')
        if 'tower_exposure' in summary:
            source = summary['tower_exposure']
            towers = pd.read_csv(run/source,float_precision='round_trip').set_index('modeled_tower_id',verify_integrity=True)
            outputs['tower'] = damage_map_page(
                pages,stage,summary,routes,outline,'tower',towers,towers[['longitude','latitude']].to_numpy(),
                counts,source,'Wind  ·  Cumulative modeled tower failure probability at the final dispatch',
                'Each dot marks a modeled support position along a transmission circuit.')
        else:
            outputs['tower'] = dict(status='Individual modeled tower probabilities were not saved for this run.')
    return outputs
