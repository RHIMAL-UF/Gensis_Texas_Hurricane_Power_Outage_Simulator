"""Compare simultaneous unserved power when an outage affects the most Texas ZCTAs."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.collections import PathCollection
from matplotlib.figure import Figure
from matplotlib.patches import Patch
from matplotlib.path import Path as PlotPath
from statewide_outages import COVERAGE_COLUMNS, COVERAGE_DEMAND, ensure_maximum_outage, read_geographic_interval

HTML_NAME = 'Texas geographic outages.html'
PNG_NAME = 'Texas ZIP outage scenarios.png'
CUTS = [1,5,10,50,100]
COLORS = ['#e3eae7','#b9def0','#89c4e0','#509fcb','#1b72a6','#0d4f7d','#093355']
NO_DEMAND = '#a2a9af'
LEGEND = ['0','>0–1','>1–5','>5–10','>10–50','>50–100','>100']
CITY_COORDS = [('El Paso',-106.49,31.76),('Dallas',-96.80,32.78),
               ('San Antonio',-98.49,29.42),('Houston',-95.37,29.76)]
LON_FACTOR = np.cos(np.deg2rad(31.5))


def project(xy):
    """Equirectangular display in a common Texas frame, with screen y increasing downward."""
    xy = np.asarray(xy,dtype=float)
    return np.column_stack(((xy[:,0]+100)*LON_FACTOR*100,(37-xy[:,1])*100))


def region_paths(geometry):
    kind = geometry['type']
    if kind not in ('Polygon','MultiPolygon'):
        raise ValueError(f'Expected polygon geography, received {kind}.')
    parts = geometry['coordinates'] if kind=='MultiPolygon' else [geometry['coordinates']]
    rings = []
    for part in parts:
        for i, coords in enumerate(part):
            xy = project(coords).round(3)
            if len(xy)<4 or not np.isfinite(xy).all() or not np.array_equal(xy[0],xy[-1]):
                raise ValueError('A geographic display ring must have finite coordinates and be closed.')
            # Opposite winding for inner and outer rings keeps holes in the static PDF/PNG.
            area = np.sum(xy[:-1,0]*xy[1:,1]-xy[1:,0]*xy[:-1,1])
            if (i==0) != (area>0):
                xy = xy[::-1]
            rings.append(xy)
    if not rings:
        raise ValueError('Missing polygon rings in statewide display geometry.')
    points = np.concatenate(rings)
    bounds = [*points.min(axis=0),*points.max(axis=0)]
    svg = ''.join('M'+' '.join(f'{x:.3f},{y:.3f}' for x,y in ring[:-1])+'Z' for ring in rings)
    return bounds, svg, rings


def load_layer(stage, data_dir, source, result, id_column, statewide, *, static=False, flood_coverage=None):
    with (data_dir/'geography'/source).open(encoding='utf-8') as f:
        features = json.load(f)['features']
    fields = [COVERAGE_DEMAND,*COVERAGE_COLUMNS]
    if flood_coverage is None:
        table = pd.read_csv(stage/result,dtype={id_column:str}).set_index(id_column,verify_integrity=True)
    else:
        kind = 'zip' if id_column=='zip_code' else 'block_group'
        t = flood_coverage['interval_index']
        with np.load(stage/f'{kind}_draw_intervals.npz') as z:
            mw = read_geographic_interval(z,t,'flood_attributable_mw')
            draws = pd.Index(z['draw_ids'])
            fewest = draws.get_loc(flood_coverage['fewest_draw_id'])
            most = draws.get_loc(flood_coverage['most_draw_id'])
            table = pd.DataFrame({
                COVERAGE_DEMAND:z[f'requested_mw_{t:04d}'],
                COVERAGE_COLUMNS[0]:mw[fewest],
                COVERAGE_COLUMNS[1]:z['normalized_weight']@mw,
                COVERAGE_COLUMNS[2]:mw[most],
            },index=z['area_ids'])
    if table.index.hasnans:
        raise ValueError(f'Missing area ID in {result}.')
    values = table[fields].to_numpy(dtype=float)
    if not np.isfinite(values).all() or (flood_coverage is None and np.any(values < -1e-7)):
        raise ValueError(f'Invalid geographic outage values in {result}.')
    np.testing.assert_allclose(values[:,1:].sum(axis=0),statewide,rtol=1e-8,atol=1e-5)
    if np.any(abs(values[:,1:]) > values[:,:1]+1e-5):
        raise ValueError(f'An area in {result} has unserved power above requested power in the selected interval.')
    unassigned = (table.loc['UNASSIGNED',list(COVERAGE_COLUMNS)].astype(float).to_list()
                  if 'UNASSIGNED' in table.index else [0.,0.,0.])
    by_id = dict(zip(table.index,values.tolist()))
    areas, paths, seen = [], [], set()
    for feature in features:
        ident = str(feature.get('id',feature['properties'].get('id','')))
        if ident not in by_id or ident in seen:
            raise ValueError(f'Unexpected or repeated geometry ID {ident!r} in {source}.')
        seen.add(ident)
        bounds, svg, rings = region_paths(feature['geometry'])
        areas.append([ident,by_id[ident],bounds,svg])
        if static:
            paths.append(PlotPath.make_compound_path(*(PlotPath(r,closed=True) for r in rings)))
    missing = set(table.index)-seen-{'UNASSIGNED'}
    if missing or not areas:
        raise ValueError(f'Incomplete geometry in {source}; missing {len(missing)} result areas.')
    return dict(areas=areas,unassigned=unassigned), paths


def outage_figure(target, layer, paths, labels, coverage_labels, totals, context, settings, peak_detail, cities,
                  *, attributable=False):
    fig = Figure(figsize=(14.5,6.8),facecolor='white')
    FigureCanvasAgg(fig)
    title = 'Flood-attributable outages by Texas ZIP Code Tabulation Area' if attributable else 'Power outages by Texas ZIP Code Tabulation Area'
    fig.text(.035,.934,title,fontsize=22,
             weight='bold',color='#183c45')
    fig.text(.036,.883,peak_detail,fontsize=13,weight='bold',color='#364f54')
    fig.text(.036,.845,context+' · '+settings,fontsize=9.5,color='#506568')
    b = np.array([r[2] for r in layer['areas']])
    x0,y0 = b[:,:2].min(axis=0)
    x1,y1 = b[:,2:].max(axis=0)
    data = np.array([r[1] for r in layer['areas']])
    for j,(label,total) in enumerate(zip(labels,totals)):
        left = .035 + j*.325
        fig.text(left,.790,label,fontsize=14,weight='bold',color='#173d43')
        fig.text(left,.753,coverage_labels[j],fontsize=11,weight='bold',color='#364f54')
        fig.text(left,.718,f'Statewide {total:,.2f} MW',fontsize=10,color='#364f54')
        ax = fig.add_axes([left,.206,.302,.495])
        cats = np.where(data[:,j+1]>0,1+np.searchsorted(CUTS,data[:,j+1],side='left'),0)
        colors = np.where(data[:,0]>0,np.asarray(COLORS)[cats],NO_DEMAND)
        if attributable:
            colors = np.where(abs(data[:,j+1])<=1e-6,COLORS[0],colors)
            colors = np.where(data[:,j+1]<-1e-6,'#69af96',colors)
            colors = np.where(data[:,0]>0,colors,NO_DEMAND)
        ax.add_collection(PathCollection(paths,facecolors=colors,edgecolors='#c1c9c6',linewidths=.14))
        ax.set(xlim=(x0-8,x1+8),ylim=(y1+8,y0-8),aspect='equal')
        ax.axis('off')
        for name,x,y in cities:
            ax.plot(x,y,'.',color='#334b4e',ms=2.5)
            ax.annotate(name,(x,y),xytext=(4,3),textcoords='offset points',fontsize=6.4,color='#213e43',
                        bbox=dict(facecolor='white',edgecolor='none',alpha=.78,pad=.25))
        fig.text(left,.175,f"Unassigned to a ZCTA  {layer['unassigned'][j]:,.2f} MW",
                 fontsize=9,color='#506568')
    handles = [Patch(facecolor=color,edgecolor='none',label=name)
               for name,color in zip([*LEGEND,'No allocated demand'],[*COLORS,NO_DEMAND])]
    if attributable:
        handles.insert(0,Patch(facecolor='#69af96',edgecolor='none',label='Decrease'))
    fig.text(.035,.104,'Change per ZCTA (MW)' if attributable else 'Unserved power per ZCTA (MW)',va='center',fontsize=10,weight='bold',color='#183c45')
    fig.legend(handles=handles,loc='center left',bbox_to_anchor=(.237,.104),
               ncol=len(handles),frameon=False,fontsize=9,handlelength=1.25,
               columnspacing=1.4,handletextpad=.45,borderaxespad=0)
    note = ('MW is the change from the matched flood-free dispatch. ZIP counts use increases above 0.000001 MW.'
            if attributable else 'A ZIP area is affected when it has positive unserved MW. The center averages across draws.')
    fig.text(.035,.042,note,fontsize=9,color='#506568')
    fig.savefig(target,dpi=165,facecolor='white')


def write_statewide_outage_map(stage, data_dir, summary, *, output_dir=None):
    stage, data_dir = Path(stage),Path(data_dir)
    output_dir = stage if output_dir is None else Path(output_dir)
    ensure_maximum_outage(stage,summary)
    geography = summary['statewide_geography']
    attributable = 'flood_attribution' in summary
    flood_coverage = geography.get('flood_attributable_zip_coverage') if attributable else None
    coverage = flood_coverage if attributable else geography['zip_coverage']
    if attributable:
        geography['map_metric'] = 'flood_attributable_mw'
    totals = [coverage[k] for k in ('fewest_draw_statewide_mw','mean_statewide_mw','most_draw_statewide_mw')]
    mean_label = 'Weighted mean across draws' if summary.get('sampling_method')=='importance' else 'Mean across draws'
    labels = [f"Fewest ZIPs · draw {coverage['fewest_draw_id']}",mean_label,
              f"Most ZIPs · draw {coverage['most_draw_id']}"]
    coverage_labels = [f"{coverage['fewest_zip_count']:,} affected ZIP areas",
                       f"{coverage['mean_zip_count']:,.2f} affected ZIP areas per draw",
                       f"{coverage['most_zip_count']:,} affected ZIP areas"]
    peak_start = pd.to_datetime(coverage['start_utc'],utc=True)
    peak_duration = float(coverage['duration_h'])
    if not np.isfinite(peak_duration) or peak_duration<=0:
        raise ValueError('The widest ZIP outage requires a positive dispatch interval.')
    peak_end = peak_start + pd.Timedelta(hours=peak_duration)
    end_format = '%H:%M' if peak_start.date()==peak_end.date() else '%d %b %Y, %H:%M'
    peak_detail = f"Interval with the most affected ZIP areas · {peak_start:%d %b %Y, %H:%M}–{peak_end.strftime(end_format)} UTC"
    utc = pd.to_datetime(summary['start_utc'],utc=True)
    histories = summary['realizations']
    context = (f"Run start {utc:%d %b %Y, %H:%M} UTC · {summary['hours']:g} hours · "
               f"{histories} {'draw' if histories==1 else 'draws'} · {summary['model'].upper()} · "
               f"{summary['case'].capitalize()}")
    methods = {'lhs':'Randomized Latin hypercube sampling','importance':'Importance sampling',
               'random':'Independent random sampling','control-variate':'Random sampling with control variate',
               'deterministic':'Deterministic history'}
    settings = [f"{summary['dispatch_minutes']:g}-minute dispatch"]
    if summary['case'] in ('flood','combined'):
        fragility = {'whole-station':'lognormal','two-bay':'two-bay physics-based'}.get(
            summary['fragility'],summary['fragility'])
        settings.append(f'{fragility.capitalize()} flood fragility')
    settings.append(methods[summary['sampling_method']])
    settings = ' · '.join(settings)
    zips,paths = load_layer(stage,data_dir,'zctas.geojson','zip_event_summary.csv','zip_code',totals,static=True,flood_coverage=flood_coverage)
    groups,_ = load_layer(stage,data_dir,'block_groups.geojson','block_group_event_summary.csv','block_group_id',totals,flood_coverage=flood_coverage)
    cities = [[name,*project([(lon,lat)])[0]] for name,lon,lat in CITY_COORDS]
    outage_figure(output_dir/PNG_NAME,zips,paths,labels,coverage_labels,totals,context,settings,peak_detail,cities,attributable=attributable)
    data = dict(context=context,settings=settings,labels=labels,coverageLabels=coverage_labels,totals=totals,peakDetail=peak_detail,
                colors=COLORS,noDemand=NO_DEMAND,attributable=attributable,
                cuts=CUTS,legend=LEGEND,cities=cities,layers=dict(zip=zips,bg=groups))
    template = Path(__file__).with_name('statewide_outage_map.html').read_text(encoding='utf-8')
    payload = json.dumps(data,ensure_ascii=False,separators=(',',':'),allow_nan=False).replace('<','\\u003c')
    (output_dir/HTML_NAME).write_text(template.replace('/*STATEWIDE_RESULTS*/',payload),encoding='utf-8')
    return HTML_NAME
