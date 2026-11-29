"""Create a printable, run-specific assessment from the simulator's own results."""
import argparse
import json
from tempfile import TemporaryDirectory
from pathlib import Path
import textwrap
import zipfile

import matplotlib as mpl
from matplotlib.backends.backend_pdf import PdfFile, PdfPages
from matplotlib.collections import PathCollection, PolyCollection
from matplotlib.figure import Figure
from matplotlib.image import imread
from matplotlib.path import Path as PlotPath
from matplotlib.patches import PathPatch
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator, StrMethodFormatter
from matplotlib.transforms import Bbox
import numpy as np
import pandas as pd
from probability_bands import BAND_LABELS, count_by_probability

INK = '#173b4a'
TEAL = '#097573'
LIGHT = '#b6deda'
ORANGE = '#b75a27'
GRAY = '#536670'
ROOT = Path(__file__).resolve().parent


def number(value):
    return f'{value:,.2f}'


class ReportPdfFile(PdfFile):
    def beginStream(self, id, len, extra=None, png=None):
        # Matplotlib 3.5 can omit the PNG predictor's bit depth for indexed map images.
        if png and extra and 'BitsPerComponent' in extra:
            png = dict(png, BitsPerComponent=extra['BitsPerComponent'])
        super().beginStream(id, len, extra, png)


class ReportPdfPages(PdfPages):
    def __init__(self, filename):
        self._file = ReportPdfFile(filename)
        self.keep_empty = True


class Pages:
    def __init__(self, pdf, settings):
        self.pdf = pdf
        self.settings = settings
        self.index = 0

    def page(self, title, subtitle, *, landscape=False):
        self.index += 1
        fig = Figure(figsize=(11,8.5) if landscape else (8.5,11), facecolor='white')
        fig.text(.08,.95,self.section,size=10,color=TEAL,weight='bold')
        fig.text(.92,.95,'HURRICANE TEXAS POWER SYSTEM SIMULATOR',ha='right',size=7,color=GRAY)
        fig.text(.08,.895,title,size=22,color=INK,family='DejaVu Serif')
        paragraph(fig,.86,subtitle)
        fig.text(.08,.043,self.settings,size=8,color=GRAY)
        fig.text(.92,.043,str(self.index),ha='right',size=8,color=GRAY)
        return fig

    def save(self, fig):
        self.pdf.savefig(fig,dpi=145)
        fig.clear()


def paragraph(fig, y, message):
    fig.text(.08,y,textwrap.fill(str(message),96),va='top',size=9.4,color=GRAY,linespacing=1.5)


def heading(fig,y,message):
    fig.text(.08,y,message,size=13,weight='bold',color=INK)


def table(fig, rect, columns, rows, widths=None):
    ax = fig.add_axes(rect)
    ax.axis('off')
    t = ax.table(cellText=rows,colLabels=columns,colWidths=widths,
                 cellLoc='left',colLoc='left',bbox=[0,0,1,1])
    t.auto_set_font_size(False)
    t.set_fontsize(9)
    for (r,c),cell in t.get_celld().items():
        cell.set_edgecolor('white')
        cell.set_facecolor('#dceae8' if r==0 else ('#f3f6f5' if r%2 else 'white'))
        cell.set_text_props(color=INK,weight='bold' if r==0 else 'normal')
    return t


def axis(fig,rect,ylabel):
    ax=fig.add_axes(rect)
    ax.spines[['top','right']].set_visible(False)
    ax.spines[['bottom','left']].set_color('#c5d0d3')
    ax.tick_params(colors=GRAY,labelsize=8)
    ax.grid(axis='y',color='#e6eded')
    ax.set_axisbelow(True)
    ax.set_ylabel(ylabel,fontsize=9)
    return ax


def timing_page(pages,s,rows):
    fig=pages.page('Timing and energy account','Energy is integrated over each dispatch interval. Each day starts '
                   'at a multiple of 24 elapsed hours. The last day can be partial.')
    daily=rows.groupby(rows.start_hour//24)[['duration_h','unserved_mwh','direct_station_mwh','additional_mwh']].sum()
    x=np.arange(len(daily))+1
    ax=axis(fig,[.145,.565,.73,.21],'Unserved energy (MWh)')
    ax.bar(x,daily.direct_station_mwh,color=TEAL,label='At flood-failed stations')
    ax.bar(x,daily.additional_mwh.clip(lower=0),bottom=daily.direct_station_mwh,color=ORANGE,label='Elsewhere on the network')
    ax.set_xlabel('Elapsed day')
    if len(x)<=12:
        ax.set_xticks(x)
    ax.legend(frameon=False,fontsize=8)
    heading(fig,.46,'Equipment unavailable over time')
    ax=axis(fig,[.145,.22,.73,.19],'Equipment count')
    times=np.r_[rows.start_hour.to_numpy(),s['hours']]
    for name,label,color in [('flood_failed_stations','Flood-failed stations (mean)',TEAL),('wind_failed_lines','Wind-failed circuits (mean)',ORANGE)]:
        vals=rows[name].to_numpy()
        ax.step(times,np.r_[vals,vals[-1]],where='post',label=label,color=color,lw=1.8)
    ax.set(xlim=(0,s['hours']),xlabel='Hours since start',ylim=(0,max(1,1.2*max(rows.flood_failed_stations.max(),rows.wind_failed_lines.max()))))
    ax.legend(frameon=False,fontsize=8)
    peakday=daily.unserved_mwh.idxmax()
    paragraph(fig,.135,(f'Elapsed day {peakday+1} had the largest mean shortfall energy, {number(daily.unserved_mwh.max())} MWh.'
                         if daily.unserved_mwh.max()>1e-6 else 'Demand was served throughout the run.'))
    pages.save(fig)
    return daily


def legacy_block_groups(ax,folder,palette):
    out=folder/'Service map'
    mapped=json.loads((out/'Summary.json').read_text())
    geo_file=ROOT/'geography'/('Map geometry '+mapped['crosswalk_sha256'][:16]+'.js')
    source=geo_file.read_text()
    geometry=json.loads(source[source.index('{'):].rstrip(';\n '))
    with zipfile.ZipFile(out/'Outage tables.zip') as archive, archive.open('Texas block groups.csv') as stream:
        energy=pd.read_csv(stream,usecols=['geoid','unserved_MWh'],dtype={'geoid':str}).set_index('geoid').unserved_MWh.to_dict()
    polygons=[]; colors=[]
    for region in geometry['regions']:
        value=energy.get(region[0],np.nan)
        color=palette[0 if pd.isna(value) else 1+int(np.searchsorted([0,10,100,1000],value))]
        for ring in region[3].split('M')[1:]:
            coords=np.fromstring(ring.replace('Z',' ').replace(',',' '),sep=' ').reshape(-1,2)
            if len(coords)>2:
                polygons.append(coords); colors.append(color)
    ax.add_collection(PolyCollection(polygons,facecolors=colors,edgecolors='none',rasterized=True))
    ax.set(xlim=(0,geometry['width']),ylim=(geometry['height'],0),aspect='equal')
    for name,x,y in geometry['labels']:
        if name in ('Houston','Dallas','Austin'):
            ax.text(x,y,name,size=7,color=INK,bbox=dict(facecolor='white',alpha=.8,edgecolor='none',pad=1))
    return [mapped[k] for k in ('system_mwh','geographic_mwh','unresolved_mwh')]


def texas7k_block_groups(ax,folder,data_dir,summary,palette):
    from statewide_outage_map import CITY_COORDS, project, region_paths

    source = summary['statewide_geography']['files']['block_group']['event_summary']
    energy = pd.read_csv(folder/source, dtype={'block_group_id':str}).set_index(
        'block_group_id', verify_integrity=True)
    unresolved = energy['mean_unserved_mwh'].get('UNASSIGNED', 0.)
    energy = energy.drop(index='UNASSIGNED', errors='ignore')
    features = json.loads((data_dir/'geography/block_groups.geojson').read_text())['features']
    ids = pd.Index([str(f['id']) for f in features])
    if not ids.is_unique or not energy.index.sort_values().equals(ids.sort_values()):
        raise ValueError('Block-group results and Texas7k boundaries must identify the same areas.')
    energy = energy.loc[ids]
    mapped = energy.mean_unserved_mwh.sum()
    system = summary['unserved_mwh']
    if not np.isclose(mapped + unresolved, system, rtol=1e-9, atol=1e-6):
        raise ValueError('Block-group energy does not reconcile with statewide unserved energy.')

    paths = []
    for feature in features:
        _, _, rings = region_paths(feature['geometry'])
        paths.append(PlotPath.make_compound_path(*(PlotPath(r,closed=True) for r in rings)))
    bands = 1 + np.searchsorted([0,10,100,1000], energy.mean_unserved_mwh)
    colors = np.asarray(palette)[np.where(energy.requested_mwh > 0,bands,0)]
    ax.add_collection(PathCollection(paths,facecolors=colors,edgecolors='none',rasterized=True))
    ax.autoscale_view()
    ax.invert_yaxis()
    ax.set_aspect('equal')
    for name,lon,lat in CITY_COORDS:
        x,y = project([(lon,lat)])[0]
        ax.text(x,y,name,size=7,color=INK,bbox=dict(facecolor='white',alpha=.8,edgecolor='none',pad=1))
    return [system,mapped,unresolved]


def service_page(pages,s,folder,data_dir=None):
    native = s.get('transmission_case') == 'Texas7k_20210804'
    no_data = 'No allocated demand' if native else 'Unmapped'
    subtitle = ('Gray marks areas with no allocated demand.' if native else 'Gray indicates unmapped territory.')
    fig=pages.page('Statewide electrical outages','Estimated unserved electrical energy allocated to Texas Census block groups. '
        'Each area shows its ensemble-mean energy shortfall over the simulation window. '+subtitle)
    ax=fig.add_axes([.10,.31,.80,.48])
    palette=['#d8d8da','#e3efec','#abd3c7','#58a99a','#147d77','#164e5a']
    labels=[no_data,'Zero','>0–10','>10–100','>100–1,000','>1,000']
    totals = texas7k_block_groups(ax,folder,data_dir,s,palette) if native else legacy_block_groups(ax,folder,palette)
    ax.axis('off')
    fig.legend([Patch(color=c) for c in palette],labels,loc='center',bbox_to_anchor=(.5,.292),
               ncol=3,frameon=False,fontsize=8,title='Unserved energy (MWh)')
    heading(fig,.206,'Mapped and unresolved energy')
    table(fig,[.08,.116,.84,.065],['System','Mapped by territory','Unresolved'],
          [[f'{number(value)} MWh' for value in totals]])
    paragraph(fig,.091,'Block-group totals include distribution and direct transmission loads.' if native
              else 'The interactive service map and its interval tables are saved alongside this PDF.')
    pages.save(fig)


SECTIONS = (
    '1  Software introduction and function',
    '2  Hazard information',
    '3  Fragility functions',
    '4  Asset damage results',
    '5  Power grid performance',
)
PROBABILITY_FIGURE = 'Facility counts by failure probability.png'
PROBABILITY_TABLE = 'facility_probability_counts.csv'
FLOOD_MODEL_NAMES = {'linear':'Linear whole-station','lognormal':'Lognormal whole-station',
                     'whole-station':'Lognormal whole-station','two-bay':'Two-bay physics-based'}
SAMPLER_NAMES = {'lhs':'Randomized Latin hypercube', 'random':'Independent random',
                 'control-variate':'Independent random with a control variate',
                 'importance':'Importance sampling', 'deterministic':'Deterministic'}


def workflow_page(pages, s, hazard):
    titles = {'flood': 'From flood depth to power outages', 'wind': 'From wind gusts to power outages',
              'intact': 'How the simulator estimates service'}
    fig = pages.page(titles[hazard],
        'The Hurricane Texas Power System Simulator assigns storm exposure to grid equipment, samples damage, and calculates how much '
        'electricity the remaining network can deliver.' if hazard != 'intact' else
        'The intact baseline estimates how much electricity the synthetic grid can deliver under the supplied '
        'demand and operating limits.', landscape=True)
    if hazard != 'intact':
        ax = fig.add_axes([.055,.17,.89,.59])
        ax.imshow(imread(ROOT/'report_figures'/f'{hazard}_workflow.png'))
        ax.axis('off')
        caption = ('The diagram uses the 2K Houston flood example to illustrate the workflow. '
                   'Section 2 gives the hazard inputs for this run, and section 3 shows its selected fragility.' if hazard == 'flood' else
                   'Study workflow. The structural wind analysis shown at the right is performed offline. '
                   'The simulator uses the resulting tower curves or supplied circuit probabilities.')
        paragraph(fig,.145,caption)
    else:
        heading(fig,.69,'From demand to delivered electricity')
        paragraph(fig,.63,'Grid inputs describe demand at each bus, generator capacity and transmission limits. '
                  'DC dispatch solves each interval separately. SCUC also schedules generator starts, stops and output across intervals.')
        heading(fig,.45,'What the results measure')
        paragraph(fig,.39,'Electrical shortfall is the power the grid cannot deliver. The simulator integrates '
                  'shortfall over time to calculate unserved energy and allocates it to supported service areas.')
    pages.save(fig)


def plot_hazard_maps(pages,path,hazard,summary):
    from matplotlib.colors import BoundaryNorm, ListedColormap
    from matplotlib.patches import Patch
    from matplotlib.transforms import Affine2D
    from matplotlib.ticker import FuncFormatter, MaxNLocator
    import matplotlib.patheffects as path_effects
    from hazard_maps import FIELDS, hazard_classes

    with np.load(path,allow_pickle=False) as archive:
        for i,meta in enumerate(json.loads(str(archive['metadata']))):
            if meta['hours']!=summary['hours'] or pd.Timestamp(meta['start_utc'])!=pd.Timestamp(summary['start_utc']):
                raise ValueError(f'The saved {hazard} map has a different time window. Supply a matching companion grid.')
            peak=archive[f'peak{i}']
            finite=np.isfinite(peak)
            vals=peak[finite]
            field=meta['field']
            title,unit=FIELDS[field]
            points=meta['kind']=='points'
            noun='locations' if points else 'cells'
            map_title='Peak water-surface elevation' if field=='water_surface_navd88_m' else f'Peak {title.lower()}'
            fig=pages.page(map_title+' across the '+('source locations' if points else 'hazard grid'),
                f'Each color gives the highest available {title.lower()} at that location during the {meta["hours"]}-hour run. '
                'Gray marks areas without a valid measurement.')
            if not len(vals):
                paragraph(fig,.72,'The source grid contains no finite values in the simulation window. '
                          'The entire footprint is missing data.')
                pages.save(fig)
                continue
            cuts,labels,palette=hazard_classes(field,vals)
            missing='#d4d7d6'
            cmap=ListedColormap([missing,*palette])
            norm=BoundaryNorm(np.arange(cmap.N+1)-.5,cmap.N)
            codes=np.zeros(peak.shape,'uint8')
            codes[finite]=1+np.searchsorted(cuts,vals,side='left')
            ax=fig.add_axes([.145,.398,.73,.385],facecolor=missing)
            if meta['kind']=='raster':
                a,b,c,d,e,f=meta['affine']
                height,width=peak.shape
                affine=Affine2D.from_values(a,d,b,e,c,f)
                ax.imshow(codes,extent=(0,width,height,0),origin='upper',interpolation='none',
                          transform=affine+ax.transData,cmap=cmap,norm=norm)
                corners=affine.transform([(0,0),(width,0),(0,height),(width,height)])
                ax.set_xlim(min(corners[:,0]),max(corners[:,0]))
                ax.set_ylim(min(corners[:,1]),max(corners[:,1]))
            else:
                x,y=archive[f'x{i}'],archive[f'y{i}']
                if points:
                    ax.scatter(x,y,c=codes,cmap=cmap,norm=norm,s=18,linewidths=0,zorder=2)
                else:
                    from hazard_maps import cell_edges
                    ax.pcolormesh(cell_edges(x),cell_edges(y),codes,cmap=cmap,norm=norm,
                                  shading='flat',rasterized=True)
                ax.autoscale_view()
            geographic=meta['crs']=='EPSG:4326' or meta.get('axis_unit')=='degrees'
            ax.set_aspect(1/max(.1,np.cos(np.deg2rad(np.mean(ax.get_ylim())))) if geographic else 'equal')
            ax.set_autoscale_on(False)
            outline=archive[f'outline{i}']
            ax.plot(outline[:,0],outline[:,1],c='#626c70',lw=.55,zorder=3)
            xmin,xmax=ax.get_xlim()
            ymin,ymax=ax.get_ylim()
            placed=[]
            for name,(x,y) in zip(meta['cities'],archive[f'cities{i}']):
                nx,ny=(x-xmin)/(xmax-xmin),(y-ymin)/(ymax-ymin)
                if .04<nx<.86 and .04<ny<.94 and all(abs(ny-oy)>.065 or abs(nx-ox)>.23 for ox,oy in placed):
                    placed.append((nx,ny))
                    ax.plot(x,y,'o',ms=2.7,c='#233a42')
                    txt=ax.annotate(name,(x,y),xytext=(3,1.5),textcoords='offset points',fontsize=7.5,clip_on=True)
                    txt.set_path_effects([path_effects.withStroke(linewidth=2.2,foreground='white')])
            if geographic:
                ax.set(xlabel='Longitude (°)',ylabel='Latitude (°)')
            elif meta.get('axis_unit') in ('metre','meter'):
                km=FuncFormatter(lambda v,_:f'{v/1000:,.0f}')
                ax.xaxis.set_major_formatter(km)
                ax.yaxis.set_major_formatter(km)
                ax.set(xlabel='Easting (km)',ylabel='Northing (km)')
            else:
                ax.set(xlabel=f"Easting ({meta.get('axis_unit','map units')})",ylabel=f"Northing ({meta.get('axis_unit','map units')})")
            ax.xaxis.set_major_locator(MaxNLocator(5))
            ax.yaxis.set_major_locator(MaxNLocator(5))
            ax.tick_params(labelsize=8)
            fig.legend([Patch(facecolor=c,edgecolor='#889595',linewidth=.35) for c in [*palette,missing]],
                       [*labels,'No data'],loc='center',bbox_to_anchor=(.5,.305),ncol=4,frameon=False,fontsize=8,
                       title=f'{title} ({unit})',title_fontsize=9)
            heading(fig,.231, 'Peak values across all valid '+noun)
            table(fig,[.08,.145,.84,.065],[noun.capitalize(),'Mean','Median','95th percentile','Maximum'],
                  [[f'{len(vals):,}',*[f'{v:.2f} {unit}' for v in [np.mean(vals,dtype=float),*np.percentile(vals,[50,95]),vals.max()]]]])
            note=f'{meta["snapshots"]} source snapshots. '
            if meta['kind']=='raster' and meta.get('axis_unit') in ('metre','meter'):
                note+=f'Cell spacing {np.hypot(a,d):g} × {np.hypot(b,e):g} m. '
            if field=='depth_m':
                note+=f'{(vals>1).sum():,} {noun} exceeded 1 m. '
            note+='Source: '+(meta.get('source_note') or meta['source']).rstrip('.')+'.'
            paragraph(fig,.122,note)
            pages.save(fig)


def hazard_page(pages,s,rows,stations,circuits,data_dir,folder,maps):
    for hazard,path in maps.items():
        plot_hazard_maps(pages,path,hazard,s)
    inputs = s.get('hazard_inputs', {})
    start = pd.Timestamp(s['start_utc'])
    end = start + pd.Timedelta(hours=s['hours'])
    fig = pages.page('Storm inputs and study window',
        f'{start:%d %b %Y, %H:%M} to {end:%d %b %Y, %H:%M} UTC. ' +
        ('SCUC uses DC flows and schedules generator commitment, output and ramping across intervals.'
         if s['model']=='scuc' else 'DC dispatch gives a fast approximation of deliverable power by solving each interval independently.'))
    def filename(key):
        return '\n'.join(textwrap.wrap(inputs.get(key) or 'None applied', 54))
    with np.load(folder/'grid_results.npz') as grid:
        buses, generators = len(grid['bus_ids']), grid['generator_mw'].shape[1]
    branches = len(pd.read_csv(data_dir/'lines.csv',usecols=['circuit']))
    model_label = f"{s['model'].upper()} / {s['solver']}"
    if s['model']=='scuc':
        security = s.get('scuc_security',{})
        if security.get('mode')=='n-1':
            model_label += f" / N−1 / {security['response_minutes']:g}-minute reserve"
        else:
            model_label += ' / base-case limits'
    settings = [['Scenario',s['case'].capitalize()],['Power model and solver',model_label],
                ['Electrical network',f'{buses:,} buses / {generators:,} generators / {branches:,} branches'],
                ['Time steps',f"{len(rows)} intervals of {rows.duration_h.iloc[0]*60:g} minutes"],['Damage histories',str(s['realizations'])],
                ['Flood input',filename('flood')],['Wind input',filename('wind')]]
    if s.get('sampling_method') in SAMPLER_NAMES:
        settings.insert(5,['Damage sampling',SAMPLER_NAMES[s['sampling_method']]])
    table(fig,[.08,.49,.84,.28],['Run setting','Value'],settings,[.35,.65])
    y = .435
    audit = inputs.get('assignment',{})
    if stations is not None:
        fa = audit.get('flood',{})
        name = fa.get('field','prepared hourly station depths')
        paragraph(fig,y, f"The model assigns a depth to {len(stations):,} synthetic substations using {name}. "
                  f"The maximum assigned depth during the run was {stations.peak_depth_m.max():.3f} m above ground.")
        y -= .115
    if circuits is not None:
        wa = audit.get('wind',{})
        if 'sampled_positions' in wa:
            peak = wa.get('peak_assigned_speed_mps',wa.get('peak_assigned_gust_mps'))
            intensity = '10 m mean wind speed' if wa.get('wind_intensity')=='mean-10m' else 'gust proxy'
            note = (f"Wind assignment sampled {wa['sampled_positions']:,} modeled tower positions across "
                    f"{wa['snapshots']} snapshots. Direction treatment was {wa['angle_method']}.")
            if peak is not None:
                note += f" The maximum assigned {intensity} was {peak:.1f} m/s."
            note += f" The largest count outside coverage in one snapshot was {wa['max_outside_coverage']:,}."
        else:
            note = (f"Wind input supplies cumulative circuit failure probabilities. {len(circuits):,} circuits "
                    "are assessed. Gust speeds and wind directions cannot be inferred from those probabilities.")
            if 'snapshots' in wa:
                note += f" The input supplied {wa['snapshots']} snapshots in the simulation window."
        paragraph(fig,y,note)
        y -= .14
    if not inputs:
        paragraph(fig,y,'The baseline uses the supplied network and demand with all hazard-related failures disabled.')
    else:
        missing=[h for h in ('flood','wind') if inputs.get(h) and h not in maps]
        if missing:
            paragraph(fig,y,'Only equipment-level inputs were saved for '+', '.join(missing)+
                      '. Supply the corresponding geographic grid to map the full hazard footprint.')
        else:
            paragraph(fig,y,'A draw is one possible history of equipment failures under the supplied storm. '
                      'Failures persist throughout that history. The electrical model solves each realized grid state.')
    pages.save(fig)

    if stations is None:
        return
    peak = stations.peak_depth_m
    fig = pages.page('Water depth at assessed substations',
        'Peak depth is the highest hourly water depth above ground at each assessed station during the run.')
    locations = data_dir/'station_locations.csv'
    xy = pd.read_csv(locations).set_index('station_id').reindex(stations.index) if locations.is_file() else None
    if xy is not None and xy[['longitude','latitude']].notna().all().all():
        order = np.argsort(peak.to_numpy())
        ax = axis(fig,[.15,.44,.65,.34],'Latitude (°)')
        dots = ax.scatter(xy.longitude.iloc[order],xy.latitude.iloc[order],c=peak.iloc[order],
                          vmin=0,vmax=max(.01,peak.max()),cmap='viridis',s=22,linewidths=.3,edgecolors='white')
        ax.set_aspect(1/max(.05,np.cos(np.deg2rad(xy.latitude.mean()))))
        ax.set_xlabel('Longitude (°)')
        fig.colorbar(dots,cax=fig.add_axes([.84,.46,.018,.30])).set_label('Peak depth (m)')
    else:
        ax = axis(fig,[.15,.44,.72,.34],'Number of stations')
        ax.hist(peak,bins=15,color=TEAL)
        ax.set_xlabel('Peak water depth (m)')
    heading(fig,.345,'Station peak depths')
    table(fig,[.08,.239,.84,.075],['Mean','Median','95th percentile','Maximum'],
          [[f'{v:.3f} m' for v in (peak.mean(),peak.median(),peak.quantile(.95),peak.max())]])
    paragraph(fig,.205,f'{(peak>.30).sum()} stations exceeded 0.30 m. {(peak>1).sum()} exceeded 1.00 m. '
              'These counts describe the sampled stations. A flood map’s cell size describes its spatial resolution.')
    pages.save(fig)


def station_fragility(pages,s,stations,data_dir):
    from simulation_inputs import station_probabilities
    from simulation_inputs import station_inventory
    targets = station_inventory(data_dir,s.get('equipment_design')).loc[stations.index,'target_m'].to_numpy()
    model = s['fragility']
    two_bay = model == 'two-bay'
    fig = pages.page('Flood fragility of substations',
        'The curve gives the probability of complete station loss at a given peak water depth. '
        'A disconnected station loses access to its attached buses, loads, generators and lines.')
    ax = axis(fig,[.145,.46,.73,.31],'Complete station-loss probability (%)')
    depth = np.linspace(0,max(3.,min(8.,targets.max()+1)),201)
    _,p = station_probabilities(data_dir,s['fragility'],depth[:,None],targets,s.get('whole_station_upper_beta',0.4),s.get('whole_station_median',1.2),s.get('whole_station_lower_beta',0.4))
    ax.plot(depth,100*p.mean(axis=1),color=TEAL,lw=2.2,label='Selected model, inventory mean')
    if two_bay and (targets>0).any():
        ax.plot(depth,100*p[:,targets>0].mean(axis=1),color=ORANGE,ls='--',label='Stations with assigned protection')
    ax.set(xlabel='Peak water depth above local ground (m)',ylim=(0,102),xlim=(0,depth[-1]))
    ax.legend(frameon=False,fontsize=8)
    name = FLOOD_MODEL_NAMES[model]
    heading(fig,.36,name+' flood fragility')
    if two_bay:
        rule = ('Each bay has dedicated controls. The station loses service when both bays fail. For each bay the model combines control-room, panel, transformer and electrical-clearance failures. The two bays have independent failure thresholds conditional on water depth.')
        detail = (f'{(targets>0).sum()} of {len(targets)} stations have a positive protection target. '
                  "Ou’s lab at the University of Florida is developing and calibrating this model.")
    elif model == 'linear':
        rule = ('The probability of complete loss is zero through 0.20 m, rises linearly to '
                '50% at 1.60 m and reaches 100% at 3.00 m. It stays at 100% above 3.00 m.')
        detail = 'The project reconstructed the high-voltage station curve from Figure 3 of Asaridis et al. (2025).'
    else:
        rule = (f"One threshold governs the entire station. The median depth is {s.get('whole_station_median',1.2):.2f} m "
                f"and log dispersion of {s.get('whole_station_lower_beta',0.4):.2f} below the median and {s.get('whole_station_upper_beta',0.4):.2f} above it. At the median the probability of complete loss is 50%.")
        detail = 'The model follows the whole-station relationship in Tiwari and Wang (2025).'
    paragraph(fig,.315,rule)
    paragraph(fig,.205,detail+' The model evaluates the running peak depth, including any configured pre-window peak.')
    pages.save(fig)


def wind_fragility(pages,s,data_dir):
    from hazard_assignment import wind_fragility_curves, ANGLES
    prepared = 'sampled_positions' not in s.get('hazard_inputs',{}).get('assignment',{}).get('wind',{})
    fig = pages.page('Wind fragility of transmission lines',
        'Wind direction and local corridor bearing determine the angle of attack at each modeled tower. '
        'The five curves relate tower failure probability to mean wind speed at 10 m above ground.')
    path = data_dir/'wind_fragility.csv'
    ax = axis(fig,[.14,.45,.74,.32],'Tower failure probability (%)')
    if path.exists():
        speeds, curves = wind_fragility_curves(path)
        for i,(angle,color,style) in enumerate(zip(ANGLES,[INK,TEAL,ORANGE,'#7375a2','#87802c'],['-','--','-.',':','-'])):
            ax.plot(speeds,100*curves[:,i],color=color,ls=style,lw=1.8,label=f'{angle}°')
        ax.legend(frameon=False,ncol=5,fontsize=8,loc='lower right')
        ax.set(xlabel='Mean wind speed at 10 m (m/s)',xlim=(speeds[0],speeds[-1]),ylim=(0,103))
    else:
        ax.axis('off')
        ax.text(.5,.5,'No tower fragility table supplied in this grid inventory.',ha='center')
    heading(fig,.35,'From tower failure to circuit failure')
    wind_audit = s.get('hazard_inputs',{}).get('assignment',{}).get('wind',{})
    if prepared:
        timing = 'Prepared probabilities apply at the first eligible dispatch start and persist through gaps.'
    elif wind_audit.get('dispatch_alignment') == 'first dispatch start at or after observation':
        timing = 'Each dispatch start uses wind observations available through that time.'
    else:
        timing = 'Each three-hour wind block supplies a single exposure.'
    paragraph(fig,.31,'For geographic wind inputs, each tower uses the highest failure probability in its three-hour block. '
              'Circuit survival multiplies tower survival across the circuit and across blocks. '+timing)
    if s.get('wind_rule')=='threshold-0.5':
        rule = 'A circuit becomes unavailable when its cumulative probability first reaches 0.5.'
        detail = ('Every flood draw shares this circuit history.' if s['case']=='combined'
                  else 'This wind run has one deterministic circuit history.')
        paragraph(fig,.185,rule+' '+detail)
    else:
        if prepared:
            detail = 'This run uses supplied circuit probabilities. The tower curves illustrate the geographic-input method.'
        elif wind_audit.get('wind_intensity')=='mean-10m':
            detail = 'This run uses the product’s mean wind speed at 10 m.'
        else:
            detail = 'This run applies the supplied gust as a proxy for 10 m mean wind speed.'
        paragraph(fig,.185,detail+' A circuit fails when its cumulative probability exceeds its fixed draw threshold.')
    pages.save(fig)


def report_weights(draws, summary):
    if summary.get('sampling_method') != 'importance':
        return None
    if 'normalized_weight' not in draws:
        raise ValueError('Importance-sampling results require normalized_weight in draw_totals.csv.')
    weights = draws.normalized_weight.to_numpy(dtype=float)
    if not np.isfinite(weights).all() or np.any(weights < 0) or not np.isclose(weights.sum(),1):
        raise ValueError('Importance weights must be finite, nonnegative and normalized.')
    return weights / weights.sum()


def outage_distribution(traces, draw_ids, weights, metric='unserved_mw'):
    """Use draw IDs to align likelihood weights to interval shortfalls."""
    by_draw = traces.pivot(index='start_hour',columns='draw',values=metric)
    if set(draw_ids)!=set(by_draw.columns) or not draw_ids.is_unique:
        raise ValueError('Draw identifiers differ between interval results and draw totals.')
    power = by_draw.loc[:,draw_ids].to_numpy(dtype=float)
    if not np.isfinite(power).all():
        raise ValueError('Every dispatch interval needs one finite shortfall per draw.')
    if weights is None:
        lower, upper = np.quantile(power,[.05,.95],axis=1)
    else:
        # Invert the weighted empirical CDF for each dispatch interval.
        order = np.argsort(power,axis=1)
        cumulative = np.cumsum(weights[order],axis=1)
        sorted_power = np.take_along_axis(power,order,axis=1)
        i = np.arange(len(power))
        lower = sorted_power[i,(cumulative < .05).sum(axis=1)]
        upper = sorted_power[i,(cumulative < .95).sum(axis=1)]
    return pd.DataFrame(dict(mean=np.average(power,weights=weights,axis=1), minimum=power.min(axis=1),
                             maximum=power.max(axis=1), lower=lower, upper=upper),index=by_draw.index)


def failure_probability_counts(groups,wind_audit=None):
    """Count distinct assessed facilities using their saved model probabilities."""
    counts = {name:count_by_probability(data.final_loss_probability,name) for name,data,_ in groups}
    if wind_audit and 'support_failure_probability_counts' in wind_audit:
        supports = wind_audit['support_failure_probability_counts']
        if (set(supports)!=set(BAND_LABELS) or any(type(n) is not int or n<0 for n in supports.values())
                or sum(supports.values())!=wind_audit['sampled_positions']):
            raise ValueError('Tower probability counts do not match the assessed support inventory.')
        counts['Modeled towers'] = [supports[label] for label in BAND_LABELS]
    return pd.DataFrame(counts,index=pd.Index(BAND_LABELS,name='failure_probability'))


def draw_probability_bars(fig,counts):
    positive = counts.iloc[1:]
    ax = axis(fig,[.136,.548,.776,.183],'Number of facilities')
    x = np.arange(len(positive))
    width = .72/len(counts.columns)
    palette = {'Substations':TEAL,'Wind circuits':ORANGE,'Modeled towers':'#45577e'}
    for i,name in enumerate(counts):
        offset = (i-(len(counts.columns)-1)/2)*width
        bars = ax.bar(x+offset,positive[name],width*.9,color=palette[name],label=name)
        ax.bar_label(bars,labels=[f'{n:,}' for n in positive[name]],padding=3,color=INK,
                     fontsize=7 if len(counts.columns)>2 else 9)
    ax.set_ylim(0,max(1,positive.to_numpy().max()*1.22))
    ax.set_xlim(-.55,len(x)-.45)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=4,integer=True))
    ax.yaxis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))
    ax.set_xticks(x,positive.index)
    ax.set_xlabel('Modeled failure probability',fontsize=9,labelpad=6)
    if len(counts.columns)>1:
        ax.legend(loc='lower center',bbox_to_anchor=(.5,1.02),ncol=len(counts.columns),frameon=False)
    for i,name in enumerate(counts):
        zero = counts[name].iloc[0]
        fig.text(.09,.478-.023*i,
                 f'{name}   {counts[name].sum():,} assessed  ·  {positive[name].sum():,} with positive probability  ·  {zero:,} at zero',
                 size=9,color=INK)


def damage_page(pages,groups,draws,s,stage,weights=None):
    if not groups:
        fig = pages.page('Asset damage in the intact baseline',
                         'The intact baseline applies no hazard. Modeled hazard-related equipment failures are zero.')
        pages.save(fig)
        return
    counts = failure_probability_counts(groups,s.get('hazard_inputs',{}).get('assignment',{}).get('wind'))
    description = []
    if 'Substations' in counts:
        model = FLOOD_MODEL_NAMES[s['fragility']].lower()
        description.append(f'Flood uses {model} fragility for complete station failure over the study window.')
    if 'Wind circuits' in counts:
        description.append('Wind uses cumulative failure probabilities at the final dispatch.')
    fig = pages.page('Facilities by failure probability',' '.join(description))
    start = pd.Timestamp(s['start_utc'])
    end = start+pd.Timedelta(hours=s['hours'])
    case = 'Texas7k  ·  ' if s.get('transmission_case')=='Texas7k_20210804' else ''
    fig.text(.08,.789,f"{case}{s['case'].capitalize()}  ·  {start:%d %b %Y, %H:%M} – {end:%d %b %Y, %H:%M} UTC",
             fontsize=9,color=GRAY)
    draw_probability_bars(fig,counts)
    # Export the same chart seen in the PDF, above the separate draw statistics.
    w,h = fig.get_size_inches()
    fig.savefig(stage/PROBABILITY_FIGURE,dpi=180,bbox_inches=Bbox.from_extents(0,.41*h,w,.936*h))
    counts.to_csv(stage/PROBABILITY_TABLE)
    heading(fig,.38,'How many assets had failed by the last dispatch?')
    summaries=[]
    for name,data,col in groups:
        v=draws[col]
        model_prob = data.get('last_dispatch_loss_probability',data.final_loss_probability)
        sample_fraction = data.get('last_dispatch_draw_fraction',data.observed_draw_fraction)
        model_count = ((model_prob>=.5).sum() if col=='final_failed_lines' and s.get('wind_rule')=='threshold-0.5'
                       else model_prob.sum())
        summaries.append([name,number(model_count),number(np.average(v,weights=weights)),str(int(v.min())),
                          str(int(v.max())),str(int((sample_fraction>0).sum()))])
    mean_label = 'Weighted mean' if weights is not None and len(draws)>1 else 'Mean'
    table(fig,[.08,.267,.84,.083],['Asset','Model sum',mean_label,'Min','Max','Ever failed'],summaries,
          [.21,.165,.215,.105,.105,.20])
    model_note = ('For fixed wind, model sum counts circuits reaching 0.5. For sampled damage it sums failure probabilities.'
                  if s.get('wind_rule')=='threshold-0.5' else 'Model sum adds the facility failure probabilities.')
    paragraph(fig,.235,model_note+' Minimum and maximum refer to sampled draws. '
              'Ever failed counts distinct facilities lost in at least one draw.')
    control = s.get('control_variate',{}).get('time_average_damaged_facilities')
    if control:
        paragraph(fig,.164,f'The time-averaged damaged facility count was {number(control["raw_mean"])} across the draws '
                  f'and {number(control["adjusted_mean"])} with the control variate. Estimated standard errors were '
                  f'{number(control["raw_standard_error"])} and {number(control["adjusted_standard_error"])} facilities, respectively.')
    extra=s.get('expected_one_bay_stations')
    if extra is not None:
        paragraph(fig,.095,f'Under the two-bay model, an expected {number(extra)} additional stations had exactly one failed bay.')
    pages.save(fig)
    return counts



def houston_customer_page(pages, folder, data_dir, rows, stage):
    from houston_customer_report import customer_intervals, matched_doe_reports, DOE_ARCHIVE, HARC_SOURCE
    from matplotlib.dates import AutoDateLocator, DateFormatter

    intervals = customer_intervals(folder, data_dir, rows)
    if intervals is None:
        return
    matches = matched_doe_reports(intervals)
    intervals.to_csv(stage/'Houston customer outages by interval.csv', index=False)
    matches.to_csv(stage/'DOE CenterPoint customer outage comparison.csv', index=False)

    fig = pages.page('Houston customer outages',
                     'Estimated customer accounts without power across 198 Houston-area ZIP codes, compared with '
                     'CenterPoint outages reported by the U.S. Department of Energy during the run window.')
    ax = axis(fig, [.15,.60,.75,.19], 'Customer accounts out')
    start, end = intervals.start_houston.iloc[0], intervals.end_houston.iloc[-1]
    times = [*intervals.start_houston, end]
    values = intervals.estimated_customers_out.to_numpy()
    ax.step(times, np.r_[values, values[-1]], where='post', color=TEAL, lw=1.9, label='Simulation estimate')
    if not matches.empty:
        ax.scatter(matches.snapshot_houston, matches.reported_customers_out, color=ORANGE, s=23, marker='D',
                   zorder=4, label='CenterPoint reported by DOE')
    ax.set_xlim(start, end)
    ax.set_ylim(bottom=0, top=max(1, ax.get_ylim()[1]))
    ax.yaxis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))
    ax.xaxis.set_major_locator(AutoDateLocator(tz=start.tz, minticks=3, maxticks=6))
    ax.xaxis.set_major_formatter(DateFormatter('%b %d\n%H:%M', tz=start.tz))
    ax.set_xlabel('Houston local time', fontsize=9)
    ax.legend(frameon=False, fontsize=8)
    heading(fig,.505,'CenterPoint reports within the simulated period')
    if len(matches):
        def count(value):
            return f'{value:,.0f}' if pd.notna(value) else 'Unavailable'
        cells = [[f'#{r.report_number}', r.snapshot_houston.strftime('%b %d, %H:%M %Z'),
                  f'{r.reported_customers_out:,}', count(r.estimated_customers_out), count(r.estimated_minus_reported)]
                 for r in matches.itertuples()]
        height = .019 * (len(cells) + 1)
        t = table(fig, [.08,.479-height,.84,height], ['DOE report','Houston time','Reported','Estimated','Est. − reported'],
                  cells, [.15,.29,.17,.18,.21])
        for i, url in enumerate(matches.source_url, start=1):
            t[i, 0].get_text().set_url(url)
    else:
        paragraph(fig,.46,'No bundled DOE CenterPoint snapshot falls inside this run. The reference series spans '
                  'August 26 through September 1, 2017.')
    paragraph(fig,.16,'Each ZIP’s modeled share of demand unserved is multiplied by its 2017 customer count. '
              'The estimates use total electrical shortfall in each dispatch interval. DOE reports count customers '
              'interrupted across CenterPoint’s territory from all storm causes, including distribution outages.')
    fig.text(.08,.085,'DOE Harvey situation reports', url=DOE_ARCHIVE, color=TEAL, size=8.5)
    fig.text(.48,.085,'HARC / CenterPoint ZIP account data', url=HARC_SOURCE, color=TEAL, size=8.5)
    pages.save(fig)


def performance_page(pages,s,rows,draws,traces,weights=None):
    if 'flood_attribution' in s:
        reference = s['flood_attribution']['reference']
        fig = pages.page('Flood-attributable unserved power',
            f'Each draw is compared with its matched reference ({reference}). Both schedules use damage known at each dispatch.')
        stats = outage_distribution(traces,draws.index,weights,'flood_attributable_mw')
        hours = np.r_[stats.index,s['hours']]
        ax = axis(fig,[.13,.50,.77,.31],'Change in unserved power (MW)')
        ax.axhline(0,color=GRAY,lw=.8)
        if len(draws)>1:
            ax.fill_between(hours,np.r_[stats.lower,stats.lower.iloc[-1]],np.r_[stats.upper,stats.upper.iloc[-1]],
                            step='post',color=LIGHT,label='5th–95th percentile across draws')
        ax.step(hours,np.r_[stats['mean'],stats['mean'].iloc[-1]],where='post',color=TEAL,lw=2,
                label='Mean' if len(draws)>1 else 'Selected draw')
        ax.set(xlim=(0,s['hours']),xlabel='Hours since start')
        ax.legend(frameon=False,fontsize=8)
        heading(fig,.38,'Mean energy across draws')
        table(fig,[.08,.20,.84,.14],['Dispatch result','MWh'],
              [['Total unserved',number(rows.unserved_mwh.sum())],
               ['Flood-free reference',number(rows.flood_free_unserved_mwh.sum())],
               ['Flood-attributable change',number(rows.flood_attributable_mwh.sum())]],[.68,.32])
        paragraph(fig,.12,'Before the first flood failure in a draw, its change is exactly zero. Negative values indicate less shedding than in its paired reference.')
        pages.save(fig)
    fig = pages.page('Unserved power and energy',
        'Unserved power (MW) is the demand the grid cannot deliver in an interval. Unserved energy (MWh) '
        'adds up that shortfall over the entire simulation.')
    by_hour = outage_distribution(traces,draws.index,weights)
    weighted = weights is not None and len(draws)>1
    end = np.r_[by_hour.index,s['hours']]
    def extend(series):
        return np.r_[series,series.iloc[-1]]
    ax = axis(fig,[.145,.575,.74,.205],'Unserved power (MW)')
    if len(draws)>1:
        ax.fill_between(end,extend(by_hour.minimum),extend(by_hour.maximum),step='post',color='#e1e9eb',label='Sample range')
        ax.fill_between(end,extend(by_hour.lower),extend(by_hour.upper),step='post',color=LIGHT,
                        label='Weighted 5th–95th percentile' if weighted else '5th–95th percentile')
    mean_label = 'Weighted mean' if weighted else ('Single history' if len(draws)==1 else 'Mean')
    ax.step(end,extend(by_hour['mean']),where='post',color=TEAL,lw=2,label=mean_label)
    ax.set(xlim=(0,s['hours']),ylim=(0,max(1,1.1*by_hour.maximum.max())),xlabel='Hours since start')
    ax.legend(frameon=False,fontsize=8)
    heading(fig,.486,'Results across damage histories')
    metrics = [('Total unserved energy (MWh)',draws.unserved_mwh),
               ('Average unserved power (MW)',draws.unserved_mwh/s['hours']),
               ('Peak unserved power (MW)',draws.peak_unserved_mw)]
    table(fig,[.08,.297,.84,.155],['Metric per draw',mean_label,'Sample min','Sample max'],
          [[name,number(np.average(x,weights=weights)),number(x.min()),number(x.max())] for name,x in metrics],[.39,.21,.20,.20])
    energy = rows.unserved_mwh.sum()
    requested = (rows.demand_mw*rows.duration_h).sum()
    fraction = f'{100*energy/requested:.3f}%' if requested else 'undefined (zero demand)'
    paragraph(fig,.255,f'Mean system shortfall was {number(energy)} MWh out of {number(requested)} MWh requested. '
              f'The unserved share was {fraction}. The peak of the mean curve was {number(by_hour["mean"].max())} MW.')
    paragraph(fig,.181,f'Demand at flood-disconnected stations accounted for {number(rows.direct_station_mwh.sum())} '
              f'MWh of mean unserved energy. Shortfall elsewhere accounted for {number(rows.additional_mwh.sum())} MWh. '
              'Statewide outages are measured as electrical shortfall.')
    if weighted:
        paragraph(fig,.105,'Normalized likelihood ratios determine the mean and percentiles. '
                  'The shaded percentile band describes variation in outage across damage histories.')
    elif s.get('draw') is not None:
        paragraph(fig,.105,'This diagnostic reports the electrical outcome of the selected draw.')
    pages.save(fig)


def houston_results(folder,s,rows,data_dir):
    if s.get('transmission_case') == 'Texas7k_20210804':
        # Daily feeder-service rows split dispatch intervals at Houston midnight.
        daily = pd.read_csv(folder/'Houston ZIP feeder service.csv',dtype={'zip':str})
        summary = daily.groupby('zip')[['requested_mwh','unserved_mwh']].sum()
        summary = summary.loc[summary.requested_mwh > 0].copy()
        summary['unserved_pct'] = 100 * summary.unserved_mwh / summary.requested_mwh
        daily = daily.rename(columns={'transferred_customer_outage_pct':'estimated_customer_outage_pct'})
        return zip_customer_statistics(summary,daily)

    from houston_flood_estimator import zip_weights
    buses = pd.read_csv(data_dir/'buses.csv').set_index('bus')
    with np.load(folder/'grid_results.npz') as grid:
        buses = buses.loc[grid['bus_ids']].reset_index()
        energy_per_bus = rows.duration_h.to_numpy() @ grid['unserved_mw']
    zips,weights,_ = zip_weights(buses, [])
    requested_total = (rows.demand_mw * rows.duration_h).sum()
    if buses.base_mw.sum()>0:
        demand_per_bus = buses.base_mw.to_numpy() * requested_total / buses.base_mw.sum()
    else:
        demand_per_bus = np.zeros(len(buses))
    requested = weights @ demand_per_bus
    lost = weights @ energy_per_bus
    supported = requested > 0
    summary = pd.DataFrame({'zip':zips[supported].astype(str),'requested_mwh':requested[supported],
                            'unserved_mwh':lost[supported],'unserved_pct':100*lost[supported]/requested[supported]}).set_index('zip')
    current = pd.DataFrame()
    if s.get('zip_estimates') == 'Houston ZIP outage estimates.csv':
        current = pd.read_csv(folder/s['zip_estimates'],dtype={'zip':str})
        if 'houston_date' not in current:
            current['houston_date'] = '2017-08-27'
            current['hours_covered'] = 19
    return zip_customer_statistics(summary,current)


def zip_customer_statistics(summary,current):
    stats = pd.DataFrame()
    if not current.empty and 'estimated_customer_outage_pct' in current:
        stats = current.groupby('houston_date').agg(mean_rate=('estimated_customer_outage_pct','mean'),
            hours=('hours_covered','first'),zips=('zip','nunique'),above_five=('estimated_customer_outage_pct',lambda x:(x>=5).sum()))
        date = stats.mean_rate.idxmax()
        selected = current.loc[current.houston_date.eq(date)].set_index('zip')
        summary['estimated_customer_outage_pct'] = selected.estimated_customer_outage_pct
        summary['customer_estimate_local_date'] = date
    return summary.sort_index(),stats


def zip_map(pages,results,stats,*,feeder_service=False,transferred_fit=False):
    have_rates = not stats.empty
    fig = pages.page('Houston outages by ZIP code',
        'Customer outage estimates give the percentage of accounts without power. Electrical outage estimates '
        'give the percentage of requested energy the transmission grid could not deliver.')
    if results.empty:
        paragraph(fig,.72,'Houston ZIPs received no allocated demand in this window. A percentage is undefined.')
        pages.save(fig)
        return
    if have_rates:
        date = stats.mean_rate.idxmax()
        row = stats.loc[date]
        values = results.estimated_customer_outage_pct
        title = f'Estimated customer outages • {date} • {int(row.hours)} hours (Houston time)'
    else:
        values = results.unserved_pct
        title = 'Estimated electrical energy unserved • full run'
    ax = fig.add_axes([.10,.387,.80,.37])
    shapes = json.loads((ROOT/'geography/houston_zip_boundaries.geojson').read_text())['features']
    colors=['#d7dadb','#e9f2ee','#b5ddd2','#64b6a8','#187e77','#184651']
    ranges=['No estimate','Zero','>0–1%','>1–5%','>5–20%','>20%']
    for shape in shapes:
        val = values.get(shape['properties']['zip'],np.nan)
        color = colors[0 if pd.isna(val) else 1+np.searchsorted([0,1,5,20],val)]
        geom=shape['geometry']
        polys=geom['coordinates'] if geom['type']=='MultiPolygon' else [geom['coordinates']]
        for poly in polys:
            rings=[PlotPath(np.asarray(ring),closed=True) for ring in poly]
            ax.add_patch(PathPatch(PlotPath.make_compound_path(*rings),facecolor=color,edgecolor='white',lw=.26))
    ax.autoscale_view()
    ax.set_aspect(1/np.cos(np.deg2rad(29.75)))
    ax.axis('off')
    ax.set_title(title,fontsize=10,color=INK)
    fig.legend([Patch(color=c) for c in colors],ranges,loc='center',bbox_to_anchor=(.5,.348),
               ncol=3,frameon=False,fontsize=8)
    heading(fig,.275,'ZIP results for this run')
    if have_rates:
        paragraph(fig,.244,f'{date} had the highest mean customer estimate across the available local dates. '
                  f'The unweighted mean was {row.mean_rate:.2f}% across {int(row.zips)} ZIPs. '
                  f'{int(row.above_five)} ZIPs reached 5%. The following tables list individual ZIP results.')
    else:
        paragraph(fig,.244,'The map and following tables show each ZIP’s electrical shortfall from the current simulation.')
    geography_note = ('ZIP electrical losses cover modeled distribution-feeder demand. ' if feeder_service else '')
    if transferred_fit:
        geography_note += 'Customer estimates use coefficients transferred from the 2,000-bus model. '
    paragraph(fig,.17,geography_note+'Boundaries supplied by Houston Advanced Research Center and CenterPoint Energy. '
              'Detailed results appear in Houston ZIP electrical outages.csv.')
    pages.save(fig)

    if len(stats)>1:
        fig=pages.page('Houston customer outages over time','Each ZIP receives equal weight in the mean. '
                       'Partial days use the hours of the simulation that fall on the Houston local date.')
        ax=axis(fig,[.145,.51,.73,.25],'Mean estimated customer outages (%)')
        ax.bar(np.arange(len(stats)),stats.mean_rate,color=TEAL)
        ticks=np.unique(np.linspace(0,len(stats)-1,min(8,len(stats))).astype(int))
        ax.set_xticks(ticks,[str(stats.index[i])[5:] for i in ticks])
        ax.set(xlabel='Houston local date (month-day)',ylim=(0,max(1,stats.mean_rate.max()*1.15)))
        heading(fig,.42,'Day with the highest mean ZIP outage rate')
        table(fig,[.08,.30,.84,.08],['Date','Hours','ZIPs','Mean rate','ZIPs ≥5%'],
              [[date,int(row.hours),int(row.zips),f'{row.mean_rate:.2f}%',int(row.above_five)]])
        paragraph(fig,.25,'The daily customer estimator combines ensemble-mean electrical shortfall with station '
                  'flood depth and uses coefficients fitted to Houston outage reports. The ZIP CSV gives the individual '
                  'rate for each eligible ZIP on each date.')
        pages.save(fig)

    # Each page contains 3 groups read from top to bottom, ordered by ZIP code.
    page_size=90
    for first in range(0,len(results),page_size):
        part=results.iloc[first:first+page_size]
        demand_label = 'requested feeder energy' if feeder_service else 'requested energy'
        note=f'Grid loss is percent of {demand_label} unserved over the entire run.'
        if have_rates:
            note += f' Customers is the estimated percent of accounts out on {date} ({int(row.hours)} local hours).'
        fig=pages.page(f'Houston ZIP detail  ·  {part.index[0]}–{part.index[-1]}',note)
        for k in range(3):
            group=part.iloc[k*30:(k+1)*30]
            if group.empty:
                continue
            values=[]
            for zipcode,item in group.iterrows():
                line=[zipcode,f'{item.unserved_pct:.2f}%']
                if have_rates:
                    v=item.estimated_customer_outage_pct
                    line.append(f'{v:.2f}%' if pd.notna(v) else '—')
                values.append(line)
            height=.0218*(len(values)+1)
            table(fig,[.065+.295*k,.785-height,.28,height],['ZIP','Grid loss']+(['Customers'] if have_rates else []),values)
        paragraph(fig,.09,'Displayed percentages are rounded to two decimal places. Full precision is available in the ZIP tables.')
        pages.save(fig)


def wind_assets(folder,data_dir):
    circuits = pd.read_csv(folder/'wind_circuit_exposure.csv',float_precision='round_trip')
    keys=['from_bus','to_bus','circuit']
    if circuits.duplicated(keys).any():
        raise ValueError('Duplicate circuit IDs in wind_circuit_exposure.csv.')
    inventory_path = data_dir/'wind_route_inventory.csv'
    if inventory_path.exists():
        inventory=pd.read_csv(inventory_path)
        represented = inventory.loc[inventory.sample_count>0,keys]
        circuits=circuits.merge(represented,on=keys,validate='one_to_one')
    return circuits


def texas7k_network_maps(pages,folder,stage,data_dir,s,maps,stations,circuits,counts):
    from statewide_hazard_overlay import display_routes, overlay_pages
    from statewide_damage_map import damage_map_pages

    report_outputs = []
    overlays = {}
    route_features = json.loads((data_dir/'transmission_routes.geojson').read_text())['features']
    routes = display_routes(route_features)
    for hazard,assets in [('flood',stations),('wind',circuits)]:
        if assets is None:
            continue
        if hazard not in maps:
            overlays[hazard] = dict(status='No geographic field supplied. Supply --'+hazard+'-grid to plot the overlay.')
            continue
        try:
            figures = overlay_pages(pages,maps[hazard],hazard,s,routes,stage)
        except ModuleNotFoundError as error:
            if error.name!='rasterio':
                raise
            # Pre-overlay raster archives contain native coordinates only.
            # Reuse the last rendered figures during a base-installation rebuild.
            figures = s.get('statewide_hazard_overlays',{}).get(hazard,{}).get('figures',[])
            if not figures or not all((folder/name).is_file() for name in figures):
                overlays[hazard] = dict(status='Install requirements-maps.txt to plot this older raster archive.')
                continue
            for name in figures:
                fig = Figure(figsize=(11,8.5),facecolor='white')
                ax = fig.add_axes([0,0,1,1])
                ax.imshow(imread(folder/name))
                ax.set_axis_off()
                pages.index += 1
                pages.save(fig)
        report_outputs.extend(stage/name for name in figures if (stage/name).is_file())
        overlays[hazard] = dict(figures=figures, source_archive=maps[hazard].name)
    s['statewide_hazard_overlays'] = overlays
    damage_maps = damage_map_pages(pages,stage,folder,data_dir,s,routes,route_features,
                                   stations,circuits,counts,FLOOD_MODEL_NAMES.get(s.get('fragility')))
    s['statewide_facility_damage_maps'] = damage_maps
    report_outputs.extend(stage/item['figure'] for item in damage_maps.values() if 'figure' in item)
    return report_outputs


def write_report(folder, s, rows, draws, traces, data_dir, map_sources=None, *, refresh_geography=False):
    """Render from saved results. Publish the finished PDF after all pages render."""
    flood = s['case'] in ('flood','combined')
    wind = s['case'] in ('wind','combined')
    stations = (pd.read_csv(folder/'station_exposure.csv',float_precision='round_trip')
                .set_index('station_id',verify_integrity=True)) if flood else None
    if flood:
        from simulation_inputs import station_probabilities
        from simulation_inputs import station_inventory
        inventory = station_inventory(data_dir,s.get('equipment_design')).loc[stations.index]
        peak = np.maximum(inventory.prewindow_m.to_numpy(),stations.peak_depth_m.to_numpy())
        partial, total = station_probabilities(data_dir,s['fragility'],peak,inventory.target_m.to_numpy(),s.get('whole_station_upper_beta',0.4),s.get('whole_station_median',1.2),s.get('whole_station_lower_beta',0.4))
        if not np.allclose(total,stations.final_loss_probability,atol=1e-10,rtol=1e-8):
            raise ValueError('The flood fragility inventory differs from the saved station results. Supply the original --data folder.')
        if partial is not None:
            s['expected_one_bay_stations'] = float(partial.sum())
    circuits = wind_assets(folder,data_dir) if wind else None
    weights = report_weights(draws,s)
    with TemporaryDirectory(dir=folder) as temporary:
        from hazard_maps import build_hazard_map, map_name
        stage = Path(temporary)
        geography = s.get('statewide_geography', {})
        figure_folder = folder
        report_outputs = []
        if refresh_geography and 'files' in geography:
            if 'zip_figure' in geography:
                from statewide_outage_map import PNG_NAME, write_statewide_outage_map
                geography['map'] = write_statewide_outage_map(folder,data_dir,s,output_dir=stage)
                geography['zip_figure'] = PNG_NAME
                report_outputs.extend([stage/geography['map'],stage/PNG_NAME])
                figure_folder = stage
            else:
                from statewide_outages import ensure_maximum_outage
                ensure_maximum_outage(folder,s)
        maps = {}
        texas7k = s.get('transmission_case') == 'Texas7k_20210804'
        has_network_maps = 'connection_map' in s or 'zip_figure' in geography or 'houston_delivery_map' in s
        mapped_texas7k = texas7k and not s.get('grid_only', not has_network_maps)
        texas_overlay = mapped_texas7k and (data_dir/'transmission_routes.geojson').is_file()
        for hazard,active in [('flood',flood),('wind',wind)]:
            source=(map_sources or {}).get(hazard)
            if source and not active:
                raise ValueError(f'The {hazard} map requires a run with {hazard} exposure.')
            if not active:
                continue
            if source:
                path,variable,companion=source
                build_hazard_map(path,hazard,s,stage,variable,companion=companion,texas_overlay=texas_overlay)
            name=map_name(hazard)
            if (stage/name).is_file():
                maps[hazard]=stage/name
            elif (folder/name).is_file():
                maps[hazard]=folder/name
        with mpl.rc_context({'font.family':'DejaVu Sans','font.size':9,'axes.labelcolor':GRAY,
                             'text.color':INK,'pdf.fonttype':42}), ReportPdfPages(stage/s['report']) as pdf:
            pdf.infodict()['Title']='Hurricane Texas Power System Simulator | '+s['case'].capitalize()+' report'
            label=f"{s['case'].capitalize()}   /   {s['model'].upper()}   /   {s['solver']}   /   {s['hours']} hours   /   {s['realizations']} damage histories"
            if s.get('draw') is not None:
                label+=f"   /   diagnostic draw {s['draw']}"
            if texas7k:
                label = 'Texas7k   /   '+label
            pages=Pages(pdf,label)
            pages.section=SECTIONS[0]
            hazards = ['flood','wind'] if flood and wind else [s['case']]
            for hazard in hazards:
                workflow_page(pages,s,hazard)
            pages.section=SECTIONS[1]
            hazard_page(pages,s,rows,stations,circuits,data_dir,folder,maps)
            pages.section=SECTIONS[2]
            groups=[]
            if flood:
                station_fragility(pages,s,stations,data_dir)
                groups.append(('Substations',stations,'final_failed_stations'))
            if wind:
                wind_fragility(pages,s,data_dir)
                groups.append(('Wind circuits',circuits,'final_failed_lines'))
            if not groups:
                fig=pages.page('Fragility in the intact baseline','No flood or wind fragility is applied to the intact network.')
                pages.save(fig)
            pages.section=SECTIONS[3]
            counts = damage_page(pages,groups,draws,s,stage,weights)
            if groups:
                s['facility_probability_counts'] = dict(figure=PROBABILITY_FIGURE,table=PROBABILITY_TABLE)
                report_outputs.append(stage/PROBABILITY_FIGURE)
            pages.section=SECTIONS[4]
            performance_page(pages,s,rows,draws,traces,weights)
            houston_customer_page(pages,folder,data_dir,rows,stage)
            daily=timing_page(pages,s,rows)
            daily.index.name='elapsed_day_zero_based'
            daily.to_csv(stage/'daily_energy.csv')
            if s.get('service_map') or (mapped_texas7k and 'block_group' in geography.get('files',{})):
                service_page(pages,s,folder,data_dir)
            if s.get('service_map') or (mapped_texas7k and (folder/'Houston ZIP feeder service.csv').is_file()):
                zips,stats=houston_results(folder,s,rows,data_dir)
                zips.to_csv(stage/'Houston ZIP electrical outages.csv')
                zip_map(pages,zips,stats,feeder_service=texas7k,
                        transferred_fit=s.get('customer_estimator') == 'Transferred 2,000-bus coefficients')
            elif not texas7k:
                fig=pages.page('Geographic outage reporting','Grid-only mode reports systemwide electrical performance. '
                               'Run without --grid-only on the bundled grid to include the Texas map and Houston ZIP estimates.')
                pages.save(fig)
            if texas7k:
                from texas7k_service import report_page, workflow_page as feeder_workflow
                pages.section = 'Appendix  ·  Texas7k network results'
                for hazard in hazards:
                    if hazard != 'intact':
                        feeder_workflow(pages,folder,data_dir,s,hazard)
                if texas_overlay and groups:
                    report_outputs.extend(texas7k_network_maps(
                        pages,folder,stage,data_dir,s,maps,stations,circuits,counts))
                report_page(pages,folder,s)
                if 'zip_figure' in geography:
                    fig = Figure(figsize=(11, 8.5), facecolor='white')
                    ax = fig.add_axes([.025,.10,.95,.80])
                    ax.imshow(imread(figure_folder/geography['zip_figure']))
                    ax.set_axis_off()
                    pages.index += 1
                    fig.text(.06,.045,pages.settings,size=8,color=GRAY)
                    fig.text(.94,.045,str(pages.index),ha='right',size=8,color=GRAY)
                    pages.save(fig)
        if refresh_geography and ('files' in geography or 'statewide_hazard_overlays' in s or groups):
            (stage/'summary.json').write_text(json.dumps(s,indent=2)+'\n')
            report_outputs.append(stage/'summary.json')
        for output in [*stage.glob('*.csv'),*stage.glob('* hazard map.npz'),*report_outputs]:
            output.replace(folder/output.name)
        (stage/s['report']).replace(folder/s['report'])


def main():
    parser=argparse.ArgumentParser(description='Refresh the simulation PDF and any statewide outage maps from saved draw results.')
    parser.add_argument('results',type=Path,help='Completed run folder containing summary.json and draw-level results')
    parser.add_argument('--data',type=Path,help='Grid and fragility inventory used for this run')
    for hazard in ('flood','wind'):
        parser.add_argument(f'--{hazard}-grid',type=Path,help='Geographic field for the report hazard map')
        parser.add_argument(f'--{hazard}-grid-variable',help='Variable name for a companion NetCDF field')
    args=parser.parse_args()
    folder=args.results
    try:
        s=json.loads((folder/'summary.json').read_text())
        rows=pd.read_csv(folder/'intervals.csv')
        draws=pd.read_csv(folder/'draw_totals.csv',index_col='draw')
        traces=pd.read_csv(folder/'draw_intervals.csv')
        sources={h:(path,getattr(args,h+'_grid_variable'),True) for h in ('flood','wind')
                 if (path:=getattr(args,h+'_grid')) is not None}
        data = args.data or ROOT/('texas7k_data' if s.get('transmission_case')=='Texas7k_20210804' else 'data')
        write_report(folder,s,rows,draws,traces,data,sources,refresh_geography=True)
    except (OSError,KeyError,ValueError) as error:
        parser.exit(2,f'Report rebuild failed: {error}\n')
    print(f"Updated {folder.resolve()/s['report']}")


if __name__=='__main__':
    main()
