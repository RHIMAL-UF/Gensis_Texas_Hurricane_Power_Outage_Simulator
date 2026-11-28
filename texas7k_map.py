"""Write the offline Texas7k distribution-connection delivery map."""
import json
from pathlib import Path

import numpy as np
import pandas as pd


def write_map(stage,case_data,buses,blocks,shedding,duration_h=3):
    mapping = pd.read_csv(case_data/'load_interfaces.csv')
    mapping = mapping[mapping['Connected To'].eq('Distribution')]
    node = pd.Index(buses.bus).get_indexer(mapping.BusNum)
    base = buses.base_mw.to_numpy()[node]
    shares = np.divide(mapping.LoadSMW,base,out=np.zeros_like(base),where=base>0)
    names,site = np.unique(mapping.NREL_Load_ID,return_inverse=True)
    demand = np.array([np.bincount(site,weights=s[0][node]*shares,minlength=len(names)) for s in blocks])
    loss = np.array([np.bincount(site,weights=s[node]*shares,minlength=len(names)) for s in shedding])
    sites = pd.read_csv(case_data/'station_locations.csv').set_index('station_id')
    locations = sites.loc[buses.station.to_numpy()[node]].reset_index(drop=True)
    locations['substation'] = mapping.NREL_Load_ID.to_numpy()
    locations = locations.groupby('substation')[['longitude','latitude']].mean().loc[names]
    payload = dict(duration_h=duration_h,names=names.tolist(),xy=locations.round(5).values.tolist(),
        demand=demand.round(4).tolist(),loss=loss.round(4).tolist())
    template = Path(__file__).with_name('texas7k_map.html').read_text()
    (stage/'Texas feeder connections.html').write_text(template.replace('/*CASE_DATA*/',json.dumps(payload,separators=(',',':'))))


def write_zip_map(stage,daily):
    """Display modeled delivery shortfall by Houston ZIP and local calendar date."""
    root = Path(__file__).resolve().parent
    features = json.loads((root/'geography/houston_zip_boundaries.geojson').read_text())['features']
    polygons = {}
    coords = []
    for f in features:
        geom = f['geometry']
        parts = geom['coordinates'] if geom['type']=='MultiPolygon' else [geom['coordinates']]
        rings = [ring for part in parts for ring in part]
        polygons[str(f['properties']['zip'])] = rings
        coords.extend(xy for ring in rings for xy in ring)
    x,y = np.array(coords).T
    aspect = np.cos(np.deg2rad(y.mean()))
    x0,y0 = x.min(),y.max()
    scale = min(810/((x.max()-x0)*aspect),610/(y0-y.min()))
    paths = {z:' '.join('M'+' L'.join(f'{20+(lon-x0)*scale*aspect:.2f},{20+(y0-lat)*scale:.2f}'
                    for lon,lat in ring)+' Z' for ring in rings) for z,rings in polygons.items()}
    days = {}
    for day,rows in daily.groupby('houston_date'):
        days[str(day)] = {str(z):[round(r.requested_mwh,4),round(r.unserved_mwh,4),float(r.hours_covered)]
                          for z,r in rows.iterrows()}
    template = (root/'texas7k_zip_map.html').read_text()
    payload = json.dumps(dict(paths=paths,days=days),separators=(',',':'))
    (stage/'Houston ZIP delivery.html').write_text(template.replace('/*CASE_DATA*/',payload))
