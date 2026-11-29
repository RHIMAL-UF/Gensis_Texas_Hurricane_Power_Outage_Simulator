"""Account for transmission delivery at every source load in the Texas7k T-D interface."""
import numpy as np
import pandas as pd
import json


def write_results(stage, folder, buses, blocks, shedding, table, summary):
    connections = pd.read_csv(folder/'load_interfaces.csv')
    index = pd.Index(buses.bus).get_indexer(connections.BusNum)
    if (index < 0).any():
        raise ValueError('Unknown transmission bus in load interface')
    base = buses.base_mw.to_numpy()[index]
    share = np.divide(connections.LoadSMW,base,out=np.zeros_like(base),where=base>0)
    hours = table.duration_h.to_numpy()
    requested = (hours @ np.array([block[0] for block in blocks]))[index]*share
    unserved = (hours @ np.asarray(shedding))[index]*share
    np.testing.assert_allclose(unserved.sum(),summary['unserved_mwh'],atol=1e-4)
    np.testing.assert_allclose(requested.sum(),hours @ table.demand_mw,atol=1e-4)
    service = connections[['BusNum','LoadID','Connected To','NREL_Load_ID','opendss_prefix']].copy()
    service = service.assign(requested_mwh=requested,delivered_mwh=requested-unserved,unserved_mwh=unserved)
    service.to_csv(stage/'load_interface_service.csv',index=False)
    interval_requested = np.array([b[0][index]*share for b in blocks])
    interval_unserved = np.asarray(shedding)[:,index]*share.to_numpy()
    np.testing.assert_allclose(interval_unserved.sum(1),table.unserved_mw,atol=.0001)
    np.testing.assert_allclose(interval_requested.sum(1),table.demand_mw,atol=.0001)
    np.savez_compressed(stage/'load_interface_intervals.npz',bus=connections.BusNum.to_numpy(),
        load_id=connections.LoadID.to_numpy(),elapsed_hour=table.start_hour.to_numpy(),
        requested_mw=interval_requested,unserved_mw=interval_unserved,
        delivered_mw=interval_requested-interval_unserved)
    totals = service.groupby('Connected To')[['requested_mwh','delivered_mwh','unserved_mwh']].sum()
    summary['case_source'] = json.loads((folder/'case_summary.json').read_text())
    summary['transmission_case'] = 'Texas7k_20210804'
    summary['distribution_representation'] = 'Published SMART-DS load interfaces, proportional allocation within each bus'
    summary['service_mwh'] = totals.to_dict('index')


def feeder_zip_weights(folder, buses, connections, totals):
    # ZIP shares come from actual synthetic distribution load buses, weighted by native kW.
    # Direct transmission loads have no downstream feeder connection.
    within = pd.read_csv(folder/'feeder_houston_zips.csv',dtype={'zip':str})
    fractions = within.groupby(['substation','zip'],as_index=False).native_kw.sum()
    fractions['fraction'] = fractions.native_kw/fractions.substation.map(totals)
    allocation = connections.loc[connections['Connected To'].eq('Distribution'),
                                 ['BusNum','NREL_Load_ID','LoadSMW']].merge(
        fractions,left_on='NREL_Load_ID',right_on='substation',validate='many_to_many')
    idx = pd.Index(buses.bus).get_indexer(allocation.BusNum)
    if (idx < 0).any():
        raise ValueError('Unknown bus in Houston feeder ZIP allocation')
    base = buses.base_mw.to_numpy()[idx]
    zip_weights = np.divide(allocation.LoadSMW,base,out=np.zeros(len(base)),where=base>0)*allocation.fraction
    zips,zi = np.unique(allocation.zip,return_inverse=True)
    if np.any(np.bincount(idx,weights=zip_weights,minlength=len(buses))>1.00001):
        raise ValueError('ZIP demand weights exceed bus demand')
    return zips, zi, idx, zip_weights


def geographic_outputs(stage, folder, buses, blocks, shedding, starts, hourly, summary, *, estimate_customers=False):
    """Allocate transmission delivery to feeders and their published load-bus locations."""
    locations = pd.read_csv(folder/'station_locations.csv').set_index('station_id').loc[buses.station]
    xy = locations[['longitude','latitude']].to_numpy()
    dt = summary.get("dispatch_minutes",180)/60
    energy = dt*np.sum(shedding,axis=0)
    sites = pd.DataFrame(dict(station=buses.station,longitude=xy[:,0],latitude=xy[:,1],
                              base_mw=buses.base_mw,unserved_mwh=energy)).groupby('station').agg(
        dict(longitude='first',latitude='first',base_mw='sum',unserved_mwh='sum'))
    from texas7k_map import write_map
    write_map(stage,folder,buses,blocks,shedding,dt)
    summary['connection_map'] = 'Texas feeder connections.html'
    sites.to_csv(stage/'Texas station service.csv')
    np.testing.assert_allclose(sites.unserved_mwh.sum(),summary['unserved_mwh'],atol=.0001)
    if not (folder/'feeder_loads.csv').is_file():
        summary['feeder_allocation_status'] = 'awaiting native load weights'
        return
    summary.pop('feeder_allocation_status',None)
    feeder_loads = pd.read_csv(folder/'feeder_loads.csv')
    connections = pd.read_csv(folder/'load_interfaces.csv')
    connection_service = pd.read_csv(stage/'load_interface_service.csv')
    columns = ['requested_mwh','delivered_mwh','unserved_mwh']
    dist = connection_service[connection_service['Connected To'].eq('Distribution')]
    grouped = dist.groupby('NREL_Load_ID')[columns].sum()
    totals = feeder_loads.groupby('substation').native_kw.sum()
    if set(grouped.index)!=set(totals.index) or (totals<=0).any():
        raise ValueError('Missing feeder load weights at a distribution substation')
    fraction = feeder_loads.native_kw/feeder_loads.substation.map(totals)
    for col in columns:
        feeder_loads[col] = fraction*feeder_loads.substation.map(grouped[col])
        np.testing.assert_allclose(feeder_loads[col].sum(),dist[col].sum(),atol=.0001)
    feeder_loads.to_csv(stage/'Texas feeder service.csv',index=False)
    zips, zi, idx, zip_weights = feeder_zip_weights(folder, buses, connections, totals)
    demand = np.array([b[0] for b in blocks])
    date_ticks = starts if dt<=1 else pd.date_range(starts[0],periods=summary['hours'],freq='h')
    dates = date_ticks.tz_convert('America/Chicago').date
    estimate_customers = estimate_customers and hourly is not None and dt==3
    if estimate_customers:
        from houston_flood_estimator import DATA,predictors
        fit_path = folder/'houston_flood_fit.json'
        native_fit = fit_path.is_file()
        fit = json.loads((fit_path if native_fit else DATA/'houston_flood_fit.json').read_text())
        coefficients = fit['coefficients']
    zip_rows = []
    for day in np.unique(dates):
        mask = dates==day
        weights = mask*dt if dt<=1 else mask.reshape(-1,3).sum(1)
        # Hour weights split three-hour intervals at local midnight.
        bus_demand = weights @ demand
        bus_lost = weights @ shedding
        local = bus_demand[idx]*zip_weights
        sums = pd.DataFrame(dict(demand=np.bincount(zi,weights=local,minlength=len(zips)),
            lost=np.bincount(zi,weights=bus_lost[idx]*zip_weights,minlength=len(zips))),index=pd.Index(zips,name='zip'))
        if estimate_customers:
            peak = hourly.loc[mask].max().reindex(buses.station).to_numpy()
            sums['weighted_depth'] = np.bincount(zi,weights=local*peak[idx],minlength=len(zips))
        sums = sums[sums.demand>0].copy()
        sums['raw_unserved_pct'] = 100*sums.lost/sums.demand
        if estimate_customers:
            depth = sums.pop('weighted_depth')/sums.demand
            sums['weighted_station_peak_depth_m'] = depth
            sums['estimated_customer_outage_pct' if native_fit else 'transferred_customer_outage_pct'] = np.clip(np.expm1(
                predictors(sums.raw_unserved_pct.to_numpy(),depth.to_numpy()) @ coefficients),0,100)
        zip_rows.append(sums.assign(houston_date=str(day),hours_covered=weights.sum()))
    daily = pd.concat(zip_rows).rename(columns={'demand':'requested_mwh','lost':'unserved_mwh'})
    daily.to_csv(stage/'Houston ZIP feeder service.csv')
    from texas7k_map import write_zip_map
    write_zip_map(stage,daily)
    summary['houston_delivery_map'] = 'Houston ZIP delivery.html'
    summary['zip_geography'] = 'OpenDSS load-bus coordinates and nominal kW weights. ZIP results cover distribution loads.'
    if estimate_customers:
        summary['customer_estimator'] = fit if native_fit else 'Transferred 2,000-bus coefficients'


def report_page(pages, stage, summary):
    fig = pages.page('Texas7k transmission and distribution delivery',
        'Delivery is measured at the published transmission load connections. Electrical constraints and local outages inside distribution circuits are outside this calculation.')
    from run_report import table,paragraph
    service = summary['service_mwh']
    table(fig,[.08,.70,.84,.10],['Connection','Requested MWh','Delivered MWh','Unserved MWh'],
          [[key,*[f"{value[k]:,.1f}" for k in ('requested_mwh','delivered_mwh','unserved_mwh')]]
           for key,value in service.items()])
    if (stage/'Texas station service.csv').exists():
        sites = pd.read_csv(stage/'Texas station service.csv').sort_values('unserved_mwh')
        ax = fig.add_axes([.14,.20,.65,.44])
        dots = ax.scatter(sites.longitude,sites.latitude,c=np.log10(1+sites.unserved_mwh),s=3,cmap='viridis')
        ax.set(xlabel='Longitude (°)',ylabel='Latitude (°)',aspect=1.16)
        fig.colorbar(dots,ax=ax,label='log₁₀(1 + unserved MWh)')
        paragraph(fig,.12,'Each point is a synthetic transmission station. The delivery totals include direct transmission demand and the demand served at published distribution interfaces.')
    pages.save(fig)


def workflow_page(pages,stage,folder,s,hazard):
    import textwrap
    sites = pd.read_csv(folder/'station_locations.csv').set_index('station_id')
    buses = pd.read_csv(folder/'buses.csv').set_index('bus')
    xy = sites[['longitude','latitude']]
    name = 'flood depth' if hazard=='flood' else 'wind exposure'
    fig = pages.page('From '+name+' to delivery at feeder connections',
        'The three maps use this run’s Texas7k equipment, damage histories and solved electrical shortfalls.',landscape=True)
    if hazard=='flood':
        exposure = pd.read_csv(stage/'station_exposure.csv').set_index('station_id').loc[sites.index]
        exposure_xy = xy.to_numpy()
        value = exposure.peak_depth_m.to_numpy()
        sample = exposure.get('last_dispatch_estimated_fraction', exposure.observed_draw_fraction).to_numpy()
        labels = ('Water depth','Peak above-ground depth (m)','Station damage')
        captions = ('The assigned depth series supplies the event peak at each synthetic substation.',
                    'Estimated probability of complete station loss at the final dispatch start, using the run’s draw weights.')
    else:
        circuits = pd.read_csv(stage/'wind_circuit_exposure.csv')
        positions = [xy.loc[buses.loc[circuits[k],'station']].to_numpy() for k in ('from_bus','to_bus')]
        exposure_xy = (positions[0]+positions[1])/2
        value = 100*circuits.final_loss_probability.to_numpy()
        sample = circuits.get('estimated_draw_fraction', circuits.observed_draw_fraction).to_numpy()
        labels = ('Wind exposure','Circuit-loss probability (%)','Circuit damage')
        captions = ('Each circuit is shown at its midpoint. Color gives its cumulative failure probability.',
                    'Estimated probability that each circuit is unavailable at the final dispatch start, using the run’s draw weights.')
    damage_label = 'Estimated failure (%)'
    if s.get('realizations') == 1:
        damage_label = 'Failed in this history (%)'
        captions = (captions[0], 'Color identifies the facilities unavailable in this single damage history.')
    with np.load(stage/'grid_results.npz') as grid:
        power = grid['unserved_mw'].sum(0)*s.get('dispatch_minutes',180)/60
        loss = pd.Series(power,index=buses.loc[grid['bus_ids'],'station']).groupby(level=0).sum().reindex(sites.index,fill_value=0)
    for i,(title,coordinates,values,scale,description) in enumerate([
        (labels[0],exposure_xy,value,labels[1],captions[0]),
        (labels[2],exposure_xy,100*sample,damage_label,captions[1]),
        ('Transmission delivery',xy.to_numpy(),np.log10(1+loss),'log₁₀(1 + unserved MWh)',
         'Each station aggregates its connected loads. The map shows the total electrical shortfall from all hazards in this run.')]):
        left=.065+.31*i
        fig.text(left,.745,title,size=14,weight='bold',color='#173b4a')
        ax=fig.add_axes([left,.32,.24,.34])
        ax.scatter(xy.longitude,xy.latitude,s=.7,color='#ccd8d4',rasterized=True)
        order=np.argsort(values)
        order=order[np.asarray(values)[order]>0]
        marker=ax.scatter(coordinates[order,0],coordinates[order,1],c=np.asarray(values)[order],
            s=3,cmap='viridis',vmin=0,vmax=max(float(np.max(values)),.01),rasterized=True)
        ax.set_aspect(1.14)
        ax.set_axis_off()
        bar=fig.colorbar(marker,cax=fig.add_axes([left,.29,.225,.012]),orientation='horizontal')
        bar.ax.tick_params(labelsize=6)
        bar.set_label(scale,fontsize=7)
        fig.text(left,.18,textwrap.fill(description,38),va='top',size=8.5,color='#536670',linespacing=1.4)
    pages.save(fig)
