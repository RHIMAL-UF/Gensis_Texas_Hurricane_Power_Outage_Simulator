"""Estimate Houston accounts without power from the saved electrical dispatch."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix, csr_matrix

DATA = Path(__file__).resolve().parent / 'harvey_estimator_data'
DOE_ARCHIVE = 'https://www.energy.gov/ceser/articles/hurricanes-maria-irma-and-harvey-situation-reports-archived-august-26-2017-september'
HARC_SOURCE = 'https://harcresearch.org/research/hurricane-harvey-datasets/'


def customer_intervals(folder, data_dir, rows):
    """Use the same ZIP allocations and scaled bus demands as the electrical reports."""
    accounts = pd.read_csv(DATA/'houston_zip_accounts.csv', dtype={'zip': str}).set_index('zip', verify_integrity=True)
    grid_file = folder/'grid_results.npz'
    if not grid_file.is_file():
        return None
    with np.load(grid_file) as grid:
        buses = pd.read_csv(data_dir/'buses.csv').set_index('bus', verify_integrity=True).loc[grid['bus_ids']].reset_index()
        if (data_dir/'load_interfaces.csv').is_file():
            if not all((data_dir/name).is_file() for name in ('feeder_houston_zips.csv', 'feeder_loads.csv')):
                return None
            from texas7k_service import feeder_zip_weights
            connections = pd.read_csv(data_dir/'load_interfaces.csv')
            native = pd.read_csv(data_dir/'feeder_loads.csv').groupby('substation').native_kw.sum()
            zips, zi, bi, shares = feeder_zip_weights(data_dir, buses, connections, native)
            weights = coo_matrix((shares, (zi, bi)), shape=(len(zips), len(buses))).tocsr()
        else:
            from houston_flood_estimator import zip_weights
            with np.load(DATA/'zip_allocation.npz') as allocation:
                if set(buses.bus) != set(allocation['ids']):
                    return None
            zips, weights, _ = zip_weights(buses, [])
            weights = csr_matrix(weights)
        zips = pd.Index(zips.astype(str))
        if set(zips) != set(accounts.index):
            return None
        lost = (weights @ grid['unserved_mw'].T).T
    base = buses.base_mw.to_numpy()
    if base.sum() <= 0:
        return None
    demand = np.outer(rows.demand_mw.to_numpy()/base.sum(), weights @ base)
    if not np.isfinite(lost).all() or not np.isfinite(demand).all() or np.any(lost < -1e-6) or np.any(lost > demand + .001):
        raise ValueError('Houston ZIP shortfalls are inconsistent with the requested electrical demand.')
    # Missing or zero requested load gives no account-to-load conversion for that ZIP.
    fraction = np.divide(lost, demand, out=np.full_like(lost, np.nan), where=demand > 0)
    estimate = np.clip(fraction, 0., 1.) @ accounts.loc[zips, 'customer_accounts'].to_numpy()
    start = pd.DatetimeIndex(pd.to_datetime(rows.start_utc, utc=True))
    end = start + pd.to_timedelta(rows.duration_h.to_numpy(), unit='h')
    return pd.DataFrame({'start_utc': start, 'end_utc': end, 'start_houston': start.tz_convert('America/Chicago'),
                         'end_houston': end.tz_convert('America/Chicago'), 'estimated_customers_out': estimate})


def matched_doe_reports(intervals):
    reports = pd.read_csv(DATA/'doe_centerpoint_harvey.csv', parse_dates=['snapshot_utc'])
    windows = pd.IntervalIndex.from_arrays(intervals.start_utc, intervals.end_utc, closed='left')
    positions = windows.get_indexer(reports.snapshot_utc)
    keep = positions >= 0
    matches = reports.loc[keep].copy().reset_index(drop=True)
    selected = intervals.iloc[positions[keep]]
    matches['snapshot_houston'] = matches.snapshot_utc.dt.tz_convert('America/Chicago')
    for column in ('start_houston', 'end_houston', 'estimated_customers_out'):
        matches[column] = selected[column].array
    matches['estimated_minus_reported'] = matches.estimated_customers_out - matches.reported_customers_out
    return matches
