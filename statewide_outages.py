"""Allocate solved transmission-bus shortfalls to Texas block groups and ZCTAs."""
from contextlib import ExitStack
import gzip
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

from ensemble import _save_array


AREAS = {'zip': 'zip_code', 'block_group': 'block_group_id'}
MAX_OUTAGE_COLUMN = 'max_outage_interval_unserved_mw'
PEAK_COLUMNS = ('min_draw_at_peak_unserved_mw', 'mean_at_peak_unserved_mw', MAX_OUTAGE_COLUMN)
PEAK_DEMAND = 'requested_mw_at_statewide_peak'
COVERAGE_COLUMNS = ('fewest_zip_draw_unserved_mw', 'mean_at_widest_zip_outage_mw', 'most_zip_draw_unserved_mw')
COVERAGE_DEMAND = 'requested_mw_at_widest_zip_outage'


def _peak_interval(losses, draw_ids, weights, interval, start_utc, start_hour, duration_h):
    # Sorting by draw ID gives both extrema a reproducible tie break.
    order = np.argsort(draw_ids)
    low = order[np.argmin(losses[order])]
    high = order[np.argmax(losses[order])]
    info = dict(minimum_draw_id_at_peak=int(draw_ids[low]), max_outage_draw_id=int(draw_ids[high]),
                minimum_statewide_unserved_mw_at_peak=float(losses[low]),
                mean_statewide_unserved_mw_at_peak=float(weights[order] @ losses[order]),
                maximum_statewide_unserved_mw=float(losses[high]), max_outage_interval_index=int(interval),
                max_outage_start_utc=str(start_utc), max_outage_start_hour=float(start_hour),
                max_outage_duration_h=float(duration_h))
    return low, high, info


def _area_snapshot(mw, active, requested, low, high, weights, columns=PEAK_COLUMNS, demand_column=PEAK_DEMAND):
    snapshot = {demand_column: requested}
    for name, values in zip(columns, (mw[low], weights @ mw, mw[high])):
        column = np.zeros(len(requested))
        column[active] = values
        snapshot[name] = column
    return snapshot


def _widest_zip_outage(stage, network, metric='unserved_mw'):
    """Rank physical draws by the number of named ZCTAs losing power at the same time."""
    with np.load(stage/'zip_draw_intervals.npz', allow_pickle=False) as archive:
        draws = archive['draw_ids']
        ids = archive['area_ids'].astype(str)
        hours = archive['start_hour']
        weights = archive['normalized_weight']
        if not np.array_equal(np.sort(draws), network.columns) or not np.array_equal(hours, network.index):
            raise ValueError('The ZIP archive and dispatch results must have matching draw IDs and intervals.')
        losses = network.loc[:, draws].to_numpy()
        best_rank = (-1, -np.inf)
        for t in range(len(hours)):
            suffix = f'{t:04d}'
            index = 'active_area_index_' if metric=='unserved_mw' else 'flood_attributable_area_index_'
            active = archive[index+suffix]
            mw = archive[metric+'_'+suffix]
            np.testing.assert_allclose(mw.sum(axis=1), losses[t], atol=1e-7, rtol=1e-10)
            threshold = 0 if metric=='unserved_mw' else 1e-6
            counts = np.count_nonzero(mw[:,ids[active] != 'UNASSIGNED'] > threshold, axis=1)
            high = np.lexsort((draws, -losses[t], -counts))[0]
            rank = (counts[high], losses[t,high])
            if rank <= best_rank:
                continue  # Chronological scan retains the earliest equal winner.
            best_rank = rank
            low = np.lexsort((draws, losses[t], counts))[0]
            comparison = dict(interval_index=t, start_hour=float(hours[t]), fewest_draw_id=int(draws[low]),
                              most_draw_id=int(draws[high]), fewest_zip_count=int(counts[low]),
                              mean_zip_count=float(weights @ counts), most_zip_count=int(counts[high]),
                              fewest_draw_statewide_mw=float(losses[t,low]), mean_statewide_mw=float(weights @ losses[t]),
                              most_draw_statewide_mw=float(losses[t,high]))
        t = comparison['interval_index']
        comparison.update(start_utc=str(archive['start_utc'][t]), duration_h=float(archive['duration_h'][t]),
                          zip_count_rule='Named ZCTAs with positive unserved MW in one draw and dispatch interval')
        if metric=='flood_attributable_mw':
            comparison['zip_count_rule'] = 'Named ZCTAs with more than 0.000001 MW above the matched flood-free reference'
    return comparison


def ensure_maximum_outage(stage, summary):
    """Save the peak-MW and widest-ZIP comparisons from raw draw-by-interval results.

    Update the two geographic CSVs and the supplied run summary in memory.
    The caller can persist summary.json along with its report or map changes.
    The raw draw archives are also the source for the original event statistics.
    """
    stage = Path(stage)
    geography = summary['statewide_geography']
    if 'flood_attribution' in summary and 'flood_attributable_zip_coverage' not in geography:
        traces = pd.read_csv(stage/'draw_intervals.csv',usecols=['draw','start_hour','flood_attributable_mw'],
                             float_precision='round_trip')
        net = traces.pivot(index='start_hour',columns='draw',values='flood_attributable_mw')
        geography['flood_attributable_zip_coverage'] = _widest_zip_outage(stage,net,'flood_attributable_mw')
    headers = [set(pd.read_csv(stage/f'{key}_event_summary.csv', nrows=0)) for key in AREAS]
    has_peak = ('mean_statewide_unserved_mw_at_peak' in geography and
                all({PEAK_DEMAND, *PEAK_COLUMNS} <= header for header in headers))
    has_coverage = ('zip_coverage' in geography and
                    all({COVERAGE_DEMAND, *COVERAGE_COLUMNS} <= header for header in headers))
    if has_peak and has_coverage:
        return
    # Read the original floating-point values. Solves can differ by a last bit
    # and exact ties use earliest time followed by lowest draw ID.
    traces = pd.read_csv(stage/'draw_intervals.csv', usecols=['draw','start_hour','unserved_mw'],
                         float_precision='round_trip')
    network = traces.pivot(index='start_hour', columns='draw', values='unserved_mw').sort_index().sort_index(axis=1)
    values = network.to_numpy()
    if not values.size or not np.isfinite(values).all():
        raise ValueError('Expected a complete, finite statewide power trace for every draw and dispatch.')
    peak_t = np.argmax(values.max(axis=1))
    coverage = None if has_coverage else _widest_zip_outage(stage, network)
    metadata = None
    with TemporaryDirectory(dir=stage) as tmp:
        for key, area_column in AREAS.items():
            filename = f'{key}_event_summary.csv'
            # Keep the existing numeric text in the table exactly as written.
            table = pd.read_csv(stage/filename, dtype=str, keep_default_na=False).set_index(
                area_column, verify_integrity=True)
            with np.load(stage/f'{key}_draw_intervals.npz', allow_pickle=False) as archive:
                ids = pd.Index(archive['area_ids'].astype(str))
                draws = pd.Index(archive['draw_ids'])
                if not draws.is_unique or not draws.sort_values().equals(network.columns):
                    raise ValueError(f'The {key} archive and statewide power trace have different draw IDs.')
                if not np.array_equal(archive['start_hour'], network.index):
                    raise ValueError(f'The {key} archive and statewide power trace have different dispatch times.')
                if not ids.is_unique or not ids.sort_values().equals(table.index.sort_values()):
                    raise ValueError(f'The {key} event table and draw archive have different area IDs.')
                weights = archive['normalized_weight']
                if (weights.shape != (len(draws),) or not np.isfinite(weights).all() or
                        (weights < 0).any() or not np.isclose(weights.sum(),1.,rtol=0,atol=1e-10)):
                    raise ValueError(f'Invalid draw weights in the {key} archive.')
                snapshot = {}
                if not has_peak:
                    suffix = f'{peak_t:04d}'
                    losses = network.iloc[peak_t].reindex(draws).to_numpy()
                    mw = archive['unserved_mw_'+suffix]
                    np.testing.assert_allclose(mw.sum(axis=1), losses, atol=1e-7, rtol=1e-10)
                    low, high, info = _peak_interval(losses, draws.to_numpy(), weights, peak_t, archive['start_utc'][peak_t],
                                                     network.index[peak_t], archive['duration_h'][peak_t])
                    snapshot.update(_area_snapshot(mw, archive['active_area_index_'+suffix], archive['requested_mw_'+suffix],
                                                   low, high, weights))
                    if metadata is not None and info != metadata:
                        raise ValueError('Geographic archives disagree on the maximum outage interval.')
                    metadata = info
                if coverage is not None:
                    t = coverage['interval_index']
                    suffix = f'{t:04d}'
                    if str(archive['start_utc'][t]) != coverage['start_utc'] or archive['duration_h'][t] != coverage['duration_h']:
                        raise ValueError('Geographic archives disagree on the widest ZIP outage interval.')
                    mw = archive['unserved_mw_'+suffix]
                    np.testing.assert_allclose(mw.sum(axis=1), network.iloc[t].reindex(draws), atol=1e-7, rtol=1e-10)
                    selected = _area_snapshot(mw, archive['active_area_index_'+suffix], archive['requested_mw_'+suffix],
                                              draws.get_loc(coverage['fewest_draw_id']), draws.get_loc(coverage['most_draw_id']),
                                              weights, COVERAGE_COLUMNS, COVERAGE_DEMAND)
                    np.testing.assert_allclose([selected[c].sum() for c in COVERAGE_COLUMNS],
                                               [coverage['fewest_draw_statewide_mw'],coverage['mean_statewide_mw'],
                                                coverage['most_draw_statewide_mw']], atol=1e-7, rtol=1e-10)
                    snapshot.update(selected)
                for name, column in snapshot.items():
                    table[name] = pd.Series(column, index=ids)
            table.to_csv(Path(tmp)/filename)
        for key in AREAS:
            filename = f'{key}_event_summary.csv'
            (Path(tmp)/filename).replace(stage/filename)
    if metadata is not None:
        geography.update(metadata)
    if coverage is not None:
        geography['zip_coverage'] = coverage


def read_geographic_interval(archive, interval, metric='unserved_mw'):
    """Return unserved MW with rows in draw_ids order and columns in area_ids order.

    Pass an archive opened with numpy.load. Columns omitted from a stored interval
    have exactly zero shortfall in every draw.
    """
    suffix = f'{interval:04d}'
    if metric not in ('unserved_mw','flood_attributable_mw'):
        raise ValueError(f'Unknown geographic metric: {metric}')
    index = 'active_area_index_' if metric=='unserved_mw' else 'flood_attributable_area_index_'
    active = archive[index + suffix]
    mw = np.zeros((len(archive['draw_ids']), len(archive['area_ids'])))
    mw[:,active] = archive[metric + '_' + suffix]
    return mw


def _distribution(values, weights, unit, metric='unserved'):
    """Weighted population spread and inverse empirical CDF for each column."""
    mean = weights @ values
    stats = {'mean': mean, 'std': np.sqrt(weights @ np.square(values - mean)),
             'min': values.min(axis=0), 'max': values.max(axis=0)}
    order = np.argsort(values, axis=0)
    cols = np.arange(values.shape[1])
    cdf = np.cumsum(weights[order], axis=0)
    cdf[-1] = 1.
    for q in (5,50,95):
        if np.all(weights == weights[0]):
            row = (q*len(weights) + 99)//100 - 1
        else:
            row = (cdf < q/100.).sum(axis=0)
        stats[f'p{q:02d}'] = values[order[row,cols],cols]
    return {f'{stat}_{metric}_{unit}': array for stat, array in stats.items()}


class GeographicOutages:
    """Stream one interval of raw per-draw outages and accumulate event energy."""

    def __init__(self, data, stage, buses):
        self.stage = stage
        self.ids = {}
        self.matrix = {}
        self.summary = {}
        path = data/'geography'/'allocation.npz'
        digest = hashlib.sha256()
        with path.open('rb') as stream:
            for chunk in iter(lambda: stream.read(1024*1024), b''):
                digest.update(chunk)
        self.summary['allocation_sha256'] = digest.hexdigest()
        provenance_path = path.with_name('provenance.json')
        if provenance_path.is_file():
            provenance = json.loads(provenance_path.read_text())
            if provenance.get('allocation_sha256', digest.hexdigest()) != digest.hexdigest():
                raise ValueError('The geographic allocation differs from its recorded provenance.')
            if 'geography_vintage' in provenance:
                self.summary['geography_vintage'] = provenance['geography_vintage']
        with np.load(path, allow_pickle=False) as source:
            bus_ids = pd.Index(source['bus_ids'])
            if not bus_ids.is_unique or not buses.bus.is_unique:
                raise ValueError('Bus IDs must be unique in the allocation and electrical model.')
            rows = bus_ids.get_indexer(buses.bus)
            if len(bus_ids) != len(buses) or (rows < 0).any():
                raise ValueError('The geographic allocation and electrical model need matching bus IDs.')
            for key in AREAS:
                ids = source[key+'_ids'].astype(str)
                length = 5 if key == 'zip' else 12
                if (len(ids) == 0 or len(set(ids)) != len(ids) or
                        any(a != 'UNASSIGNED' and (len(a) != length or not a.isdecimal()) for a in ids)):
                    raise ValueError(f'Invalid or duplicate {key} identifiers in {path}.')
                matrix = csr_matrix((source[key+'_data'], source[key+'_indices'], source[key+'_indptr']),
                                    shape=(len(bus_ids),len(ids)))
                matrix.check_format(full_check=True)
                matrix = matrix[rows]
                if not np.isfinite(matrix.data).all() or (matrix.data < 0).any():
                    raise ValueError(f'Invalid {key} area shares in {path}.')
                active = buses.base_mw.to_numpy() > 0
                row_sum = np.asarray(matrix.sum(axis=1)).ravel()
                if not np.allclose(row_sum[active], 1., rtol=0, atol=1e-10):
                    raise ValueError(f'Each load bus needs {key} shares totaling one, including unassigned load.')
                self.ids[key] = ids
                self.matrix[key] = matrix

    def __enter__(self):
        if self.stage is None:
            raise ValueError('A run output directory is required to write geographic results.')
        self.files = ExitStack()
        return self

    def __exit__(self, *exc):
        return self.files.__exit__(*exc)

    def start(self, draw_ids, weights, ratios, starts, dt):
        self.draw_ids, self.weights, self.ratios = draw_ids, weights, ratios
        self.starts, self.dt = starts, dt
        self.network_energy = np.zeros(len(draw_ids))
        self.flood_energy = {}
        self.maximum_mw = -np.inf
        self.peak_snapshots = {}
        self.archives, self.energy, self.peak, self.requested = {}, {}, {}, {}
        for key, ids in self.ids.items():
            path = self.stage/f'{key}_draw_intervals.npz'
            archive = self.files.enter_context(ZipFile(path, 'x', compression=ZIP_DEFLATED, compresslevel=1))
            self.archives[key] = archive
            self.energy[key] = np.zeros((len(draw_ids),len(ids)))
            self.peak[key] = np.zeros_like(self.energy[key])
            self.requested[key] = np.zeros(len(ids))
            metadata = dict(area_ids=ids, draw_ids=draw_ids, likelihood_ratio=ratios,
                            normalized_weight=weights, start_utc=[t.isoformat() for t in starts],
                            start_hour=np.arange(len(starts))*dt, duration_h=np.full(len(starts),dt))
            for name,data in metadata.items():
                _save_array(archive,name,data)
        self.interval_csv = self.files.enter_context(gzip.open(self.stage/'zip_interval_statistics.csv.gz',
                                                              'xt', compresslevel=1))

    def interval(self, t, bus_shed, load, losses, *, flood_impact=None):
        """Allocate all draws *before* averaging buses or aggregating to stations."""
        sparse_shed = csr_matrix(bus_shed)
        if flood_impact is not None:
            impact = csr_matrix(flood_impact)
            net_mw = flood_impact.sum(axis=1)
        losses = np.asarray(losses)
        self.network_energy += self.dt * losses
        interval_max = losses.max()
        # Dispatches arrive chronologically. A strict increase keeps the earlier
        # time in a tie, regardless of draw order or sampling weights.
        new_maximum = interval_max > self.maximum_mw
        if new_maximum:
            low, high, info = _peak_interval(losses, self.draw_ids, self.weights, t,
                                             self.starts[t].isoformat(), t*self.dt, self.dt)
            self.maximum_mw = interval_max
            self.summary.update(info)
        for key, matrix in self.matrix.items():
            requested = matrix.T @ load
            np.testing.assert_allclose(requested.sum(), load.sum(), rtol=1e-10, atol=1e-7)
            self.requested[key] += self.dt * requested
            allocated = (sparse_shed @ matrix).tocsc()
            allocated.eliminate_zeros()
            active = np.flatnonzero(np.diff(allocated.indptr))
            mw = allocated[:,active].toarray()
            np.testing.assert_allclose(mw.sum(axis=1), losses, rtol=1e-10, atol=1e-7)
            if new_maximum:
                self.peak_snapshots[key] = _area_snapshot(mw, active, requested, low, high, self.weights)
            self.energy[key][:,active] += self.dt * mw
            self.peak[key][:,active] = np.maximum(self.peak[key][:,active], mw)
            archive = self.archives[key]
            suffix = f'{t:04d}'
            _save_array(archive, 'active_area_index_' + suffix, active)
            _save_array(archive, 'unserved_mw_' + suffix, mw)
            _save_array(archive, 'requested_mw_' + suffix, requested)
            if flood_impact is not None:
                area_delta = (impact @ matrix).tocsc()
                area_delta.eliminate_zeros()
                changed = np.flatnonzero(np.diff(area_delta.indptr))
                delta = area_delta[:,changed].toarray()
                np.testing.assert_allclose(delta.sum(axis=1),net_mw,rtol=1e-10,atol=1e-7)
                _save_array(archive,'flood_attributable_area_index_'+suffix,changed)
                _save_array(archive,'flood_attributable_mw_'+suffix,delta)
                if key not in self.flood_energy:
                    self.flood_energy[key] = np.zeros_like(self.energy[key])
                self.flood_energy[key][:,changed] += self.dt*delta
            if key == 'zip':
                records = dict(start_utc=self.starts[t].isoformat(), start_hour=t*self.dt, duration_h=self.dt,
                               zip_code=self.ids[key], requested_mw=requested)
                for name, values in _distribution(mw, self.weights, 'mw').items():
                    column = np.zeros(len(requested))
                    column[active] = values
                    records[name] = column
                if flood_impact is not None:
                    for name, values in _distribution(delta,self.weights,'mw','flood_attributable').items():
                        column = np.zeros(len(requested))
                        column[changed] = values
                        records[name] = column
                pd.DataFrame(records).to_csv(self.interval_csv, index=False, header=(t==0))

    def finish(self):
        least = int(self.network_energy.argmin())
        worst = int(self.network_energy.argmax())
        least_id, worst_id = int(self.draw_ids[least]), int(self.draw_ids[worst])
        files = {}
        for key, ids in self.ids.items():
            archive = self.archives[key]
            energy, peak = self.energy[key], self.peak[key]
            np.testing.assert_allclose(energy.sum(axis=1), self.network_energy, rtol=1e-10, atol=1e-7)
            for name, values in dict(unserved_mwh=energy, peak_unserved_mw=peak, requested_mwh=self.requested[key],
                                     least_draw_id=least_id, worst_draw_id=worst_id).items():
                _save_array(archive,name,values)
            if key in self.flood_energy:
                _save_array(archive,'flood_attributable_mwh',self.flood_energy[key])
            columns = {AREAS[key]: ids,'requested_mwh': self.requested[key],
                       'least_draw_unserved_mwh': energy[least],'worst_draw_unserved_mwh': energy[worst],
                       **self.peak_snapshots[key]}
            # Work in chunks so event quantiles need bounded sorting space for statewide block groups.
            chunks = []
            for start in range(0,len(ids),512):
                selection = slice(start,start+512)
                stats = _distribution(energy[:,selection], self.weights, 'mwh')
                if key in self.flood_energy:
                    stats.update(_distribution(self.flood_energy[key][:,selection],self.weights,'mwh','flood_attributable'))
                stats['mean_unserved_mw'] = stats['mean_unserved_mwh'] / (len(self.starts)*self.dt)
                stats['mean_peak_unserved_mw'] = self.weights @ peak[:,selection]
                chunks.append(pd.DataFrame({**{k:v[selection] for k,v in columns.items()}, **stats}))
            summary_path = f'{key}_event_summary.csv'
            pd.concat(chunks, ignore_index=True).to_csv(self.stage/summary_path, index=False)
            files[key] = dict(draws=f'{key}_draw_intervals.npz', event_summary=summary_path,
                              geographic_areas=int(np.sum(ids!='UNASSIGNED')),
                              includes_unassigned=bool('UNASSIGNED' in ids))
        with gzip.open(self.stage/'zip_draw_events.csv.gz','xt',compresslevel=1) as csv:
            for i, draw in enumerate(self.draw_ids):
                records = dict(draw=draw, zip_code=self.ids['zip'], likelihood_ratio=self.ratios[i],
                               normalized_weight=self.weights[i], unserved_mwh=self.energy['zip'][i],
                               peak_unserved_mw=self.peak['zip'][i])
                if 'zip' in self.flood_energy:
                    records['flood_attributable_mwh'] = self.flood_energy['zip'][i]
                pd.DataFrame(records).to_csv(csv,index=False,header=(i==0))
        files['zip'].update(draw_events='zip_draw_events.csv.gz', interval_statistics='zip_interval_statistics.csv.gz')
        self.summary.update(least_draw_id=least_id, worst_draw_id=worst_id,
                            least_statewide_unserved_mwh=float(self.network_energy[least]),
                            worst_statewide_unserved_mwh=float(self.network_energy[worst]),
                            mean_statewide_unserved_mwh=float(self.weights @ self.network_energy), files=files)
