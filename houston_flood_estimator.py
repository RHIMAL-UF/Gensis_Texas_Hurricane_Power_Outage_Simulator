"""Houston ZIP customer outage estimates from event-specific station depths and grid losses."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

DATA = Path(__file__).resolve().parent / "harvey_estimator_data"


def zip_weights(buses, station_ids):
    """Allocate each bus's demand and monitored station exposure to Houston ZIPs."""
    with np.load(DATA / "zip_allocation.npz") as a:
        positions = pd.Index(buses.bus).get_indexer(a["ids"])
        if len(positions) != len(buses) or (positions < 0).any():
            raise ValueError("Houston ZIP allocation requires the original Texas 2000 bus IDs.")
        active = a["active"]
        indices = positions[active]
        bus_weights = np.zeros((len(a["zips"]), len(buses)))
        bus_weights[:, indices] = a["cross"][:-1, a["bs"][active]]
        zips = a["zips"]
    base = bus_weights * buses.base_mw.to_numpy()
    totals = base.sum(axis=1)
    grouped = pd.DataFrame(base.T).groupby(buses.station.to_numpy()).sum()
    station_weights = grouped.reindex(station_ids, fill_value=0).to_numpy().T
    station_weights /= np.where(totals > 0, totals, 1)[:, None]
    return zips, bus_weights, station_weights


def predictors(loss_pct, depth_m):
    return np.column_stack((np.log1p(loss_pct), np.log1p(depth_m)))


def write_flood_estimates(folder, buses, shedding, demand, starts, hourly):
    """Estimate one rate per ZIP and Houston local day, including partial days."""
    zips, bus_weights, station_weights = zip_weights(buses, hourly.columns)
    dt = (starts[1]-starts[0])/pd.Timedelta(hours=1) if len(starts)>1 else len(hourly)/len(starts)
    if len(hourly) != dt * len(starts):
        raise ValueError("Houston flood estimates require one station depth per simulated hour.")
    times = pd.date_range(starts[0], periods=len(hourly), freq="h")
    dates = times.tz_convert("America/Chicago").date
    fit = json.loads((DATA / "houston_flood_fit.json").read_text())
    rows = []
    for day in np.unique(dates):
        mask = dates == day
        hours = np.repeat(mask,round(1/dt))*dt if dt<=1 else mask.reshape(-1, 3).sum(axis=1)
        requested = bus_weights @ (hours @ np.asarray(demand))
        lost = bus_weights @ (hours @ np.asarray(shedding))
        supported = requested > 0
        loss_pct = np.clip(100 * lost[supported] / requested[supported], 0, 100)
        depth = station_weights[supported] @ hourly.loc[mask].max().to_numpy()
        prediction = predictors(loss_pct, depth) @ fit["coefficients"]
        rows.append(pd.DataFrame({
            "zip": zips[supported], "houston_date": day, "hours_covered": int(mask.sum()),
            "raw_unserved_pct": loss_pct, "weighted_station_peak_depth_m": depth,
            "station_coverage_pct": 100 * station_weights[supported].sum(axis=1),
            "estimated_customer_outage_pct": np.clip(np.expm1(prediction), 0, 100)}))
    filename = "Houston ZIP outage estimates.csv"
    pd.concat(rows, ignore_index=True).to_csv(folder / filename, index=False)
    return filename
