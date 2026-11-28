"""Distribution Power Outage Estimator for Houston, August 27, 2017."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

DATA = Path(__file__).resolve().parent / "harvey_estimator_data"
CASES = ("ensemble",)


def estimate(raw=None, *, case="ensemble"):
    """Estimate customer outage percentages from ZIP-level transmission losses.

    raw is an optional DataFrame with zip and raw_unserved_pct (0–100) columns.
    Without raw, replay the archived 200-draw whole-station ensemble. Subsets are supported.
    The returned rows follow the input order. Harvey covariates and fitted
    coefficients are fixed for the August 27 midnight–7 p.m. CDT window.
    """
    if case not in CASES:
        raise ValueError(f"Choose the whole-station ensemble from {CASES}.")
    features = pd.read_csv(DATA / "zip_fit.csv", dtype={"zip": str}).set_index("zip")
    model = json.loads((DATA / "fit.json").read_text())
    if raw is None:
        raw = features[["reference_unserved_pct"]].rename(columns={"reference_unserved_pct": "raw_unserved_pct"}).reset_index()
    result = raw[["zip", "raw_unserved_pct"]].copy()
    result["zip"] = result["zip"].astype(str)
    if result.empty or result.zip.duplicated().any() or not result.zip.isin(features.index).all():
        raise ValueError("Supply unique ZIPs from the Houston case and at least one row.")
    loss = pd.to_numeric(result.raw_unserved_pct, errors="raise").to_numpy(dtype=float)
    if not (np.isfinite(loss) & (loss >= 0) & (loss <= 100)).all():
        raise ValueError("raw_unserved_pct must contain finite percentages between 0 and 100.")
    x = features.loc[result.zip]
    log_rate = x["fitted_offset"].to_numpy() + model["station_log_offset"] * np.log1p(loss)
    result["estimated_customer_outage_pct"] = np.clip(np.expm1(log_rate), 0, 100)
    return result


def write_run_estimates(folder, bus_ids, shedding, demand, starts):
    """Allocate interval energy to Houston ZIPs over the estimator's fitted window."""
    start = pd.Timestamp("2017-08-27 05:00:00Z")
    end = pd.Timestamp("2017-08-28 00:00:00Z")
    block = starts[1]-starts[0] if len(starts)>1 else pd.Timedelta(starts.freq or "3h")
    overlap = np.array([max(0, (min(t + block, end) - max(t, start)) / pd.Timedelta(hours=1))
                        for t in starts])
    if not np.isclose(overlap.sum(), 19, rtol=0, atol=1e-9):
        filename = "Harvey historical reference ZIP estimates.csv"
        estimate().to_csv(folder / filename, index=False)
        return filename

    with np.load(DATA / "zip_allocation.npz") as allocation:
        positions = pd.Index(bus_ids).get_indexer(allocation["ids"])
        if len(positions) != len(bus_ids) or (positions < 0).any():
            raise ValueError("ZIP estimates require the original Texas 2000 bus IDs.")
        active = allocation["active"]
        sites = allocation["bs"][active]
        weights = allocation["cross"][:-1]
        def zip_energy(intervals):
            energy = (overlap @ np.asarray(intervals))[positions[active]]
            by_site = np.bincount(sites, weights=energy, minlength=weights.shape[1])
            return weights @ by_site

        lost, requested = zip_energy(shedding), zip_energy(demand)
        supported = requested > 0
        raw = pd.DataFrame({"zip": allocation["zips"][supported],
                            "raw_unserved_pct": np.clip(100 * lost[supported] / requested[supported], 0, 100)})
    filename = "Houston ZIP outage estimates.csv"
    if raw.empty:
        raw["estimated_customer_outage_pct"] = np.nan
        estimates = raw
    else:
        estimates = estimate(raw)
    estimates.to_csv(folder / filename, index=False)
    return filename


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=CASES, default="ensemble")
    parser.add_argument("--input", type=Path, help="CSV with zip and raw_unserved_pct columns")
    parser.add_argument("--output", type=Path, help="Write estimates to this CSV (default: standard output)")
    args = parser.parse_args()
    inputs = pd.read_csv(args.input, dtype={"zip": str}) if args.input else None
    estimate(inputs, case=args.case).to_csv(args.output or sys.stdout, index=False)


if __name__ == "__main__":
    main()
