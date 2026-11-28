"""Monte Carlo weights and control-variate estimates for damaged facility counts."""
import numpy as np
import pandas as pd


def normalized_draw_weights(ratios, count):
    """Normalize target/proposal likelihood ratios while avoiding overflow in their sum."""
    ratios = np.asarray(ratios, dtype=float)
    if ratios.shape != (count,) or not np.isfinite(ratios).all() or (ratios < 0).any():
        raise ValueError('Supply one finite, nonnegative likelihood ratio per draw.')
    maximum = ratios.max()
    if maximum <= 0:
        raise ValueError('At least one draw needs positive target probability.')
    scaled = ratios / maximum
    return scaled / scaled.sum()


def _damage_estimate(counts, centered_control, coefficient):
    """Use fixed, model-derived coefficients with independent random draws."""
    adjusted = counts - coefficient[..., None] * centered_control
    root_n = np.sqrt(len(centered_control))
    return dict(raw_mean=counts.mean(axis=-1), adjusted_mean=adjusted.mean(axis=-1),
                raw_standard_error=counts.std(axis=-1, ddof=1) / root_n,
                adjusted_standard_error=adjusted.std(axis=-1, ddof=1) / root_n,
                coefficient=coefficient)


def control_variate_damage(traces, sampling_info):
    """Estimate mean damage at each dispatch start and over the event.

    For a persistent Bernoulli asset failure, Cov(I_t, I_T) = p_t*(1-p_T).
    Independent asset thresholds make the covariance with final total damage
    additive. The resulting coefficients are fixed before observing the draws.
    """
    draw_ids = sampling_info['draw_ids']
    if sampling_info['method'] != 'control-variate' or len(draw_ids) < 2:
        raise ValueError('Control-variate estimates require an ensemble of independent random draws.')
    stations = traces.pivot(index='start_hour', columns='draw', values='flood_failed_stations')
    lines = traces.pivot(index='start_hour', columns='draw', values='wind_failed_lines')
    stations = stations.loc[:, draw_ids]
    starts = stations.index
    counts_stations = stations.to_numpy(dtype=float)
    counts_lines = lines.loc[starts, draw_ids].to_numpy(dtype=float)
    totals = counts_stations + counts_lines
    durations = traces.groupby('start_hour').duration_h.first().loc[starts].to_numpy()
    expectation = float(sampling_info['control_expectation'])
    control = np.asarray(sampling_info['control_values'])
    if not np.array_equal(control, totals[-1]):
        raise ValueError('The control sample must match total failed facilities at the last dispatch.')
    covariance_stations = np.asarray(sampling_info['control_cov_stations'], dtype=float)
    covariance_lines = np.asarray(sampling_info['control_cov_lines'], dtype=float)
    for covariance in (covariance_stations, covariance_lines):
        if covariance.shape != (len(starts),) or not np.isfinite(covariance).all() or (covariance < 0).any():
            raise ValueError('Control covariance must be finite and nonnegative for every dispatch start.')
    covariance_total = covariance_stations + covariance_lines
    variance = float(covariance_total[-1])
    centered = control - expectation
    tables = []
    for group, counts, covariance in [('substation', counts_stations, covariance_stations),
                                      ('circuit', counts_lines, covariance_lines),
                                      ('total', totals, covariance_total)]:
        coefficient = covariance / variance if variance > 0 else np.zeros_like(covariance)
        estimates = _damage_estimate(counts, centered, coefficient)
        tables.append(pd.DataFrame(dict(start_hour=starts, duration_h=durations,
                                        asset_group=group, **estimates)))
    duration_share = durations / durations.sum()
    total_coefficient = float(duration_share @ covariance_total) / variance if variance > 0 else 0.
    time_average = _damage_estimate(duration_share @ totals, centered, np.asarray(total_coefficient))
    summary = dict(control='total failed stations and wind circuits at the last dispatch start',
                   control_expectation=expectation, control_variance=variance,
                   control_sample_mean=float(control.mean()),
                   time_average_damaged_facilities={k:float(v) for k,v in time_average.items()})
    return pd.concat(tables,ignore_index=True).sort_values(['start_hour','asset_group']), summary
