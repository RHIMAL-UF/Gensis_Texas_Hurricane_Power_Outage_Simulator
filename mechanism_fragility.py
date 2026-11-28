"""Depth-conditioned local service loss. All heights and heads are in metres."""
from dataclasses import dataclass
from pathlib import Path
import json
import numpy as np
from scipy.special import ndtr, ndtri, log_ndtr


@dataclass(frozen=True)
class Ingress:
    entry_m: float
    internal_m: float

    @property
    def contact(self):
        return max(self.entry_m, self.internal_m)


@dataclass(frozen=True)
class Prototype:
    room: Ingress
    panel: Ingress
    transformer: Ingress
    live_part: float
    gap: float
    cv: float
    p10: float
    p90: float

    def __post_init__(self):
        features = (self.room, self.panel, self.transformer)
        levels = [x for f in features for x in (f.entry_m, f.internal_m)]
        values = levels + [self.live_part, self.gap, self.cv, self.p10, self.p90]
        if not np.all(np.isfinite(values)) or min(levels) < 0:
            raise ValueError("Use finite feature elevations relative to non-basement grade.")
        if not self.live_part > self.gap > 0 or self.cv <= 0:
            raise ValueError("Clearance needs a positive dry margin and dispersion.")
        if not (0 < self.p10 < self.p90):
            raise ValueError("Positive, ordered residual-head quantiles are required.")

    @classmethod
    def read(cls, path=Path(__file__).with_name("prototype.json")):
        raw = json.loads(Path(path).read_text())
        features = [Ingress(raw[k]["entry_m"], raw[k]["internal_m"])
                    for k in ("room", "panel", "transformer")]
        e, r = raw["clearance"], raw["residual_head_m"]
        return cls(*features, e["live_part_m"], e["dielectric_gap_m"],
                   e["base_cv"], r["p10"], r["p90"])

    @property
    def residual_parameters(self):
        beta = np.log(self.p90 / self.p10) / (ndtri(.90) - ndtri(.10))
        return np.sqrt(self.p10 * self.p90), beta

    @property
    def clearance(self):
        return self.live_part - self.gap


def checked_depth(value):
    depth = np.asarray(value, dtype=float)
    if np.any(~np.isfinite(depth)) or np.any(depth < 0):
        raise ValueError("Expected finite nonnegative depths in metres.")
    return depth


def event_peak(depth, prewindow_peak):
    """Running maximum, time on axis 0; the pre-window peak seeds the first state."""
    depth, pre = checked_depth(depth), checked_depth(prewindow_peak)
    if depth.shape[1:] != pre.shape or not depth.shape[0]:
        raise ValueError("Supply one pre-window peak per depth history.")
    return np.maximum.accumulate(np.maximum(depth, pre), axis=0)


def feature_raises(model, target, scope):
    """An unassigned station may use zero target. Each protected assembly moves rigidly."""
    target = checked_depth(target)
    if scope not in ("all", "controls"):
        raise ValueError("Choose all features or controls only.")
    fixed = np.zeros_like(target)
    return tuple(np.maximum(target - base, 0) if scope == "all" or j < 2 else fixed
                 for j, base in enumerate((model.room.contact, model.panel.contact,
                                           model.transformer.contact, model.clearance)))


def positive_lognormal_cdf(x, median, beta):
    x = np.asarray(x, dtype=float)
    log_ratio = np.log(np.where(x > 0, x, median)) - np.log(median)
    return np.where(x > 0, ndtr(log_ratio / beta), 0.0)


def linear_station_probability(peak_depth):
    """Project transcription of the Asaridis et al. high-voltage curve, Figure 3."""
    return np.clip((checked_depth(peak_depth) - 0.20) / 2.80, 0., 1.)


def whole_station_probability(peak_depth, upper_beta=0.4, median=1.2, lower_beta=0.4):
    """Archived Tiwari–Wang whole-station curve for above-grade depth in metres."""
    if any(not np.isfinite(x) or x <= 0 for x in (median,lower_beta,upper_beta)):
        raise ValueError("Median depth and both log dispersions must be finite and positive.")
    depth = checked_depth(peak_depth)
    return positive_lognormal_cdf(depth, median=median, beta=np.where(depth>median,upper_beta,lower_beta))


def component_cdfs(model, depth, target=0., scope="all", head_scale=1.):
    h = checked_depth(depth)
    if not np.isfinite(head_scale) or head_scale < 0:
        raise ValueError("Residual-head multiplier must be finite and nonnegative.")
    median, beta = model.residual_parameters
    raises = feature_raises(model, target, scope)
    probs = []
    for feature, lift in zip((model.room, model.panel, model.transformer), raises):
        x = h - (feature.contact + lift)
        prob = (x >= 0) if head_scale == 0 else positive_lognormal_cdf(x, median * head_scale, beta)
        probs.append(np.where(h > 0, prob, 0.0))
    # Condition the original electrical capacity on positivity, then translate it.
    mu, sd = model.clearance, model.cv * model.clearance
    tail = ndtr(-mu / sd)
    cdf = (ndtr((h - raises[3] - mu) / sd) - tail) / (1.0 - tail)
    return (*probs, np.clip(cdf, 0., 1.))


def _shared_and_bay_survival(model, depth, target, scope, topology, head_scale):
    room, panel, transformer, electric = component_cdfs(model, depth, target, scope, head_scale)
    bay_survives = (1. - panel) * (1. - transformer) * (1. - electric)
    if topology == "separate":
        bay_survives = bay_survives * (1. - room)
        room = 0.
    elif topology != "shared":
        raise ValueError("Choose shared or separate control rooms.")
    return room, bay_survives


def total_loss_bounds(model, depth, target=0., scope="all", topology="shared", head_scale=1.):
    """Pointwise Fréchet bounds for unknown dependence between the two bay outcomes."""
    q, s = _shared_and_bay_survival(model, depth, target, scope, topology, head_scale)
    return q + (1. - q) * np.maximum(0., 1. - 2. * s), q + (1. - q) * (1. - s)


def service_probabilities(model, depth, target=0., scope="all", topology="shared",
                          head_scale=1., matched_bays=False):
    """Return (partial-only, total) at a depth or array of running peak depths."""
    room, bay_survives = _shared_and_bay_survival(model, depth, target, scope, topology, head_scale)
    bay_loss = 1. - bay_survives
    if matched_bays:
        return np.zeros_like(bay_survives), room + (1. - room) * bay_loss
    return (1. - room) * 2. * bay_survives * bay_loss, room + (1. - room) * bay_loss**2


def draw_components(model, rng, size):
    """Base draws for two bays. Reuse the same tuple at every time and intervention."""
    median, beta = model.residual_parameters
    residuals = rng.lognormal(np.log(median), beta, (3, 2, size))
    mu, sd = model.clearance, model.cv * model.clearance
    lo = ndtr(-mu / sd)
    u = np.maximum(rng.random((2, size)), np.finfo(float).eps)
    electrical = mu + sd * ndtri(lo + (1. - lo) * u)
    return residuals, electrical


def service_capacities(model, draws, target=0., scope="all", topology="shared",
                       head_scale=1., matched_bays=False):
    """First-bay and both-bay loss capacities, for a scalar target."""
    if np.ndim(target) or not np.isfinite(head_scale) or head_scale < 0:
        raise ValueError("Use a scalar target and a nonnegative residual-head multiplier.")
    lifts = feature_raises(model, target, scope)
    residuals, electrical = draws
    room, panel, transformer = (
        f.contact + lift + head_scale * r
        for f, lift, r in zip((model.room, model.panel, model.transformer), lifts, residuals))
    bay = np.minimum(np.minimum(panel, transformer), electrical + lifts[3])
    if topology == "separate":
        bay = np.minimum(bay, room)
    elif topology == "shared":
        bay = np.minimum(bay, room[0])
    else:
        raise ValueError("Choose shared or separate control rooms.")
    if matched_bays:
        return bay[0], bay[0]
    return bay.min(axis=0), bay.max(axis=0)


def ingress_log_likelihood(known_contact, last_working, first_failed, median, beta):
    """Independent units, one record per exposure. NaN indicates an open censoring end.

    Supply exterior equivalent depths and a known contact for each observation.
    A finite pair means capacity in (last_working, first_failed]. A lone last_working
    is right-censored and a lone first_failed is left-censored. Returns log likelihood.
    """
    if not np.all(np.isfinite([median, beta])) or min(median, beta) <= 0:
        raise ValueError("Median residual and log dispersion must be positive.")
    b, lo, hi = np.broadcast_arrays(checked_depth(known_contact), last_working, first_failed)
    left, right = np.isnan(lo), np.isnan(hi)
    if (np.any(left & right) or np.any(lo >= hi) or np.any(lo < 0) or np.any(hi < 0)
            or np.any(np.isinf(lo)) or np.any(np.isinf(hi))):
        raise ValueError("Invalid observation or censoring limits.")
    def z(depth):
        x = depth - b
        return np.where(x > 0, (np.log(np.where(x > 0, x, 1.)) - np.log(median)) / beta, -np.inf)
    zl, zh = z(lo), z(hi)
    # For intervals in the upper tail, difference survivor functions for precision.
    a = np.where(zl > 0, log_ndtr(-zl), log_ndtr(zh))
    c = np.where(zl > 0, log_ndtr(-zh), log_ndtr(zl))
    with np.errstate(divide="ignore", invalid="ignore"):
        interval = np.where(np.isneginf(a), -np.inf, a + np.log(-np.expm1(c - a)))
    return np.where(left, log_ndtr(zh), np.where(right, log_ndtr(-zl), interval)).sum()
