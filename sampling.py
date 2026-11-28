"""Draw persistent asset failure thresholds and retain their sampling probabilities."""
import hashlib

import numpy as np


DRAW_COUNT = 200
DEFAULT_SEED = 20261124
METHODS = ('lhs', 'random', 'control-variate', 'importance')
TILT_ODDS = 3.
MAX_TILTED_ASSETS = 8


def independent_wind_thresholds(keys, draw=None, seed=DEFAULT_SEED):
    """Keep the historical keyed PCG64 stream for each circuit."""
    if draw is not None and not 1 <= draw <= DRAW_COUNT:
        raise ValueError(f'Choose a wind draw from 1 to {DRAW_COUNT}.')
    data = np.column_stack([np.random.default_rng([seed, *map(int,key)]).random(DRAW_COUNT)
                            for key in keys])
    return data if draw is None else data[draw-1]


def _asset_key(hazard, key):
    return str(key) if hazard == 'flood' else '/'.join(str(int(k)) for k in key)


class SamplingDesign:
    """One joint storm design. A diagnostic selects one row of that same design."""
    def __init__(self, method, seed=DEFAULT_SEED, draw=None, *, stochastic=True):
        if method not in METHODS:
            raise ValueError(f'Choose a sampling method from {", ".join(METHODS)}.')
        if not isinstance(seed, (int, np.integer)) or seed < 0:
            raise ValueError('The sampling seed must be a nonnegative integer.')
        if draw is not None and not 1 <= draw <= DRAW_COUNT:
            raise ValueError(f'Choose a draw from 1 to {DRAW_COUNT}.')
        self.method = method
        self.seed = int(seed)
        self.draw = draw
        self.draw_ids = np.arange(1,DRAW_COUNT+1) if stochastic and draw is None else np.array([draw or 1])
        self.likelihood_weights = np.ones(len(self.draw_ids))
        self.control_values = np.zeros(len(self.draw_ids), dtype=int)
        self.control_expectation = 0.
        self.design = dict(method=method if stochastic else 'deterministic', seed=self.seed,
                           design_draws=DRAW_COUNT if stochastic else 1, hazards={})

    def _rng(self, hazard, asset, purpose):
        # Asset names and the purpose delimit independent streams. Python's
        # process-randomized hash would make diagnostic replays irreproducible.
        label = f'{self.method}\0{hazard}\0{purpose}\0{asset}'.encode('utf-8')
        digest = int.from_bytes(hashlib.blake2b(label,digest_size=16).digest(),'little')
        return np.random.default_rng([self.seed,digest])

    def thresholds(self, hazard, keys, final_probability, impact=None, *, archived=None):
        """Draw uniforms for all assets using final *dispatch* probabilities to target IS."""
        if hazard not in ('flood','wind'):
            raise ValueError('Expected flood or wind thresholds.')
        p = np.asarray(final_probability,dtype=float)
        if p.shape != (len(keys),) or not np.isfinite(p).all() or np.any((p<0)|(p>1)):
            raise ValueError('Each sampled asset needs one final failure probability in [0, 1].')
        details = self.design['hazards'][hazard] = {}
        if self.method in ('random','control-variate'):
            if archived is not None:
                table = np.asarray(archived,dtype=float)
                selected = table[self.draw_ids-1]
                if (selected.shape!=(len(self.draw_ids),len(keys)) or not np.isfinite(selected).all()
                        or np.any((selected<0)|(selected>1))):
                    raise ValueError('Archived thresholds must be in [0, 1] for every selected asset.')
                details['threshold_source'] = 'station_threshold_draws.csv'
                return selected
            if hazard == 'wind':
                return np.atleast_2d(independent_wind_thresholds(keys,self.draw,self.seed))
            return np.stack([np.random.default_rng([self.seed,int(d)]).random(len(keys))
                             for d in self.draw_ids])

        ids = [_asset_key(hazard,key) for key in keys]
        selected = np.empty((len(self.draw_ids), len(ids)))
        for j, asset in enumerate(ids):
            rng = self._rng(hazard,asset,'threshold')
            u = rng.random(DRAW_COUNT)
            if self.method == 'lhs':
                u = (rng.permutation(DRAW_COUNT) + u) / DRAW_COUNT
            selected[:,j] = u[self.draw_ids-1]
        if self.method == 'lhs':
            details['strata_per_asset'] = DRAW_COUNT
            return selected

        if impact is None:
            impact = np.ones(len(ids))
        impact = np.asarray(impact,dtype=float)
        if impact.shape!=p.shape or not np.isfinite(impact).all() or np.any(impact<0):
            raise ValueError('Importance sampling requires nonnegative asset impact proxies.')
        uncertainty = p*(1-p)
        score = uncertainty*impact
        candidates = np.flatnonzero((p>0)&(p<1))
        target = sorted(candidates,key=lambda j:(-score[j],-uncertainty[j],ids[j]))[:MAX_TILTED_ASSETS]
        target_p = p[target]
        # Conditional on failure/survival at the proposal horizon, the entire
        # preceding trajectory has its nominal law. Only the terminal odds change.
        normalizer = 1 + (TILT_ODDS-1)*target_p
        proposal_p = TILT_ODDS*target_p/normalizer
        tilted = self._rng(hazard,'','mixture').random(DRAW_COUNT)[self.draw_ids-1] < .5
        idx = np.ix_(tilted, target)
        u = selected[idx]
        remapped = np.where(u<proposal_p,u*normalizer/TILT_ODDS,
                            target_p+(u-proposal_p)*normalizer)
        selected[idx] = np.minimum(remapped,np.nextafter(1.,0.))
        failures = (selected[:,target] < target_p).sum(axis=1)
        # q/p = (1 + odds**failures / prod(normalizer)) / 2. Evaluate in log space.
        log_tilt = failures*np.log(TILT_ODDS) - np.log1p((TILT_ODDS-1)*target_p).sum()
        self.likelihood_weights *= np.exp(np.log(2.) - np.logaddexp(0.,log_tilt))
        details.update(tilted_mixture_probability=.5, failure_odds_multiplier=TILT_ODDS,
                       selection_proxy=('station base demand MW' if hazard=='flood' else 'circuit rating MW'),
                       targets=[dict(asset=ids[j], nominal_probability=float(p[j]),
                                     tilted_probability=float(q)) for j,q in zip(target,proposal_p)])
        return selected

    def add_control(self, states, expected):
        """Sum the count of failed stations and circuits at the last dispatch."""
        self.control_values += np.atleast_2d(states).sum(axis=1).astype(int)
        self.control_expectation += float(expected)

    def fraction(self, states):
        return np.average(np.atleast_2d(states),axis=0,weights=self.likelihood_weights)
