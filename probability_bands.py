"""Probability bands shared by the wind assignment and the facility-count figure."""
import numpy as np


BAND_EDGES = [0, .2, .4, .6, .8, 1]
BAND_LABELS = ['p = 0', *[f'({lo:g}, {hi:g}]' for lo,hi in zip(BAND_EDGES,BAND_EDGES[1:])]]


def probability_band_indices(probabilities, name):
    probability = np.asarray(probabilities,dtype=float)
    if not np.isfinite(probability).all() or np.any((probability<0) | (probability>1)):
        raise ValueError(f'{name} need finite failure probabilities from 0 to 1.')
    return np.searchsorted(BAND_EDGES,probability,side='left')


def count_by_probability(probabilities, name):
    return np.bincount(probability_band_indices(probabilities,name),minlength=len(BAND_EDGES))
