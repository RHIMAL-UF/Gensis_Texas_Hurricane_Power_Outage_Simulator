"""Check DC dispatch against known two-bus network solutions."""
import argparse
import numpy as np
import pandas as pd

from power_models import dispatch
from solver_backends import resolve_solver


def model_checks(solver=None):
    assert resolve_solver('dc') == 'highs'
    assert resolve_solver('dc', 'cplex') == 'cplex'
    buses = pd.DataFrame({'bus': [1, 2]})
    generator = pd.DataFrame({'bus': [1], 'max_mw': [100.]})
    lines = pd.DataFrame({'x_pu': [.1], 'limit_mw': [100.]})
    grid = buses, generator, lines, np.array([0]), np.array([[0, 1]])
    load = np.array([0., 30.])
    for rating, line_failed, station_failed, expected_shed in [
        (100., False, False, 0.), (12., False, False, 18.),
        (100., True, False, 30.), (100., False, True, 30.)
    ]:
        lines.loc[0, 'limit_mw'] = rating
        failed = np.array([station_failed, False])
        block = load, failed, np.array([line_failed])
        shed, mw, _, _ = dispatch(grid, [block], solver=solver)
        np.testing.assert_allclose([shed.sum(), mw.sum() + shed.sum()],
                                   [expected_shed, load.sum()], atol=1e-6)
    print('Passed DC capacity, branch limits, line loss and generating-station loss.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--solver', choices=['highs','cplex'], help='Default HiGHS.')
    model_checks(parser.parse_args().solver)
