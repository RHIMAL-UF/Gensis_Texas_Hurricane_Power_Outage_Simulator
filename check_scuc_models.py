"""Exercise both power models on small examples with known solutions."""
import argparse
import numpy as np
import pandas as pd

from power_models import dispatch
from solver_backends import resolve_solver


def model_checks(dc_solver=None):
    assert resolve_solver('dc') == 'highs'
    assert resolve_solver('dc','cplex') == 'cplex'
    assert resolve_solver('scuc') == 'cplex'
    # One generator can supply a second bus over a single circuit.
    buses = pd.DataFrame({'bus': [1, 2]})
    generators = pd.DataFrame([dict(bus=1, min_mw=0., max_mw=100., ramp_mw_h=1.,
                                    min_up_h=24, min_down_h=3, start_cost=5., stop_cost=5.,
                                    fixed_cost_h=0., price1=1., price2=2., price3=3., price4=4.)])
    lines = pd.DataFrame({'x_pu':[.1], 'limit_mw':[100.]})
    grid = buses, generators, lines, np.array([0]), np.array([[0, 1]])
    for label, rating, line_failed, ramp, initial_mw, minimum, tenure, expected in [
        ('Deliverable demand', 100., False, 100., 0., 0., 100, (0., 0.)),
        ('Line limited to 12 MW', 12., False, 100., 0., 0., 100, (18., 18.)),
        ('Start from zero at 1 MW/hour', 100., False, 1., 0., 0., 100, (0., 27.)),
        ('Disconnected load and early generator trip', 100., True, 1., 10., 5., 1, (30., 30.)),
    ]:
        generators.loc[0,['ramp_mw_h','min_mw']] = [ramp, minimum]
        lines.loc[0,'limit_mw'] = rating
        previous = np.array([initial_mw > 0]), np.array([initial_mw]), np.array([tenure])
        load = np.array([0.,30.])
        block = load, np.zeros(2, dtype=bool), np.array([line_failed])
        lost = []
        for mode, target in zip(('dc','scuc'), expected):
            blocks = [block,block] if mode == 'scuc' else [block]
            solver = dc_solver if mode == 'dc' else None
            shed, mw, _, trips = dispatch(grid,blocks,mode,previous,solver=solver)
            np.testing.assert_allclose([shed.sum(), mw.sum()+shed.sum()], [target,load.sum()], atol=1e-6)
            assert trips == int(mode == 'scuc' and line_failed)
            lost.append(shed.sum())
        print(f'{label}: DC {lost[0]:g} MW unserved, SCUC {lost[1]:g} MW unserved')

    # One quarter at 1 MW/hour permits exactly 0.25 MW from a zero start.
    generators.loc[0,['ramp_mw_h','min_mw']] = [1.,0.]
    lines.loc[0,'limit_mw'] = 100.
    # A 1 MW demand makes the 0.25 MW start material at the configured 5% cost gap.
    block = np.array([0.,1.]), np.zeros(2,dtype=bool), np.zeros(1,dtype=bool)
    previous = np.array([False]), np.array([0.]), np.array([1000])
    with np.testing.assert_raises_regex(ValueError, 'SCUC requires CPLEX'):
        dispatch(grid,[block],'scuc',previous,solver='highs')
    shed, power, _, _ = dispatch(grid,[block,block],'scuc',previous,duration_h=.25,security=False)
    np.testing.assert_allclose([shed.sum(),power.sum()],[.75,.25],atol=1e-6)
    check_numerical_repair()
    print('All checks passed.')


def check_numerical_repair():
    """An invalid MIP incumbent must be repaired under the original physical limits and gap."""
    from unittest.mock import patch
    from power_models import Problem
    import solver_backends

    # x + on >= 2. Fixing on=1 gives cost 1. Fixing on=0 would cost 2,
    # outside the allowed gap, so that commitment requires a fresh MIP solve.
    problem = Problem()
    on = problem.variables(0, 1, binary=True)
    x = problem.variables(0, 3, cost=1)
    problem.constraints(2, np.inf, [(0, on, 1), (0, x, 1)])
    attempt = solver_backends._cplex_attempt
    for invalid, expected_attempts in [([1., .98], 2), ([0., 1.98], 4)]:
        def inject_first_incumbent(*args, **kwargs):
            if not kwargs.get('numerical_retry'):
                return np.array(invalid), 1.
            return attempt(*args, **kwargs)
        with patch.object(solver_backends, '_cplex_attempt', side_effect=inject_first_incumbent) as calls:
            np.testing.assert_allclose(problem.solve('cplex'), [1., 1.])
            assert calls.call_count == expected_attempts


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--solver', choices=['highs','cplex'], type=str.lower, help='Solver for the DC checks (default HiGHS). SCUC uses CPLEX.')
    model_checks(parser.parse_args().solver)
