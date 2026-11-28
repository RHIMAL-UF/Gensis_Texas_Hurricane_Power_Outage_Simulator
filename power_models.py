"""Lossless DC dispatch on the grid surviving each storm realization."""
import numpy as np
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.csgraph import connected_components

from solver_backends import SOLVERS, resolve_solver


class Problem:
    def __init__(self):
        self.cost, self.lo, self.hi = [], [], []
        self.rows, self.cols, self.values = [], [], []
        self.lower, self.upper = [], []

    def variables(self, lower, upper, cost=0):
        lower, upper, cost = np.broadcast_arrays(lower, upper, cost)
        first = len(self.cost)
        self.lo.extend(lower.ravel())
        self.hi.extend(upper.ravel())
        self.cost.extend(cost.ravel())
        return np.arange(first, first + cost.size).reshape(cost.shape)

    def constraints(self, lower, upper, terms):
        lower, upper = np.broadcast_arrays(lower, upper)
        offset = len(self.lower)
        self.lower.extend(lower.ravel())
        self.upper.extend(upper.ravel())
        for rows, cols, values in terms:
            rows, cols, values = np.broadcast_arrays(rows, cols, values)
            self.rows.extend(offset + rows.ravel())
            self.cols.extend(cols.ravel())
            self.values.extend(values.ravel())

    def solve(self, solver):
        matrix = coo_matrix((self.values, (self.rows, self.cols)),
                            shape=(len(self.lower), len(self.cost))).tocsc()
        values = SOLVERS[solver](self, matrix)
        if (not np.isfinite(values).all() or np.any(values < np.asarray(self.lo) - .001)
                or np.any(values > np.asarray(self.hi) + .001)):
            raise RuntimeError('Power schedule failed the variable limits check.')
        activity = matrix @ values
        if (np.any(activity < np.asarray(self.lower) - .001)
                or np.any(activity > np.asarray(self.upper) + .001)):
            raise RuntimeError('Power schedule failed the physical constraint check.')
        return values


def dispatch(grid, blocks, mode='dc', previous=None, *, solver=None, duration_h=3):
    """Minimize unmet demand at the first interval on the realized network."""
    solver = resolve_solver(mode, solver)
    buses, gen, lines, generators_at, ends = grid
    n = len(buses)
    bus_rows = np.arange(n)
    pmax = gen.max_mw.to_numpy()
    problem = Problem()
    load, failed_bus, failed_line = blocks[0]
    active = ~(failed_line | failed_bus[ends].any(axis=1))
    f, to = ends[active].T
    conductance = 100 / lines.x_pu.to_numpy()[active]
    ratings = lines.limit_mw.to_numpy()[active]
    edge_rows = np.arange(len(f))
    available = ~failed_bus[generators_at]
    graph = csr_matrix((np.ones(len(f)), (f, to)), shape=(n, n))
    _, islands = connected_components(graph, directed=False)
    refs = np.unique(islands, return_index=True)[1]
    angle_lo, angle_hi = np.full(n, -np.inf), np.full(n, np.inf)
    angle_lo[refs] = angle_hi[refs] = 0
    angle = problem.variables(angle_lo, angle_hi)
    shed = problem.variables(np.where(failed_bus, load, 0), load, cost=1)
    power = problem.variables(np.zeros(len(gen)), pmax * available)
    if 'shift_rad' in lines:
        # Explicit flow variables keep small transformer reactances out of
        # the nodal-balance coefficients and include off-nominal phase shifts.
        flow = problem.variables(-ratings,ratings)
        shift = lines.shift_rad.to_numpy()[active]
        problem.constraints(shift,shift,[(edge_rows,angle[f],1),(edge_rows,angle[to],-1),
                                         (edge_rows,flow,-1/conductance)])
        problem.constraints(load,load,[(bus_rows,shed,1),(generators_at,power,1),
                                       (f,flow,-1),(to,flow,1)])
    else:
        problem.constraints(-ratings, ratings, [(edge_rows, angle[f], conductance),
                                                (edge_rows, angle[to], -conductance)])
        problem.constraints(load, load, [(bus_rows, shed, 1), (generators_at, power, 1),
                            (f, angle[f], -conductance), (f, angle[to], conductance),
                            (to, angle[f], conductance), (to, angle[to], -conductance)])
    x = problem.solve(solver)
    return np.maximum(x[shed], 0), np.maximum(x[power], 0), None, 0
