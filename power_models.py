"""Network-constrained unit commitment and DC dispatch on the same damaged grid."""
import numpy as np
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.csgraph import connected_components

from solver_backends import InfeasibleSchedule, SOLVERS, resolve_solver, solution_error


class Problem:
    def __init__(self):
        self.cost, self.lo, self.hi, self.integer = [], [], [], []
        self.rows, self.cols, self.values = [], [], []
        self.lower, self.upper = [], []

    def variables(self, lower, upper, cost=0, binary=False):
        lower, upper, cost = np.broadcast_arrays(lower, upper, cost)
        first = len(self.cost)
        self.lo.extend(lower.ravel())
        self.hi.extend(upper.ravel())
        self.cost.extend(cost.ravel())
        self.integer.extend([int(binary)] * cost.size)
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
        error = solution_error(self, matrix, values)
        if error is not None:
            raise RuntimeError(error)
        return values


def dispatch(grid, blocks, mode='dc', previous=None, *, solver=None, emergency=False, duration_h=3,
             security=None):
    """Plan two dispatch intervals for SCUC and implement the first decision."""
    solver = resolve_solver(mode, solver)
    buses, gen, lines, generators_at, ends = grid
    n, g = len(buses), len(gen)
    bus_rows, gen_rows = np.arange(n), np.arange(g)
    pmax = gen.max_mw.to_numpy()
    if mode == 'scuc':
        pmin = gen.min_mw.to_numpy()
        ramp = gen.ramp_mw_h.to_numpy() * duration_h
        up = np.ceil(gen.min_up_h / duration_h).to_numpy(int)
        down = np.ceil(gen.min_down_h / duration_h).to_numpy(int)
        prior_on, prior_mw, tenure = previous
    else:
        blocks = blocks[:1]
    problem = Problem()
    decisions = []
    trips = []
    secure = mode=='scuc' and bool(security)
    security_intervals = []
    for t, (load, failed_bus, failed_line) in enumerate(blocks):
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
        shed = problem.variables(np.where(failed_bus, load, 0), load,
                                 duration_h * 1000 * gen[['price1','price2','price3','price4']].to_numpy().max()
                                 if mode == 'scuc' else 1)
        power = problem.variables(np.zeros(g), pmax * available)
        if 'shift_rad' in lines or secure:
            # Explicit flow variables keep small transformer reactances out of
            # the nodal-balance coefficients and include off-nominal phase shifts.
            flow = problem.variables(-ratings,ratings)
            shift = lines.shift_rad.to_numpy()[active] if 'shift_rad' in lines else np.zeros(len(f))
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
        if mode == 'dc':
            decisions.append((shed, power, None))
            continue
        forced_on = prior_on & (tenure + t < up) & available
        forced_off = ~prior_on & (tenure + t < down)
        # In an infeasible window, allow a costly early trip of an online unit.
        # Track trips explicitly, including the implemented interval in output.
        trip = None
        if emergency:
            trip = problem.variables(np.zeros(g), np.ones(g), 1e8, binary=True)
            trips.append(trip)
        on = problem.variables((forced_on & (not emergency)).astype(int), (available & ~forced_off).astype(int),
                               duration_h * gen.fixed_cost_h.to_numpy(), binary=True)
        starts = problem.variables(np.zeros(g), 1, gen.start_cost.to_numpy())
        stops = problem.variables(np.zeros(g), 1, gen.stop_cost.to_numpy())
        terms = [(gen_rows, on, 1), (gen_rows, starts, -1), (gen_rows, stops, 1)]
        rhs = prior_on.astype(float) if t == 0 else np.zeros(g)
        if t:
            terms.append((gen_rows, decisions[-1][2], -1))
        problem.constraints(rhs, rhs, terms)
        problem.constraints(np.zeros(g), np.ones(g), [(gen_rows, starts, 1), (gen_rows, stops, 1)])
        if emergency:
            problem.constraints(np.full(g,-np.inf), np.zeros(g),
                                [(gen_rows,trip,1),(gen_rows,stops,-1)])
            inherited_lock = [(gen_rows,on,1)] + [(gen_rows,event,1) for event in trips]
            problem.constraints(forced_on.astype(int), np.full(g,np.inf), inherited_lock)
        # Costs use the original four segments, with the first covering minimum output.
        widths = np.column_stack([pmin] + [(pmax-pmin)/3]*3)
        segments = problem.variables(np.zeros_like(widths), widths,
                                    duration_h * gen[['price1','price2','price3','price4']].to_numpy())
        problem.constraints(np.zeros(g), np.zeros(g), [(gen_rows, power, -1),
                            (gen_rows[:,None], segments, 1)])
        problem.constraints(np.zeros(g), np.full(g,np.inf), [(gen_rows,power,1),(gen_rows,on,-pmin)])
        problem.constraints(np.full(g,-np.inf), np.zeros(g), [(gen_rows,power,1),(gen_rows,on,-pmax)])
        # Enforce the mandatory first segment whenever a generator runs.
        problem.constraints(np.zeros(g), np.zeros(g), [(gen_rows,segments[:,0],1),(gen_rows,on,-pmin)])
        rr = np.minimum(ramp,pmax)
        ramp_terms = [(gen_rows,power,1)]
        center = prior_mw if t == 0 else np.zeros(g)
        if t:
            ramp_terms.append((gen_rows, decisions[-1][1], -1))
        lower_terms = list(ramp_terms)
        if emergency:
            lower_terms.append((gen_rows,trip,pmax))
        problem.constraints(np.where(available,center-rr,-np.inf),np.full(g,np.inf),lower_terms)
        problem.constraints(np.full(g,-np.inf),center+rr,ramp_terms)
        if t:
            # In a two-block window, a start or stop in the first block can bind the second.
            for lock, event, sign, eligible in [(up, first_starts, -1, available),
                                                 (down, first_stops, 1, np.ones(g,bool))]:
                idx = np.flatnonzero((lock>1) & eligible)
                r = np.arange(len(idx))
                lo, hi = (0, np.inf) if sign == -1 else (-np.inf, 1)
                lock_terms = [(r,on[idx],1),(r,event[idx],sign)]
                if emergency and sign == -1:
                    lock_terms.append((r,trip[idx],1))
                problem.constraints(np.full(len(idx),lo),np.full(len(idx),hi),lock_terms)
        else:
            first_starts, first_stops = starts, stops
        decisions.append((shed,power,on))
        if secure:
            security_intervals.append(security.interval(problem,grid,active,islands,load,flow,power,on,available))
    try:
        rounds = 0
        while True:
            x = problem.solve(solver)
            changed = False
            for interval in security_intervals:
                changed |= interval.separate(problem,x)
            if not changed:
                break
            rounds += 1
    except InfeasibleSchedule:
        if mode == 'scuc' and not emergency:
            return dispatch(grid,blocks,mode,previous,solver=solver,emergency=True,duration_h=duration_h,
                            security=security)
        raise
    if secure:
        security.certify(security_intervals,x,rounds)
    shed, power, on = decisions[0]
    commitment = None if on is None else np.rint(x[on]).astype(bool)
    trip_count = int(np.rint(x[trips[0]]).sum()) if trips else 0
    return np.maximum(x[shed],0), np.maximum(x[power],0), commitment, trip_count
