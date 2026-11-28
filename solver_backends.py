"""Solve continuous DC dispatch problems with HiGHS or CPLEX."""
from contextlib import contextmanager

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp


def resolve_solver(model, solver=None):
    if model == 'dc' and solver in (None, 'highs', 'cplex'):
        return solver or 'highs'
    raise ValueError(f'Unsupported power model and solver combination: {model!r}, {solver!r}.')


class InfeasibleSchedule(RuntimeError):
    """The dispatch window cannot honor every requested operating rule."""


def solve_highs(problem, matrix):
    result = milp(problem.cost,
                  bounds=Bounds(problem.lo, problem.hi),
                  constraints=LinearConstraint(matrix, problem.lower, problem.upper))
    if result.status == 2:
        raise InfeasibleSchedule(result.message)
    if not result.success:
        raise RuntimeError(f'HiGHS could not solve the schedule. {result.message}')
    return result.x


@contextmanager
def cplex_session():
    try:
        import cplex
    except (ImportError, OSError) as error:
        raise RuntimeError('CPLEX could not load in this Python environment. '
                           'See the CPLEX setup instructions in README.md. HiGHS is available with --solver highs.') from error
    try:
        with cplex.Cplex() as model:
            model.set_log_stream(None)
            model.set_results_stream(None)
            model.set_warning_stream(None)
            model.set_error_stream(None)
            yield cplex, model
    except cplex.exceptions.CplexError as error:
        raise RuntimeError(f'CPLEX reported {error}. Check the runtime and license '
                           'for this model size.') from error


def check_solver(solver, grid_size):
    if solver == 'cplex':
        # Exercise the runtime with the grid's bus count to catch the size-limited
        # Community Edition on the bundled 2,000-bus case before a long run.
        with cplex_session() as (_, model):
            model.variables.add(obj=[1.0] * grid_size)
            model.solve()
    elif solver != 'highs':
        raise ValueError(f'Unknown solver {solver!r}. Choose highs or cplex.')


def solve_cplex(problem, matrix, *, threads=None):
    with cplex_session() as (cplex, model):
        if threads is not None:
            model.parameters.threads.set(threads)
        model.variables.add(obj=np.asarray(problem.cost, dtype=float).tolist(),
                            lb=np.maximum(problem.lo, -cplex.infinity).tolist(),
                            ub=np.minimum(problem.hi, cplex.infinity).tolist())
        rows = matrix.tocsr()
        expressions, senses, rhs, ranges = [], [], [], []
        for i, (lower, upper) in enumerate(zip(problem.lower, problem.upper)):
            if lower == -np.inf and upper == np.inf:
                continue
            width = 0.
            if lower == upper:
                sense, bound = 'E', lower
            elif lower == -np.inf:
                sense, bound = 'L', upper
            elif upper == np.inf:
                sense, bound = 'G', lower
            else:
                sense, bound, width = 'R', lower, upper - lower
            section = slice(rows.indptr[i], rows.indptr[i + 1])
            expressions.append(cplex.SparsePair(ind=rows.indices[section].tolist(),
                                                val=rows.data[section].tolist()))
            senses.append(sense)
            rhs.append(float(bound))
            ranges.append(float(width))
        model.linear_constraints.add(lin_expr=expressions, senses=''.join(senses),
                                     rhs=rhs, range_values=ranges)
        model.solve()
        solution = model.solution
        status = solution.status
        code = solution.get_status()
        if code == status.infeasible_or_unbounded:
            # Distinguish genuine infeasibility when presolve reduces the model.
            model.parameters.preprocessing.reduce.set(1)
            model.solve()
            code = solution.get_status()
        if code == status.infeasible:
            raise InfeasibleSchedule(solution.get_status_string())
        if code != status.optimal:
            raise RuntimeError(f'CPLEX could not finish the schedule. {solution.get_status_string()}')
        return np.asarray(solution.get_values())


SOLVERS = {'highs': solve_highs, 'cplex': solve_cplex}
