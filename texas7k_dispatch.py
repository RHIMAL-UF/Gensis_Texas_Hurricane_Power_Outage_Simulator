"""Reuse an explicit branch-flow LP across Texas7k damage realizations."""
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components


class Dispatch:
    def __init__(self, model, grid):
        self.model = model
        model.parameters.threads.set(1)
        model.parameters.lpmethod.set(model.parameters.lpmethod.values.dual)
        buses, gen, lines, self.gen_at, self.ends = grid
        n, g, m = len(buses), len(gen), len(lines)
        self.maximum = gen.max_mw.to_numpy()
        self.limit = lines.limit_mw.to_numpy()
        self.x = lines.x_pu.to_numpy()/100
        self.shift = lines.shift_rad.to_numpy()
        # A spanning-tree path bounds every angle relative to its island reference.
        self.angle_limit = 1. + np.sum(abs(self.x)*self.limit+abs(self.shift))
        self.fallbacks = 0
        self.shed = np.arange(n)
        self.power = np.arange(n,n+g)
        self.flow = np.arange(n+g,n+g+m)
        self.angle = np.arange(n+g+m,2*n+g+m)
        # One angle reference suffices to choose a feasible representative. Islands
        # may have a free angle offset, which does not change any flow or injection.
        self.open_angle = np.arange(2*n+g+m,2*n+g+2*m)
        model.variables.add(obj=np.r_[np.ones(n),np.zeros(g+2*m+n)].tolist(),
            lb=np.r_[np.zeros(n+g),-self.limit,np.zeros(1),np.full(n-1,-self.angle_limit),np.zeros(m)].tolist(),
            ub=np.r_[np.zeros(n),self.maximum,self.limit,np.zeros(1),np.full(n-1,self.angle_limit),np.zeros(m)].tolist())
        self.rows = np.arange(n)
        self.laws = np.arange(n,n+m)
        model.linear_constraints.add(senses='E'*(n+m),rhs=np.r_[np.zeros(n),self.shift].tolist())
        f,t = self.ends.T
        def coefficients(row,col,value):
            return zip(row.tolist(),col.tolist(),np.broadcast_to(value,row.shape).tolist())
        for row,col,value in ((self.rows,self.shed,1),(self.gen_at,self.power,1),(f,self.flow,-1),
                (t,self.flow,1),(self.laws,self.angle[f],1),(self.laws,self.angle[t],-1),
                (self.laws,self.flow,-self.x),(self.laws,self.open_angle,-1)):
            model.linear_constraints.set_coefficients(coefficients(row,col,value))
        model.parameters.simplex.tolerances.feasibility.set(1e-9)
        self.reference = np.array([0])
        self.prior_active = np.ones(m,bool)
        self.prior_load = None
        self.prior_failed = np.zeros(n,bool)

    def __call__(self,grid,blocks,mode,previous,solver):
        load,failed,wind = blocks[0]
        model = self.model
        active = ~(wind | failed[self.ends].any(axis=1))
        changes = np.flatnonzero(active!=self.prior_active)
        def pairs(indices, values):
            return list(zip(indices.tolist(),values.tolist()))
        if len(changes):
            # With zero flow on an open line, remove its angle equation.
            limits = self.limit[changes]*active[changes]
            model.variables.set_upper_bounds(pairs(self.flow[changes],limits))
            model.variables.set_lower_bounds(pairs(self.flow[changes],-limits))
            offsets = np.where(active[changes],0.,2*self.angle_limit+np.max(abs(self.shift)))
            model.variables.set_lower_bounds(pairs(self.open_angle[changes],-offsets))
            model.variables.set_upper_bounds(pairs(self.open_angle[changes],offsets))
        if len(changes) or self.prior_load is None:
            graph = csr_matrix((np.ones(active.sum()),self.ends[active].T),shape=(len(load),len(load)))
            _,islands = connected_components(graph,directed=False)
            refs = np.unique(islands,return_index=True)[1]
            freed = np.setdiff1d(self.reference,refs)
            locked = np.setdiff1d(refs,self.reference)
            for indices,bound in ((freed,self.angle_limit),(locked,0.)):
                if len(indices):
                    cols = self.angle[indices].tolist()
                    model.variables.set_lower_bounds(list(zip(cols,[-bound]*len(cols))))
                    model.variables.set_upper_bounds(list(zip(cols,[bound]*len(cols))))
            self.reference = refs
        load_changed = self.prior_load is None or not np.array_equal(load,self.prior_load)
        if load_changed:
            model.linear_constraints.set_rhs(pairs(self.rows,load))
            model.variables.set_upper_bounds(pairs(self.shed,load))
        stations = np.flatnonzero((failed!=self.prior_failed) | (load_changed & failed))
        if len(stations):
            model.variables.set_lower_bounds(pairs(self.shed[stations],load[stations]*failed[stations]))
        units = np.flatnonzero((failed!=self.prior_failed)[self.gen_at])
        if len(units):
            model.variables.set_upper_bounds(pairs(self.power[units],self.maximum[units]*(~failed[self.gen_at[units]])))
        self.prior_active,self.prior_failed,self.prior_load = active,failed,load
        model.solve()
        if model.solution.get_status()!=model.solution.status.optimal:
            raise RuntimeError('Texas7k dispatch: '+model.solution.get_status_string())
        solution = np.asarray(model.solution.get_values())
        power,shed,flow,angle = (solution[i] for i in (self.power,self.shed,self.flow,self.angle))
        f,t = self.ends.T
        residual = shed-load+np.bincount(self.gen_at,weights=power,minlength=len(load))
        np.add.at(residual,f,-flow)
        np.add.at(residual,t,flow)
        if (np.max(np.abs(residual))>.001 or np.any(abs(flow)>self.limit*active+.001)
                or np.any(abs((angle[f]-angle[t]-self.shift-self.x*flow)[active])>1e-6)
                or np.any(shed<load*failed-.001) or np.any(shed>load+.001)
                or np.any(power<-.001) or np.any(power>self.maximum*(~failed[self.gen_at])+.001)):
            # Rebuild the realization with an independent solver if the warm
            # basis has accumulated numerical error on a damaged network.
            from power_models import dispatch
            self.fallbacks += 1
            return dispatch(grid,blocks,mode,previous,solver='highs')
        return np.maximum(shed,0),np.maximum(power,0),None,0
