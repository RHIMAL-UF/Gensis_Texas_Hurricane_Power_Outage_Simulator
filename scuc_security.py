"""Single-contingency DC transmission security and deliverable spinning reserve."""
from collections import OrderedDict

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import splu


TOL_MW = .001
BATCH = 64


def _bridge_sides(n, ends, supply_buses):
    """Find bridges and the supplying endpoint when one side has no generation."""
    adjacent = [[] for _ in range(n)]
    for edge,(u,v) in enumerate(ends):
        adjacent[u].append((v,edge))
        adjacent[v].append((u,edge))
    seen = np.full(n,-1)
    low = np.zeros(n,int)
    result = np.zeros(len(ends),bool)
    source = np.full(len(ends),-1)
    generators = np.bincount(np.asarray(supply_buses,dtype=int),minlength=n)
    clock = 0
    for root in range(n):
        if seen[root]>=0:
            continue
        seen[root] = low[root] = clock
        clock += 1
        cuts = []
        stack = [(root,-1,iter(adjacent[root]))]
        while stack:
            u,parent_edge,neighbors = stack[-1]
            item = next(neighbors,None)
            if item is None:
                stack.pop()
                if stack:
                    parent = stack[-1][0]
                    if low[u]>seen[parent]:
                        result[parent_edge] = True
                        cuts.append((parent_edge,parent,u))
                    generators[parent] += generators[u]
                    low[parent] = min(low[parent],low[u])
                continue
            v,edge = item
            if edge==parent_edge:
                continue
            if seen[v]>=0:
                low[u] = min(low[u],seen[v])
            else:
                seen[v] = low[v] = clock
                clock += 1
                stack.append((v,edge,iter(adjacent[v])))
        for edge,parent,child in cuts:
            if generators[root] and generators[child]==0:
                source[edge] = parent
            elif generators[root] and generators[child]==generators[root]:
                source[edge] = child
    return result,source


def bridge_mask(n, ends):
    return _bridge_sides(n,ends,[])[0]


class Topology:
    def __init__(self, ends, reactance, ratings, islands, gen_at, supply_buses=None):
        self.ends = ends
        self.ratings = ratings
        self.b = 100./reactance
        self.islands = islands
        self.gen_at = gen_at
        self.bridge,self.radial_source = _bridge_sides(len(islands),ends,
            gen_at if supply_buses is None else supply_buses)
        self.degree = np.bincount(ends.ravel(),minlength=len(islands))
        self.learned = {}
        m,n = len(ends),len(islands)
        self.free = np.ones(n,bool)
        refs = np.unique(islands,return_index=True)[1]
        self.free[refs] = False
        e = np.arange(m)
        incidence = coo_matrix((np.r_[np.ones(m),-np.ones(m)],(np.r_[e,e],ends.T.ravel())),
                               shape=(m,n)).tocsc()[:,self.free]
        laplacian = (incidence.T @ diags(self.b,shape=(m,m)) @ incidence).tocsc()
        self.lu = splu(laplacian) if self.free.any() else None
        self.hgen = np.empty((m,len(gen_at)))
        # Columns are balanced against the reference of the generator's own island.
        for start in range(0,len(gen_at),BATCH):
            sl = slice(start,start+BATCH)
            self.hgen[:,sl] = self.b[:,None]*self.angle_drop(gen_at[sl],refs[islands[gen_at[sl]]])
        # With a generation-free pocket disconnected, its former import is a
        # load rejection at the surviving endpoint. Store one PTDF per such bus.
        sources = np.unique(self.radial_source[self.radial_source>=0])
        self.radial_ptdf = {}
        for start in range(0,len(sources),BATCH):
            buses = sources[start:start+BATCH]
            columns = self.b[:,None]*self.angle_drop(buses,refs[islands[buses]])
            self.radial_ptdf.update(zip(buses,columns.T))
        self.meshed = np.flatnonzero(~self.bridge)
        self.denominator = np.ones(m)
        monitors, outages, factors = [],[],[]
        # Omitted entries can move the monitored flow by at most this bound, at ANY allowed dispatch.
        self.bound = np.zeros(m)
        for start in range(0,len(self.meshed),BATCH):
            k = self.meshed[start:start+BATCH]
            h = self.b[:,None]*self.angle_drop(*ends[k].T)
            denominator = 1-h[k,np.arange(len(k))]
            if np.any(abs(denominator)<1e-10):
                raise ValueError('Ill-conditioned non-islanding branch outage; cannot certify DC security.')
            self.denominator[k] = denominator
            lodf = h/denominator
            lodf[k,np.arange(len(k))] = 0.  # The outaged branch is never monitored in its own event.
            change = abs(lodf)*ratings[k]
            retained = change>.02*ratings[:,None]
            row,col = np.nonzero(retained)
            monitors.append(row)
            outages.append(k[col])
            factors.append(lodf[row,col])
            self.bound = np.maximum(self.bound,np.where(retained,0.,change).max(axis=1))
        self.mon = np.concatenate(monitors) if monitors else np.empty(0,int)
        self.out = np.concatenate(outages) if outages else np.empty(0,int)
        self.factor = np.concatenate(factors) if factors else np.empty(0)

    def angle_drop(self, sources, sinks):
        rhs = np.zeros((len(self.free),len(sources)),order='F')
        j = np.arange(len(sources))
        rhs[sources,j] = 1.
        rhs[sinks,j] -= 1.
        theta = np.zeros_like(rhs)
        if self.lu is not None:
            theta[self.free] = self.lu.solve(rhs[self.free])
        return theta[self.ends[:,0]]-theta[self.ends[:,1]]

    def branch_violations(self, flow):
        """Return the worst violated outage per monitor. Check all omitted pairs that could bind."""
        best = {}
        def record(m,k,c,excess):
            if m not in best or excess>best[m][2]:
                best[m] = (k,c,excess)
        excess = abs(flow[self.mon]+self.factor*flow[self.out])-self.ratings[self.mon]
        for i in np.flatnonzero(excess>TOL_MW):
            record(self.mon[i],self.out[i],self.factor[i],excess[i])
        # Reciprocity gives a full LODF row using one nodal solve per uncertain monitor.
        uncertain = np.flatnonzero((self.bound>0)&(abs(flow)+self.bound>self.ratings+TOL_MW))
        k = self.meshed
        for start in range(0,len(uncertain),BATCH):
            m = uncertain[start:start+BATCH]
            row = self.angle_drop(*self.ends[m].T)[k].T*self.b[m,None]/self.denominator[k]
            row[m[:,None]==k] = 0.
            excess = abs(flow[m,None]+row*flow[k])-self.ratings[m,None]
            worst = np.argmax(excess,axis=1)
            for j,col in enumerate(worst):
                if excess[j,col]>TOL_MW:
                    record(m[j],k[col],row[j,col],excess[j,col])
        return best


class Security:
    """Run-local bounded topology cache and aggregate verification record."""
    def __init__(self, response_minutes=10.):
        if not np.isfinite(response_minutes) or response_minutes<=0:
            raise ValueError('Reserve response time must be positive and finite.')
        self.response_minutes = response_minutes
        self.cache = OrderedDict()
        self.grid = None
        self.audit = dict(mode='n-1',response_minutes=response_minutes,tolerance_mw=TOL_MW,
                          radial_load_policy='Shed the separated generation-free pocket on loss of its sole connection.',
                          verified_interval_solves=0,branch_outages_checked=0,online_unit_outages_checked=0,
                          islanding_branch_outages_checked=0,radial_load_outages_checked=0,security_resolves=0)

    def interval(self,problem,grid,active,islands,load,flow,power,on,available):
        if self.grid is not grid:
            self.cache.clear()
            self.grid = grid
        key = active.tobytes()
        if key not in self.cache:
            _,_,lines,gen_at,ends = grid
            if len(self.cache)>=2:
                self.cache.popitem(last=False)
            self.cache[key] = Topology(ends[active],lines.x_pu.to_numpy()[active],
                                       lines.limit_mw.to_numpy()[active],islands,gen_at,
                                       gen_at[grid[1].max_mw.to_numpy()>0])
        self.cache.move_to_end(key)
        return IntervalSecurity(problem,self.cache[key],grid[1],self.response_minutes,
                                load,flow,power,on,available)

    def certify(self,intervals,x,rounds):
        self.audit['security_resolves'] += rounds
        for interval in intervals:
            net = interval.net
            self.audit['verified_interval_solves'] += 1
            self.audit['branch_outages_checked'] += len(net.ends)
            self.audit['islanding_branch_outages_checked'] += int(net.bridge.sum())
            self.audit['radial_load_outages_checked'] += len(interval.radial)
            self.audit['online_unit_outages_checked'] += int((x[interval.on]>.5).sum())


class IntervalSecurity:
    def __init__(self,problem,net,gen,minutes,load,flow,power,on,available):
        self.net,self.flow,self.power,self.on = net,flow,power,on
        self.branch_rows = set()
        self.responses = {}
        self.response_rows = set()
        self.radial = {}
        self.down_responses = {}
        self.down_rows = set()
        self.pmin = gen.min_mw.to_numpy()
        self.events = {}
        self.groups = {}
        gen_island = net.islands[net.gen_at]
        for island in np.unique(gen_island[available]):
            units = np.flatnonzero(available & (gen_island==island))
            self.groups[island] = units
            self.events[island] = {(int(j),) for j in units}
        # Protect load on the surviving side. Only a separated generation-free
        # pocket may lose its served load in the hypothetical branch event.
        for k in np.flatnonzero(net.bridge):
            source = net.radial_source[k]
            if source>=0:
                self.radial[k] = 1 if source==net.ends[k,0] else -1
                continue
            for bus in net.ends[k]:
                units = np.flatnonzero(available & (net.gen_at==bus))
                if net.degree[bus]==1 and load[bus]==0 and len(units):
                    self.events[net.islands[bus]].add(tuple(units))
                    break
            else:
                problem.lo[flow[k]] = problem.hi[flow[k]] = 0.
        g = np.arange(len(power))
        self.reserve_cap = gen.ramp_mw_h.to_numpy()*minutes/60
        self.pmax = gen.max_mw.to_numpy()
        self.reserve = problem.variables(np.zeros(len(g)),np.minimum(self.reserve_cap,self.pmax)*available)
        problem.constraints(np.full(len(g),-np.inf),np.zeros(len(g)),
                            [(g,self.reserve,1),(g,power,1),(g,on,-self.pmax)])
        for island,units in self.groups.items():
            total = problem.variables(0.,self.pmax[units].sum())
            problem.constraints(0.,0.,[(0,total,1),(0,self.reserve[units],-1)])
            for ids in self.events[island]:
                lost = list(ids)
                problem.constraints(0.,np.inf,[(0,total,1),(0,self.reserve[lost],-1),(0,power[lost],-1)])
        for (m,k),c in net.learned.items():
            self.add_branch(problem,m,k,c)

    def add_branch(self,problem,m,k,c):
        key = (m,k)
        if key in self.branch_rows:
            raise RuntimeError('SCUC returned a violated transmission security constraint.')
        rating = self.net.ratings[m]
        problem.constraints(-rating,rating,[(0,self.flow[m],1),(0,self.flow[k],c)])
        self.branch_rows.add(key)
        self.net.learned[key] = c

    def separate(self,problem,x):
        flow,power = x[self.flow],x[self.power]
        bad = self.net.branch_violations(flow)
        for m,(k,c,_) in bad.items():
            self.add_branch(problem,m,k,c)
        # First secure the transmission network, then enforce network deliverability of reserves.
        if bad:
            return True
        generator_cuts = self.check_responses(problem,x,power,flow)
        radial_cuts = self.check_load_rejection(problem,x,power,flow)
        return generator_cuts or radial_cuts

    def check_load_rejection(self,problem,x,power,flow):
        """Certify feasible downward redispatch for each single radial tie loss."""
        net = self.net
        down = np.maximum(0.,np.minimum(self.reserve_cap,power-self.pmin*x[self.on]))
        added = False
        for island,units in self.groups.items():
            edges = [k for k in self.radial if net.islands[net.radial_source[k]]==island]
            if not edges:
                continue
            monitors = np.flatnonzero(net.islands[net.ends[:,0]]==island)
            h = net.hgen[np.ix_(monitors,units)]
            total = down[units].sum()
            proportional = h @ down[units] / total if total>0 else np.zeros(len(monitors))
            for k in edges:
                sign = self.radial[k]
                rejected = sign*flow[k]
                if rejected < -TOL_MW:
                    raise RuntimeError('A generation-free pocket cannot export power.')
                if rejected<=1e-8:
                    continue
                source = net.radial_ptdf[net.radial_source[k]]
                if k in self.down_responses:
                    delta = x[self.down_responses[k]]
                    if abs(delta.sum()-rejected)>TOL_MW or np.any(delta>down[units]+TOL_MW):
                        raise RuntimeError('Radial contingency fails its corrective redispatch check.')
                    change = source[monitors]*rejected - h @ delta
                else:
                    change = (source[monitors]-proportional)*rejected
                # Balanced corrections act only on the supplying side. The tie
                # opens and the disconnected, source-free pocket de-energizes.
                overloaded = abs(flow[monitors]+change)>net.ratings[monitors]+TOL_MW
                violations = monitors[overloaded & (monitors!=k)]
                if rejected<=total+TOL_MW and not len(violations):
                    continue
                if k not in self.down_responses:
                    delta = problem.variables(np.zeros(len(units)),self.reserve_cap[units])
                    rows = np.arange(len(units))
                    problem.constraints(np.full(len(units),-np.inf),np.zeros(len(units)),
                        [(rows,delta,1),(rows,self.power[units],-1),(rows,self.on[units],self.pmin[units])])
                    problem.constraints(0.,0.,[(0,delta,1),(0,self.flow[k],-sign)])
                    self.down_responses[k] = delta
                    added = True
                for m in violations:
                    if (k,m) in self.down_rows:
                        raise RuntimeError('Radial contingency exceeds a surviving branch rating.')
                    rating = net.ratings[m]
                    problem.constraints(-rating,rating,[(0,self.flow[m],1),(0,self.flow[k],sign*source[m]),
                        (0,self.down_responses[k],-net.hgen[m,units])])
                    self.down_rows.add((k,m))
                    added = True
        return added

    def check_responses(self,problem,x,power,flow):
        net = self.net
        added = False
        headroom = np.maximum(0.,np.minimum(self.reserve_cap,self.pmax*x[self.on]-power))
        for island,units in self.groups.items():
            monitors = np.flatnonzero(net.islands[net.ends[:,0]]==island)
            h = net.hgen[np.ix_(monitors,units)]
            total = headroom[units].sum()
            weighted = h @ headroom[units]
            for ids in self.events[island]:
                lost = np.asarray(ids)
                loss = power[lost].sum()
                if loss<=1e-8:
                    continue
                local = np.searchsorted(units,lost)
                remaining = max(0.,total-headroom[lost].sum())
                if loss>remaining+TOL_MW:
                    raise RuntimeError('SCUC generator contingency exceeds surviving ramp-limited reserve.')
                removed_flow = h[:,local] @ power[lost]
                if ids in self.responses:
                    peers,delta = self.responses[ids]
                    change = net.hgen[np.ix_(monitors,peers)] @ x[delta]
                    if abs(x[delta].sum()-loss)>TOL_MW:
                        raise RuntimeError('SCUC replacement power fails the contingency balance.')
                else:
                    # A proportional witness is inexpensive. Only create separate
                    # corrective dispatch variables if that witness overloads a branch.
                    change = (weighted-h[:,local] @ headroom[lost])*(min(loss,remaining)/remaining if remaining else 0.)
                excess = abs(flow[monitors]+change-removed_flow)-net.ratings[monitors]
                violations = monitors[excess>TOL_MW]
                if not len(violations):
                    continue
                if ids not in self.responses:
                    peers = np.setdiff1d(units,lost,assume_unique=True)
                    delta = problem.variables(np.zeros(len(peers)),self.reserve_cap[peers])
                    rows = np.arange(len(peers))
                    problem.constraints(np.full(len(peers),-np.inf),np.zeros(len(peers)),
                                        [(rows,delta,1),(rows,self.reserve[peers],-1)])
                    problem.constraints(0.,0.,[(0,delta,1),(0,self.power[lost],-1)])
                    self.responses[ids] = peers,delta
                peers,delta = self.responses[ids]
                for m in violations:
                    if (ids,m) in self.response_rows:
                        raise RuntimeError('SCUC returned a violated generator contingency flow constraint.')
                    rating = net.ratings[m]
                    problem.constraints(-rating,rating,[(0,self.flow[m],1),(0,delta,net.hgen[m,peers]),
                                                        (0,self.power[lost],-net.hgen[m,lost])])
                    self.response_rows.add((ids,m))
                added = True
        return added
