"""One-thread exact cover, with the current backend's grouped retail linearization."""
from collections import defaultdict
from math import isfinite
from time import perf_counter
from types import SimpleNamespace

import gurobipy as gp
from gurobipy import GRB
from lib.retail_synergy import add_synergy

EPS = 1e-7

def run_mip(pool, seed, budget):
    start = perf_counter()
    trace = []
    incumbent_ids = []
    flat = [c for group in pool['groups'] for c in group]
    covers = []
    typed = defaultdict(list)
    strips, groups = [], []
    missing = 0
    offset = 0
    for strip, group in zip(pool['strips'], pool['groups']):
        cells = list(range(len(covers), len(covers) + len(strip)))
        strips.append(cells)
        local = [[] for _ in strip]
        proxies = []
        for k, c in enumerate(group, offset):
            for i in c['ids']:
                local[i].append(k)
            typed[c['type']].append(k)
            proxies.append(SimpleNamespace(cell_list=[cells[i] for i in c['ids']],
                                           region_type=SimpleNamespace(unit_name=c['type'])))
        missing += sum(not cover for cover in local)
        covers.extend(local)
        groups.append(proxies)
        offset += len(group)
    if missing:
        return dict(status='infeasible_missing_candidate', missing=missing, trace=trace, selected=[],
                    elapsed=perf_counter()-start)
    with gp.Env(params={'OutputFlag': 0}) as env, gp.Model(env=env) as model:
        model.Params.Threads = 1
        model.Params.Seed = seed
        model.Params.MIPGap = 0
        model.Params.MIPGapAbs = 0
        x = model.addVars(len(flat), vtype=GRB.BINARY)
        var = list(x.values())
        for ids in covers:
            model.addLConstr(gp.LinExpr([1.0]*len(ids), [var[k] for k in ids]) == 1)
        total_count = x.sum()
        areas = [c['area'] for c in flat]
        total_area = (sum(c['area'] for strip in pool['strips'] for c in strip)
                      if pool['config'] else gp.LinExpr(areas, var))
        for t in pool['types']:
            ids = typed[t['unit_name']]
            count = gp.quicksum(var[k] for k in ids)
            lo, hi = t['count_proportion_range']
            if lo > 0:
                model.addLConstr(count >= lo * total_count)
            if hi < 1:
                model.addLConstr(count <= hi * total_count)
            lo, hi = t['proportion_range']
            if pool['config'] or lo > 0 or hi < 1:
                area = gp.LinExpr([areas[k] for k in ids], [var[k] for k in ids])
                if pool['config'] or lo > 0:
                    model.addLConstr(area >= lo * total_area)
                if pool['config'] or hi < 1:
                    model.addLConstr(area <= hi * total_area)
            if t['quantity_range'] is not None:
                lo, hi = t['quantity_range']
                model.addLConstr(count >= lo)
                model.addLConstr(count <= hi)
        obj = gp.LinExpr([c['value'] for c in flat], var)
        synergy = pool['synergy']
        extra = {}
        if synergy and synergy['weight'] and any(map(any, synergy['matrix'])):
            names = synergy['types']
            scores = {(a,b): synergy['matrix'][i][j]
                      for i,a in enumerate(names) for j,b in enumerate(names)}
            expression, extra = add_synergy(model, x, strips, groups, dict(scores=scores), pool['seams'])
            obj += synergy['weight'] * expression
        model.setObjective(obj, GRB.MAXIMIZE)
        model.update()
        size = dict(variables=model.NumVars, constraints=model.NumConstrs, binary=model.NumBinVars, **extra)
        setup = perf_counter()-start
        if setup >= budget:
            return dict(status='setup_timeout', trace=[], selected=[], setup=setup, elapsed=setup, **size)
        model.Params.TimeLimit = budget - setup
        def incumbent(m, where):
            if where == GRB.Callback.MIPSOL:
                value = m.cbGet(GRB.Callback.MIPSOL_OBJ)
                if not pool['config']:
                    value = round(value)
                if not trace or value > trace[-1][1] + EPS:
                    ids = [k for k,v in enumerate(m.cbGetSolution(var)) if v > .5]
                    trace.append([perf_counter()-start, value])
                    incumbent_ids.append(ids)
        model.optimize(incumbent)
        elapsed = perf_counter()-start
        status = {GRB.OPTIMAL:'optimal', GRB.INFEASIBLE:'infeasible', GRB.TIME_LIMIT:'timeout'}.get(
            model.Status, f'code_{model.Status}')
        bound = model.ObjBound
        selected = [k for k,v in enumerate(var) if v.X > .5] if model.SolCount else []
        raw = model.ObjVal if model.SolCount else None
        value = sum(flat[k]['value'] for k in selected) if selected and not pool['config'] else raw
        return dict(status=status, trace=trace, incumbent_ids=incumbent_ids,
                    selected=selected, elapsed=elapsed, setup=setup,
                    search=elapsed-setup, solver_runtime=model.Runtime, solver_status=model.Status,
                    objective=value, raw_solver_objective=raw, bound=bound if isfinite(bound) else None,
                    gap=model.MIPGap if model.SolCount and isfinite(model.MIPGap) else None, **size)
