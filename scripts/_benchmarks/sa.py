"""Simulated annealing over the same strip-boundary encoding as Grid-GA."""
from bisect import bisect_left,bisect_right
from functools import lru_cache
from math import exp,log
from random import Random
from statistics import median,quantiles
from time import perf_counter

PARAMETERS=dict(cycle=2500,temperature_floor=.005,samples=48,
                initial_acceptance=.65,violation_weight=4.0,initial_layouts=12)


class BasicModel:
    def __init__(self,grid):
        from .ga import Strip
        self.types=grid['types']
        self.duplex=None
        self.mates=[]
        self.strips=[Strip(cells,ring) for cells,ring in zip(grid['strips'],grid['rings'],strict=True)]
        self.rules=[(t['area_range'],max(t['min_access'],t['min_frontage']),
                     t['min_exterior_length'],t['count_proportion_range'],t['rent']) for t in self.types]

    @lru_cache(maxsize=8192)
    def strip_score(self,s,part):
        strip=self.strips[s]
        counts=[0]*len(self.types)
        penalty=score=0.0
        for i,(lo,t) in enumerate(part):
            penalty+=self.local(s,lo,strip.span(part,i),t)
            counts[t]+=1
            score+=self.rules[t][-1]
        return penalty,score,counts

    def local(self,s,lo,span,t):
        return self.strips[s].violations(lo,span,self.rules[t])

    def decode(self,layout):
        counts=[0]*len(self.types)
        violation=score=0.0
        for s,part in enumerate(layout):
            p,v,n=self.strip_score(s,part)
            violation+=p
            score+=v
            for t,num in enumerate(n):
                counts[t]+=num
        total=sum(counts)
        for count,rule in zip(counts,self.rules):
            lo,hi=rule[-2]
            violation+=max(0,lo*total-count,count-hi*total)
        return violation,score,None


def anneal(grid,seed,cap):
    start=perf_counter()
    rng=Random(seed)
    model=BasicModel(grid)
    types=model.types
    rings=model.strips
    allowed=[list(getattr(r,'boundaries',range((2 if r.ring else 1)*r.size+1))) for r in rings]
    weights=[sum(t['count_proportion_range']) for t in types]
    if grid.get('config'):
        # Scale only the search energy. The reported objective remains the exact R1 score.
        density=sum(c['flow']*c['area'] for st in grid['strips'] for c in st)/sum(
            c['area'] for st in grid['strips'] for c in st)
        unit_value=max(1,density*median(sum(t['area_range'])/2 for t in types))
    else:
        unit_value=median(t['rent'] for t in types)
    setup=perf_counter()-start

    def draw(s,start_cell,width):
        strip=rings[s]
        end=start_cell+width
        result=[]
        while start_cell<end:
            t=rng.choices(range(len(types)),weights)[0]
            target=strip.area[start_cell]+rng.uniform(*types[t]['area_range'])/(2 if t==model.duplex else 1)
            nearby=allowed[s][bisect_right(allowed[s],start_cell):bisect_right(allowed[s],end)]
            cut=bisect_left(nearby,min(end,bisect_left(strip.area,target,start_cell+1,end+1)))
            lo=start_cell%strip.size
            k,t=min(((k,j) for k in nearby[max(0,cut-3):cut+4] for j in range(len(types))),
                    key=lambda p:(model.local(s,lo,p[0]-start_cell,p[1]),p[1]!=t,abs(target-strip.area[p[0]])))
            result.append((lo,t))
            start_cell=k
        return result

    def new_strip(s):
        strip=rings[s]
        starts=allowed[s][:bisect_left(allowed[s],strip.size)]
        return tuple(sorted(draw(s,rng.choice(starts) if strip.ring else 0,strip.size)))

    def fresh():
        result=[new_strip(s) for s in range(len(rings))]
        if model.duplex is not None and rng.random()<.75:
            for lower,upper in model.mates:
                result[upper]=result[lower]
        return tuple(result)

    def mutate(parts):
        s=rng.randrange(len(rings))
        ring,part=rings[s],parts[s]
        if len(part)<2 or rng.random()<.07:
            parts[s]=new_strip(s)
            return
        i=rng.randrange(len(part))
        lo,t=part[i]
        span=ring.span(part,i)
        end=(lo+span)%ring.size if ring.ring else lo+span
        genes=dict(part)
        move=rng.randrange(5)
        if move==0:
            genes[lo]=rng.randrange(len(types))
        elif move==1 and (i>0 or ring.ring):
            previous=part[i-1][0]
            left=(lo-previous)%ring.size
            delta=max(1-left,min(span-1,rng.choice((-2,-1,1,2))))
            cut=(lo+delta)%ring.size
            if cut in allowed[s]:
                del genes[lo]
                genes[cut]=t
        elif move==2 and span>1:
            cut=(lo+rng.randrange(1,span))%ring.size
            if cut in allowed[s]:
                genes[cut]=rng.randrange(len(types))
        elif move==3 and (end<ring.size or ring.ring):
            del genes[end]
        else:
            count=min(len(part) if ring.ring else len(part)-i,rng.choice((1,2,3,4)))
            indices=[(i+j)%len(part) for j in range(count)]
            width=sum(ring.span(part,k) for k in indices)
            for k in indices:
                del genes[part[k][0]]
            genes.update(draw(s,lo,width))
        parts[s]=tuple(sorted(genes.items()))

    trace,units,layouts=[],[],[]
    evaluations=0
    best_energy=None
    best_feasible=None
    def evaluate(layout):
        nonlocal evaluations,best_energy,best_feasible
        penalty,value,decoded=model.decode(layout)
        evaluations+=1
        # Feasibility pressure and reward are distinct from the recorded objective.
        energy=PARAMETERS['violation_weight']*penalty-value/unit_value
        state=(energy,layout)
        t=perf_counter()-start
        if t<=cap:
            if best_energy is None or energy<best_energy[0]:
                best_energy=state
            if penalty<=1e-7 and (not trace or value>trace[-1][1]+1e-7):
                trace.append([t,value])
                units.append(decoded)
                layouts.append(layout)
                best_feasible=state
        return state

    current=evaluate(fresh())
    for _ in range(PARAMETERS['initial_layouts']-1):
        if perf_counter()-start>=cap:
            break
        current=min(current,evaluate(fresh()),key=lambda state:state[0])
    changes=[]
    for _ in range(PARAMETERS['samples']):
        proposal=list(current[1])
        mutate(proposal)
        alternate=evaluate(tuple(proposal))
        change=abs(alternate[0]-current[0])
        if change>1e-7:
            changes.append(change)
        if perf_counter()-start>=cap:
            break
    typical=(quantiles(changes,n=4,method='inclusive')[0] if len(changes)>1 else changes[0]) if changes else 1
    t0=max(.1,typical/-log(PARAMETERS['initial_acceptance']))
    proposals=0
    status='time_limit'
    while perf_counter()-start<cap:
        phase=proposals%PARAMETERS['cycle']
        if phase==0:
            if proposals and (proposals//PARAMETERS['cycle'])%4==0:
                current=evaluate(fresh())
            else:
                current=best_feasible or best_energy or current
        proposal=list(current[1])
        mutate(proposal)
        if rng.random()<.1:
            mutate(proposal)
        proposal=tuple(proposal)
        if proposal!=current[1]:
            alternate=evaluate(proposal)
            delta=alternate[0]-current[0]
            temp=t0*PARAMETERS['temperature_floor']**(phase/PARAMETERS['cycle'])
            if delta<=0 or rng.random()<exp(-delta/temp):
                current=alternate
        proposals+=1
    return dict(status=status,elapsed=perf_counter()-start,setup=setup,evaluations=evaluations,
                proposals=proposals,temperature_start=t0,trace=trace,
                grid_incumbents=layouts,dwelling_incumbents=units,
                objective=trace[-1][1] if trace else None)
