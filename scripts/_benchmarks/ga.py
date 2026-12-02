"""Direct search over open or cyclic grid boundaries and room types."""
from bisect import bisect_left
from functools import lru_cache
from itertools import accumulate
from random import Random
from time import perf_counter

from shapely.geometry import Polygon
from shapely.ops import unary_union
from lib.geometry_utils import _room_corner_angles


class Strip:
    def __init__(self, cells, ring):
        self.polygons = [Polygon(c['poly']) for c in cells]
        self.size = len(cells)
        self.ring = ring
        repetitions = 2 if ring else 1
        self.area = tuple(accumulate([c['area'] for c in cells]*repetitions,initial=0.0))
        self.access = tuple(accumulate([c['access'] for c in cells]*repetitions,initial=0.0))
        self.exterior = tuple(accumulate([c['exterior'] for c in cells]*repetitions,initial=0.0))
        self.shape_penalty = lru_cache(maxsize=None)(self._shape_penalty)

    def _shape_penalty(self,start,span):
        polygons = [self.polygons[i%self.size] for i in range(start,start+span)]
        outline = unary_union(polygons)
        angles = _room_corner_angles(outline)
        if len(angles)==4 and all(abs(angle-90)<=.1 for angle in angles):
            return 0.0
        x0,y0,x1,y1 = outline.bounds
        return max(1.0,((x1-x0)*(y1-y0)-outline.area)/5)

    def violations(self,start,span,rule):
        finish = start+span
        area = self.area[finish]-self.area[start]
        access = self.access[finish]-self.access[start]
        exterior = self.exterior[finish]-self.exterior[start]
        (low,high),entry,facade,_,_ = rule
        violation = max(0,low-area-1e-4,area-high-1e-4)/5
        violation += max(0,entry-access-1e-5) + max(0,facade-exterior-1e-5)
        if violation<=1e-7:
            violation += self.shape_penalty(start,span)
        return violation

    def span(self,part,i):
        lo = part[i][0]
        if i+1<len(part):
            return part[i+1][0]-lo
        return self.size-lo+(part[0][0] if self.ring else 0)


def run_grid(grid,seed,budget,settings):
    started = perf_counter()
    rng = Random(seed)
    types = grid['types']
    assert all(t['shape']=='rectangle' and tuple(t['proportion_range'])==(0,1)
               and not t['quantity_range'] and not t['min_window_length']
               and t['story_count']==1 for t in types)
    rules = [(t['area_range'],max(t['min_access'],t['min_frontage']),
              t['min_exterior_length'],t['count_proportion_range'],t['rent']) for t in types]
    weights = [sum(t['count_proportion_range']) for t in types]
    rings = [Strip(cells,cyclic) for cells,cyclic in zip(grid['strips'],grid['rings'],strict=True)]
    setup = perf_counter()-started

    def draw(ring,start,span):
        result = []
        stop = start+span
        while start < stop:
            t = rng.choices(range(len(types)),weights)[0]
            # Query just the proposed boundary and its local neighbourhood.
            target = ring.area[start]+rng.uniform(*rules[t][0])
            end = min(stop,bisect_left(ring.area,target,start+1,stop+1))
            origin = start%ring.size
            end,t = min(((e,u) for e in range(max(start+1,end-3),min(stop,end+3)+1)
                         for u in range(len(types))),
                        key=lambda p:(ring.violations(origin,p[0]-start,rules[p[1]]),
                                      p[1]!=t,abs(target-ring.area[p[0]])))
            result.append((origin,t))
            start = end
        return result

    def random_ring(ring):
        return tuple(sorted(draw(ring,rng.randrange(ring.size) if ring.ring else 0,ring.size)))

    def new():
        return tuple(random_ring(ring) for ring in rings)

    def splice(left,right):
        common = sorted({k for k,_ in left} & {k for k,_ in right})
        if len(common)<2 or rng.random()<.45:
            return rng.choice((left,right))
        lo,hi = sorted(rng.sample(common,2))
        return tuple(sorted([(k,t) for k,t in left if k<lo or k>=hi]+
                            [(k,t) for k,t in right if lo<=k<hi]))

    def mutate(child):
        s = rng.randrange(len(rings))
        ring,part = rings[s],child[s]
        if len(part)<2 or rng.random()<.07:
            child[s] = random_ring(ring)
            return
        i = rng.randrange(len(part))
        lo,t = part[i]
        span = ring.span(part,i)
        after = (lo+span)%ring.size if ring.ring else lo+span
        move = rng.randrange(5)
        genes = dict(part)
        if move==0:
            genes[lo] = rng.randrange(len(types))
        elif move==1 and (i>0 or ring.ring):
            before = part[i-1][0]
            left = (lo-before)%ring.size
            shift = max(1-left,min(span-1,rng.choice((-2,-1,1,2))))
            del genes[lo]
            genes[(lo+shift)%ring.size] = t
        elif move==2 and span>1:
            genes[(lo+rng.randrange(1,span))%ring.size] = rng.randrange(len(types))
        elif move==3 and (after<ring.size or ring.ring):
            del genes[after]
        else:
            length = min(len(part) if ring.ring else len(part)-i,rng.choice((1,2,3,4)))
            replaced = [part[(i+j)%len(part)][0] for j in range(length)]
            width = sum(ring.span(part,(i+j)%len(part)) for j in range(length))
            for k in replaced:
                del genes[k]
            genes.update(draw(ring,lo,width))
        child[s] = tuple(sorted(genes.items()))

    trace, layouts = [], []
    evaluations = 0

    def evaluate(individual):
        nonlocal evaluations
        counts = [0]*len(types)
        score = violations = 0.0
        for ring,part in zip(rings,individual):
            for i,(lo,t) in enumerate(part):
                width = ring.span(part,i)
                violations += ring.violations(lo,width,rules[t])
                counts[t] += 1
                score += rules[t][4]
        n = sum(counts)
        for count,(_,_,_,(lo,hi),_) in zip(counts,rules):
            violations += max(0,lo*n-count,count-hi*n)
        evaluations += 1
        elapsed = perf_counter()-started
        if elapsed<=budget and violations<=1e-7 and (not trace or score>trace[-1][1]):
            trace.append([elapsed,score])
            layouts.append(individual)
        return (-violations,score),individual

    size = settings['population']
    pop = [evaluate(new()) for _ in range(size) if perf_counter()-started<budget]
    generations = stale = 0
    status = 'time_limit'
    while pop and perf_counter()-started<budget:
        improvements = len(trace)
        pop.sort(key=lambda e:e[0],reverse=True)
        children = pop[:settings['elite']]
        seen = {layout for _,layout in children}
        attempts = 0
        while len(children)<size and perf_counter()-started<budget:
            attempts += 1
            if rng.random()<.07:
                child = new()
            else:
                a,b = [max(rng.choices(pop,k=3),key=lambda e:e[0])[1] for _ in range(2)]
                mutable = [splice(l,r) for l,r in zip(a,b)]
                for _ in range(settings['mutations'] if rng.random()<.35 else 1):
                    mutate(mutable)
                child = tuple(mutable)
            if child not in seen or attempts>3*size:
                children.append(evaluate(child))
                seen.add(child)
        pop = children
        generations += 1
        if trace:
            stale = 0 if len(trace)>improvements else stale+1
            if stale>=settings['patience']:
                status = 'stagnation'
                break
    return dict(trace=trace,grid_incumbents=layouts,objective=trace[-1][1] if trace else None,
                status=status,generations=generations,elapsed=perf_counter()-started,setup=setup,evaluations=evaluations,
                geometry_queries=[r.shape_penalty.cache_info()._asdict() for r in rings])
