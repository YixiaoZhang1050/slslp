"""Check benchmark selections against their exact discrete candidate domain."""
from collections import Counter
import math

def selected_ids(pool, layout):
    flat=[(s,c) for s,group in enumerate(pool['groups']) for c in group]
    index={(s,c['ids'][0],len(c['ids']),c['type']):k for k,(s,c) in enumerate(flat)}
    ids=[]
    for s,part in enumerate(layout):
        n=len(pool['strips'][s])
        for i,(start,t) in enumerate(part):
            end=part[i+1][0] if i+1<len(part) else n+(part[0][0] if pool['rings'][s] else 0)
            ids.append(index[s,start,end-start,pool['types'][t]['unit_name']])
    return ids

def validate(pool, ids, objective):
    flat=[(s,c) for s,group in enumerate(pool['groups']) for c in group]
    covered=Counter();counts=Counter();areas=Counter();value=0
    if len(ids)!=len(set(ids)):raise ValueError('Repeated candidate')
    for k in ids:
        s,c=flat[k]
        covered.update((s,i) for i in c['ids'])
        counts[c['type']]+=1;areas[c['type']]+=c['area'];value+=c['value']
    expected={(s,i) for s,strip in enumerate(pool['strips']) for i in range(len(strip))}
    if set(covered)!=expected or any(v!=1 for v in covered.values()):raise ValueError('Coverage violation')
    if not math.isclose(value,objective,abs_tol=1e-6):raise ValueError('Objective mismatch')
    total_area=sum(areas.values());total_count=len(ids)
    for t in pool['types']:
        name=t['unit_name']
        for (lo,hi),actual,total in [(t['count_proportion_range'],counts[name],total_count),(t['proportion_range'],areas[name],total_area)]:
            if not lo*total-1e-5<=actual<=hi*total+1e-5:raise ValueError(f'Mix violation: {name}')
        if t['quantity_range'] is not None:
            lo,hi=t['quantity_range']
            if not lo<=counts[name]<=hi:raise ValueError(f'Quantity violation: {name}')
    return dict(passed=True,covered_cells=len(covered),selected=len(ids),objective=value)
