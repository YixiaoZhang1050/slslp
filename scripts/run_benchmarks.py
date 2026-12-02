"""Regenerate D2 instances and rerun MIP, GA or SA with a workflow time budget."""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
from random import Random
import sys

for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[name]='1'
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))

def load(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def save(p,v):p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def signature(pool):
    return [(s,tuple(c['ids']),c['type'],round(c['area'],6),round(c['value'],6))
            for s,group in enumerate(pool['groups']) for c in group]

def trial(pool, method, seed, budget):
    from _benchmarks.validation import validate, selected_ids
    offset=pool['shared_s']+(pool['candidate_gen_s'] if method=='MIP' else 0)
    available=budget-offset
    if available<=0:raise RuntimeError('Preprocessing exhausted the workflow budget')
    if method=='MIP':
        from _benchmarks.mip import run_mip
        result=run_mip(pool,seed,available)
        selections=result.pop('incumbent_ids',[])
    else:
        grid={k:pool[k] for k in ('strips','rings','types')}
        if method=='GA':
            from _benchmarks.ga import run_grid
            result=run_grid(grid,seed,available,dict(population=80,elite=6,mutations=5,patience=sys.maxsize))
        else:
            from _benchmarks.sa import anneal
            result=anneal(grid,seed,available)
        selections=[selected_ids(pool,v) for v in result.pop('grid_incumbents')]
        result.pop('dwelling_incumbents',None)
    raw_trace=result.pop('trace')
    if len(selections)!=len(raw_trace):raise ValueError('Incumbent trace length mismatch')
    trace=[];kept=[]
    for selection,(t,v) in zip(selections,raw_trace):
        validate(pool,selection,v)
        if t+offset<=budget:trace.append([t+offset,v]);kept.append(selection)
    selected=kept[-1] if kept else []
    value=trace[-1][1] if trace else None
    result.update(raw_objective=result.get('objective'),objective=value,selected=selected,
        trace=trace,method=method,seed=seed,budget_s=budget,shared_s=pool['shared_s'],
        candidate_gen_s=pool['candidate_gen_s'] if method=='MIP' else 0,
        total_s=offset+result['elapsed'],audit=validate(pool,selected,value) if selected else None)
    result['proven_in_budget']=(method=='MIP' and result['status']=='optimal'
        and result['total_s']<=budget and value==result.get('bound'))
    return result

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--suite',choices=['scaling','resolution'],default='scaling')
    parser.add_argument('--scales',type=int,nargs='+',choices=[1,2,4,8,16],default=[1])
    parser.add_argument('--areas',type=float,nargs='+',choices=[2.5,5,7.5,10,15],default=[2.5,5,7.5,10,15])
    parser.add_argument('--methods',nargs='+',choices=['MIP','GA','SA'],default=['MIP'])
    parser.add_argument('--seeds',type=int,nargs='+',default=[2001])
    parser.add_argument('--budget',type=float,default=60)
    parser.add_argument('--prepare-only',action='store_true',help='Generate and compare candidate pools; do not optimize.')
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    if args.budget<=0:parser.error('--budget must be positive')
    from _benchmarks.prepare import prepare
    from loguru import logger
    logger.remove();logger.add(sys.stderr,level='WARNING')
    stamp=datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
    out=args.output or ROOT/'outputs/benchmarks'/stamp
    out.mkdir(parents=True,exist_ok=False)
    (out/'pools').mkdir()
    settings=vars(args).copy();settings['output']=str(out)
    settings['timing']='New full-workflow measurements; not a byte-identical replay of the historical runtime.'
    settings['source_sha256']={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest()
        for folder in ('src','scripts') for p in sorted((ROOT/folder).rglob('*.py'))}
    save(out/'settings.json',settings)
    cases=[]
    if args.suite=='scaling':
        req=load(ROOT/'data/cases/D2/request.json')
        cases=[(f'D2_x{s}',req,s,ROOT/f'data/scaling/pools/D2_x{s}.json') for s in args.scales]
    else:
        for a in args.areas:
            name='D2' if a==5 else f'D2_area{a:g}'
            cases.append((name,load(ROOT/f'data/resolution/inputs/{name}.request.json'),1,ROOT/f'data/resolution/inputs/{name}.pool.json'))
    # One unscored small-instance warm-up before the randomized runs.
    if not args.prepare_only:
        warm=prepare(load(ROOT/'data/cases/D2/request.json'),1)
        for method in args.methods:trial(warm,method,9999,5.0)
    for seed in ([None] if args.prepare_only else args.seeds):
        jobs=[(case,method) for case in cases for method in (['prepare'] if args.prepare_only else args.methods)]
        Random(941+(seed or 0)).shuffle(jobs)
        for (name,request,scale,archived),method in jobs:
            pool=prepare(request,scale)
            if sorted(signature(pool))!=sorted(signature(load(archived))):
                raise ValueError(f'{name}: regenerated candidates differ from the archived pool')
            save(out/'pools'/f'{name}.json',pool)
            if args.prepare_only:
                print(f'{name}: {sum(map(len,pool["strips"]))} cells, {sum(map(len,pool["groups"]))} candidates; matches archive',flush=True)
                continue
            result=trial(pool,method,seed,args.budget)
            result.update(case=name,scale=scale,strips=len(pool['strips']))
            save(out/f'{name}_{seed}_{method}.json',result)
            print(f'{name} {method} seed={seed}: objective={result["objective"]}, status={result["status"]}, total={result["total_s"]:.3f}s',flush=True)
    print(f'New outputs: {out}')

if __name__=='__main__':main()
