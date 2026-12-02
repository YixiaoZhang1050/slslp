"""Append-only experiment records for each actual Hops handler invocation."""
import csv
import json
import hashlib
import threading
import uuid
import math
import platform
from contextvars import ContextVar
from datetime import datetime
from functools import wraps
from pathlib import Path
from time import perf_counter
from loguru import logger

ROOT = Path(__file__).resolve().parents[2] / 'outputs' / 'experiment_runs'
ACTIVE = ContextVar('experiment_run', default=None)
LOCK = threading.Lock()
FIELDS = ['run_id','case','started','input_hash','status','cells','candidates','selected',
          'binary_variables','continuous_variables','variables','constraints','discretize_s',
          'extension_s','generation_s','model_build_s','solve_s','first_feasible_s',
          'objective','bound','gap','output_s','backend_s','code_hash','error']

def record(**values):
    current = ACTIVE.get()
    if current is not None:
        current.update(values)

def encoded(obj):
    if hasattr(obj, 'Encode'): return obj.Encode()
    if all(hasattr(obj, k) for k in ('X','Y','Z')): return dict(X=obj.X,Y=obj.Y,Z=obj.Z)
    raise TypeError(type(obj).__name__)

def model_statistics(model):
    model.update()
    record(variables=model.NumVars, binary_variables=model.NumBinVars,
           continuous_variables=sum(v.VType == 'C' for v in model.getVars()), constraints=model.NumConstrs)

def optimize(model):
    from gurobipy import GRB
    first = []
    def callback(m, where):
        if where == GRB.Callback.MIPSOL and not first:
            first.append(m.cbGet(GRB.Callback.RUNTIME))
    model_statistics(model)
    record(solver_settings=dict(time_limit=model.Params.TimeLimit, mip_gap=model.Params.MIPGap,
                               threads=model.Params.Threads, seed=model.Params.Seed))
    model.optimize(callback)
    record(solve_s=model.Runtime, first_feasible_s=first[0] if first else None,
           bound=model.ObjBound if model.IsMIP else None,
           objective=model.ObjVal if model.SolCount else None,
           gap=model.MIPGap if model.SolCount and model.IsMIP else None,
           status='optimal' if model.Status == GRB.OPTIMAL else 'infeasible' if model.Status == GRB.INFEASIBLE else 'feasible' if model.SolCount else 'no_solution')

def tracked(case_default, has_report=False):
    def decorate(fn):
        @wraps(fn)
        def wrapped(*args, **kwargs):
            started=perf_counter()
            now=datetime.now().astimezone()
            run=dict(run_id=now.strftime('%Y%m%d_%H%M%S_%f')+'_'+uuid.uuid4().hex[:8],
                     case=case_default,started=now.isoformat(),status='running')
            token=ACTIVE.set(run)
            folder=ROOT / run['run_id']
            result=None
            try:
                folder.mkdir(parents=True,exist_ok=False)
                run['environment']=dict(python=platform.python_version(),platform=platform.platform())
                payload=json.dumps(dict(args=args,kwargs=kwargs),default=encoded,ensure_ascii=False)
                run['input_hash']=hashlib.sha256(payload.encode()).hexdigest()
                source=Path(__file__).resolve().parents[1]
                digest=hashlib.sha256()
                for file in sorted(source.rglob('*.py')):
                    digest.update(str(file.relative_to(source)).encode());digest.update(file.read_bytes())
                run['code_hash']=digest.hexdigest()
                (folder/'inputs.json').write_text(payload,encoding='utf-8')
                result=fn(*args,**kwargs)
                if run['status']=='running':run['status']='completed'
            except Exception as exc:
                run.update(status=run['status'] if run['status'] in ('infeasible','no_solution') else 'error',error=str(exc))
                raise
            finally:
                run['backend_s']=perf_counter()-started
                for key,value in list(run.items()):
                    if isinstance(value,float) and not math.isfinite(value):run[key]=None
                try:
                    if result is not None:
                        (folder/'result.json').write_text(json.dumps(result,default=encoded,ensure_ascii=False),encoding='utf-8')
                    (folder/'metrics.json').write_text(json.dumps(run,ensure_ascii=False,indent=2),encoding='utf-8')
                    with LOCK:
                        target=ROOT/'runs.csv'; exists=target.exists()
                        with target.open('a',encoding='utf-8-sig',newline='') as stream:
                            writer=csv.DictWriter(stream,fieldnames=FIELDS,extrasaction='ignore')
                            if not exists:writer.writeheader()
                            writer.writerow(run)
                finally:
                    ACTIVE.reset(token)
                    if run.get('error'):logger.error('experiment run={} case={} status={} reason={}',run['run_id'],run['case'],run['status'],run['error'])
            summary=' | '.join(f'{k}={run[k]:.4f}' if isinstance(run[k],float) else f'{k}={run[k]}'
                               for k in FIELDS if k in run and k not in ('input_hash','started','error','code_hash'))
            logger.info('experiment {} | saved={}',summary,ROOT/'runs.csv')
            return (*result[:-1], result[-1]+' | '+summary) if has_report else (*result,summary)
        return wrapped
    return decorate
