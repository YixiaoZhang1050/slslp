"""Solve an archived case through the local Hops handler without opening Rhino."""
import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
ENDPOINTS = {**{name:'/strip_solver' for name in ('D1','D2','D3','D4')},
    'A1':'/adaptive_reuse_solver','A2':'/adaptive_reuse_multifloor','R1':'/street_retail_solver'}

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=['D1','D2','D3','D4','A1','A2','R1'])
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    sys.path.insert(0, str(ROOT/'src'))
    from app import app
    from lib import run_records
    from loguru import logger
    logger.remove()
    logger.add(sys.stderr, level='WARNING')
    stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
    out = args.output or ROOT/'outputs/cases'/args.case/stamp
    out.mkdir(parents=True, exist_ok=False)
    run_records.ROOT = out/'records'
    request = json.loads((ROOT/'data/cases'/args.case/'request.json').read_text(encoding='utf-8-sig'))
    request.setdefault('pointer', ENDPOINTS[args.case])
    client = app.test_client()
    metadata = client.get(ENDPOINTS[args.case]).get_json()
    kinds = {p['Name']:p['ParamType'] for p in metadata['Inputs']}
    wire_types = {'Curve':'Rhino.Geometry.Curve','Vector':'Rhino.Geometry.Vector3d',
        'Number':'System.Double','Text':'System.String','String':'System.String'}
    # The A2 capture omits wire type tags; restore them from the handler schema.
    for param in request['values']:
        for branch in param['InnerTree'].values():
            for item in branch:
                if 'type' not in item:
                    item['type']=wire_types[kinds[param['ParamName']]]
    response = client.post('/solve', json=request)
    payload = response.get_json(silent=True)
    (out/'response.json').write_text(json.dumps(payload,indent=2)+'\n',encoding='utf-8')
    records = list(run_records.ROOT.glob('*/metrics.json'))
    metrics = json.loads(records[-1].read_text()) if records else {}
    if response.status_code != 200 or not payload or payload.get('errors') or metrics.get('status') in ('error','no_solution','infeasible'):
        print(f"Case did not complete: {metrics.get('error',payload or response.get_data(as_text=True))}",file=sys.stderr)
        print(f'Records: {out}',file=sys.stderr)
        return 1
    print(json.dumps({k:metrics[k] for k in ('case','status','selected','objective','gap','backend_s') if k in metrics},indent=2))
    print(f'Response and run records: {out}')
    return 0

if __name__ == '__main__':
    raise SystemExit(main())
