"""Recompute manuscript tables from recorded runs, without a solver or dependencies."""
from pathlib import Path
from collections import defaultdict
from statistics import mean, median
import csv
import json
import math

ROOT = Path(__file__).resolve().parents[1]

def load(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))

def analyze():
    src = ROOT / 'data/resolution'
    summary = load(src / 'summary-source.json')
    runs = [load(p) for p in sorted((src / 'runs').glob('*.json'))]
    resolution = []
    for area in (2.5, 5, 7.5, 10, 15):
        case = 'D2' if area == 5 else f'D2_area{area}'
        rec = [r for r in runs if r['case'] == case]
        assert len(rec) == 10 and len({r['seed'] for r in rec}) == 10
        assert all(r['status'] == 'optimal' for r in rec)
        d = summary[case]
        generation = d['phases']['generation_s']
        solve = mean(r['elapsed'] for r in rec)
        resolution.append(dict(area_m2=area, subunits=d['cells'], candidates=d['candidates'],
            beds=d['reference']['value'], runs=len(rec), generation_s=generation,
            other_s=d['shared_s']-generation, model_solve_mean_s=solve,
            estimated_total_s=d['shared_s']+solve))
    raw = [load(p) for p in sorted((ROOT/'data/scaling').glob('D2_x*_*.json'))]
    assert len(raw) == 150
    with (ROOT/'data/scaling/metrics_by_run.csv').open(encoding='utf-8-sig', newline='') as f:
        metrics = list(csv.DictReader(f))
    assert len(metrics) == 150
    indexed = {(r['scale'],r['method'],r['seed']):r for r in raw}
    assert len(indexed) == 150
    derived = defaultdict(list)
    optima = {1:43, 2:86, 4:172, 8:344, 16:690}
    for r in metrics:
        key=(int(r['scale']),r['method'],int(r['seed']))
        original=indexed[key]; opt=optima[key[0]]
        assert float(r['objective']) == original['objective']
        # Fig. 11 uses outcomes at the 60-second checkpoint, not a later outcome.
        eligible=[(t,v) for t,v in original['trace'] if t <= 60.0]
        best=max((v for t,v in eligible),default=None)
        assert best is not None and best == float(r['beds_60s'])
        gap=100*(opt-best)/opt
        assert math.isclose(gap,float(r['gap_60s_pct']),abs_tol=1e-8)
        first=min((t for t,v in eligible if v >= 0.95*opt-1e-9),default=None)
        assert (first is not None)==(r['reached_95']=='True')
        if first is not None:assert math.isclose(first,float(r['to_95_s']),abs_tol=1e-8)
        derived[(key[0],key[1])].append((gap,first,best))
    scaling=[]; timing=[]
    for scale in optima:
        for method in ('MIP','GA','SA'):
            rows=derived[(scale,method)]
            assert len(rows)==10
            times=[t if t is not None else math.inf for _,t,_ in rows]
            med=median(times)
            scaling.append(dict(scale=scale,strips=scale*2,method=method,runs=len(rows),
                optimum=optima[scale],median_beds=median(b for _,_,b in rows),
                median_gap_pct=median(g for g,_,_ in rows),
                reached_95=sum(t is not None for _,t,_ in rows),
                success_rate_pct=100*sum(t is not None for _,t,_ in rows)/len(rows),
                median_to_95_s=None if math.isinf(med) else med,median_to_95_censored=math.isinf(med)))
        rows=[r for r in raw if r['scale']==scale and r['method']=='MIP']
        assert all(r['status']=='optimal' and r['proven_in_budget'] for r in rows)
        total=mean(r['total_s'] for r in rows)
        generation=mean(r['candidate_gen_s'] for r in rows)
        solve=mean(r['elapsed'] for r in rows)
        timing.append(dict(scale=scale,strips=scale*2,runs=len(rows),other_mean_s=total-generation-solve,
            generation_mean_s=generation,model_solve_mean_s=solve,total_mean_s=total))
    # Rounded manuscript targets transcribed from Appendix A and Table 9.
    expected_resolution=[(206,2348,43,.042,.826,.165,1.033),(102,638,43,.023,.112,.033,.168),
        (68,302,38,.019,.049,.026,.094),(50,180,36,.015,.025,.009,.049),(34,96,37,.014,.012,.005,.031)]
    discrepancies=[]
    for r,values in zip(resolution,expected_resolution):
        for k,v in zip(('subunits','candidates','beds','other_s','generation_s','model_solve_mean_s','estimated_total_s'),values):
            if not math.isclose(r[k],v,abs_tol=.000501):
                discrepancies.append(dict(table='A.1',area_m2=r['area_m2'],field=k,
                    manuscript=v,recomputed=r[k],recomputed_rounded=round(r[k],3)))
    for r,vals in zip(timing,[(.021,.101,.034,.156),(.049,.214,.055,.318),(.085,.440,.107,.632),(.180,.862,.313,1.355),(.369,1.741,.515,2.625)]):
        for k,v in zip(('other_mean_s','generation_mean_s','model_solve_mean_s','total_mean_s'),vals):
            if not math.isclose(r[k],v,abs_tol=.000501):
                discrepancies.append(dict(table='A.2',strips=r['strips'],field=k,
                    manuscript=v,recomputed=r[k],recomputed_rounded=round(r[k],3)))
    for scale,ga,sa in [(1,42,42),(2,84,83),(4,166,164.5),(8,329,323),(16,641,635)]:
        for method,target in [('GA',ga),('SA',sa)]:
            row=next(r for r in scaling if r['scale']==scale and r['method']==method)
            assert row['median_beds']==target,(scale,method,row['median_beds'])
    for scale,method,time,count in [(4,'MIP',.626,10),(8,'MIP',1.283,10),(16,'MIP',2.610,10),
            (4,'GA',7.601,10),(8,'GA',41.247,8),(4,'SA',10.047,9)]:
        row=next(r for r in scaling if r['scale']==scale and r['method']==method)
        assert row['reached_95']==count
        assert math.isclose(row['median_to_95_s'],time,abs_tol=.000501)
    return dict(resolution=resolution,scaling=scaling,timing=timing,manuscript_discrepancies=discrepancies,
        timing_note='Resolution: single preparation capture + mean solve; scaling: mean full workflow; Fig.11: censored median thresholds.')

def main():
    result=analyze();out=ROOT/'results';out.mkdir(exist_ok=True)
    (out/'paper-summary.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    for key in ('resolution','scaling','timing'):
        with (out/f'{key}.csv').open('w',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=list(result[key][0]));writer.writeheader();writer.writerows(result[key])
    print('Analyzed 50 resolution runs and 150 scaling runs; validated Table 9 and Fig. 11 metrics.')
    print(f"Appendix table differences: {len(result['manuscript_discrepancies'])}; details in paper-summary.json.")
    print('Wrote results/paper-summary.json and three CSV summaries.')
if __name__=='__main__':main()
