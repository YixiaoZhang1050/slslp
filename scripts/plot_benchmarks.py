"""Diagnostic reconstructions of paper metrics; no solver invocation."""
from analyze_results import analyze, ROOT
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter

def main():
    data=analyze();out=ROOT/'results';out.mkdir(exist_ok=True)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False})
    r=data['resolution'];x=[v['area_m2'] for v in r]
    fig,axes=plt.subplots(1,3,figsize=(10,3),layout='constrained')
    axes[0].plot(x,[v['beds'] for v in r],'o-',color='#444444');axes[0].set_ylabel('Optimal bed count')
    axes[1].plot(x,[v['candidates'] for v in r],'o-',color='#444444');axes[1].set_ylabel('Candidate count')
    for key,label,fmt,color in [('estimated_total_s','Workflow','o-','#245B96'),('generation_s','Generation','D--','#7353A6'),('model_solve_mean_s','Model + solve','s-.','#B45522')]:
        axes[2].plot(x,[v[key] for v in r],fmt,label=label,color=color)
    axes[2].set_yscale('log');axes[2].set_ylabel('Time (s, log scale)');axes[2].legend(fontsize=7)
    for ax in axes:ax.set_xlabel('Target sub-unit area (m²)');ax.set_xticks(x);ax.grid(axis='y',alpha=.2)
    fig.savefig(out/'resolution.png',dpi=180);fig.savefig(out/'resolution.pdf');plt.close(fig)
    fig,axes=plt.subplots(1,3,figsize=(10,3),layout='constrained')
    for method,label,color,fmt in [('MIP','Proposed method','#245B96','o-'),('GA','GA','#16816B','^--'),('SA','SA','#B45522','s-.')]:
        rows=[r for r in data['scaling'] if r['method']==method];x=[r['strips'] for r in rows]
        axes[0].plot(x,[r['median_gap_pct'] for r in rows],fmt,color=color,label=label)
        axes[1].plot(x,[r['success_rate_pct'] for r in rows],fmt,color=color)
        # Stop the measured line at censored medians; mark censoring separately.
        axes[2].plot(x,[r['median_to_95_s'] if not r['median_to_95_censored'] else float('nan') for r in rows],fmt,color=color)
        for r in rows:
            if r['median_to_95_censored']:axes[2].scatter(r['strips'],90,marker=fmt[0],facecolors='none',edgecolors=color)
    axes[0].set_ylabel('Median optimality gap (%)');axes[0].legend(fontsize=7)
    axes[1].set_ylabel('Runs reaching 95% (%)');axes[1].set_ylim(-5,105)
    axes[2].set_ylabel('Median time to 95% (s)');axes[2].set_yscale('log');axes[2].set_ylim(.08,140)
    axes[2].set_yticks([.1,1,10,60,90],['0.1','1','10','60','>60']);axes[2].axhline(60,color='#888888',linestyle=':',linewidth=.7)
    for ax in axes:ax.set_xscale('log',base=2);ax.set_xticks([2,4,8,16,32],[2,4,8,16,32]);ax.set_xlabel('Number of strips');ax.grid(axis='y',alpha=.2)
    fig.savefig(out/'scaling.png',dpi=180);fig.savefig(out/'scaling.pdf');plt.close(fig)
    print('Wrote diagnostic charts to results/. Hollow markers indicate censored medians, not measured times.')
if __name__=='__main__':main()
