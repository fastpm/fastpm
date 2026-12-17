"""Frozen mesh/time convergence and retained execution-scope limits."""
import argparse,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def normalized(rows,key):
    if key=='velocity':return np.array([(r['velocity_real']+1j*r['velocity_imag'])/(1j*r['velocity_expected_imag']) for r in rows])
    return np.array([(r[key+'_real']+1j*r[key+'_imag'])/r[key+'_expected'] for r in rows])

def main(root):
    names=['linear-n32-t02-r4','linear-n64-t02-r4','linear-n64-t01-r4'];results=[json.loads((root/name/'linear-metrics.json').read_text()) for name in names]
    checks={name:result['passed'] for name,result in zip(names,results)};changes={}
    for key in ('density','velocity','potential'):
        values=[normalized(result['rows'],key) for result in results]
        changes[key+'_mesh']=float(np.max(abs(values[1]-values[0])));changes[key+'_time']=float(np.max(abs(values[2]-values[1])))
        checks[key+'_mesh']=changes[key+'_mesh']<.02;checks[key+'_time']=changes[key+'_time']<.002
    runs=[json.loads((root/name/'run.json').read_text()) for name in names]
    report=dict(passed=all(checks.values()),checks=checks,changes=changes,seconds=sum(r['seconds'] for r in runs),peak_descendant_rss_bytes=max(r['peak_descendant_rss_bytes'] for r in runs),scope='Single linear plane mode; unmodified gevolution, MPI4 2x2 only. MPI1/2 reference unsupported by observed self-send deadlocks. No nonlinear pass.',normalization='Compare signed complex coefficients divided by theory at each actual epoch; requested output indices match, actual times differ across step refinements.')
    (root/'linear-batch-metrics.json').write_text(json.dumps(report,indent=2))
    fig,axs=plt.subplots(1,3,figsize=(12,3.5),layout='constrained')
    for ax,key in zip(axs,('density','velocity','potential')):
        for name,result in zip(names,results):
            a=[r['a'] for r in result['rows']];ax.plot(a,100*(normalized(result['rows'],key).real-1),'o-',label=name.replace('linear-',''))
        ax.axhline(0,color='.5',lw=.7);ax.set(xlabel='Actual scale factor a',ylabel='Signed residual / theory [%]',title=key.capitalize());ax.grid(alpha=.2)
    axs[0].legend(fontsize=7);fig.savefig(root/'linear-convergence.png',dpi=160);plt.close(fig)
    print(json.dumps(report,indent=2));return report['passed']
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);a=p.parse_args();raise SystemExit(0 if main(a.root) else 1)
