"""Convergence of the amended particle-spectral reference; grid failures retained."""
import argparse,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def main(root):
    names=['plane-n32-t0.005-r4','plane-n64-t0.005-r4','plane-n64-t0.0025-r4'];data=[np.load(root/name/'plane-reference.npz') for name in names];metrics=[json.loads((root/name/'plane-metrics.json').read_text()) for name in names]
    checks={name:m['particle_spectral_reference_pass'] for name,m in zip(names,metrics)};changes={}
    for key,ref in [('density','theory_delta'),('momentum','theory_momentum'),('particle_source5','theory_source')]:
        vals=[(p[key]/(p[ref][p['center']] if key=='particle_source5' else p[ref]))[:,:2] for p in data]
        changes[key+'_mesh']=float(abs(vals[1]-vals[0]).max());changes[key+'_time']=float(abs(vals[2]-vals[1]).max());checks[key+'_mesh']=changes[key+'_mesh']<.03;checks[key+'_time']=changes[key+'_time']<.01
    runs=[json.loads((root/name/'run.json').read_text()) for name in names];report=dict(particle_spectral_reference_pass=all(checks.values()),grid_reference_pass=all(m['grid_reference_pass'] for m in metrics),checks=checks,changes=changes,seconds=sum(r['seconds'] for r in runs),peak_descendant_rss_bytes=max(r['peak_descendant_rss_bytes'] for r in runs),scope='m=1,2, five central native epochs near a=.7; nonlinear single-stream plane. HDF5 grid-potential derivative failures remain unresolved and excluded from acceptance.')
    (root/'reference-convergence.json').write_text(json.dumps(report,indent=2))
    fig,axs=plt.subplots(1,3,figsize=(12,3.5),layout='constrained')
    for j,p in enumerate(data):
        aa=p['a'][p['center']];theory=p['theory_source'][p['center']]
        for mode in range(2):axs[mode].plot(aa,100*(p['particle_source5'][:,mode]/theory[:,mode]-1).real,'o-',label=names[j].replace('plane-','').replace('-r4',''))
    p=data[1];aa=p['a'][p['center']];theory=p['theory_source'][p['center']]
    axs[2].plot(aa,100*(p['source5'][:,1]/theory[:,1]-1).real,'o-',label='CIC grid potential (failed)');axs[2].plot(aa,100*(p['particle_source5'][:,1]/theory[:,1]-1).real,'o-',label='Direct particle potential')
    for ax,title in zip(axs,['Particle potential: m=1','Particle potential: m=2','Same64³ run: estimator comparison']):ax.axhline(0,color='.5',lw=.7);ax.set(title=title,xlabel='Actual scale factor a',ylabel='Signed source error / exact [%]');ax.grid(alpha=.2);ax.legend(fontsize=7)
    fig.savefig(root/'reference-convergence.png',dpi=160);plt.close(fig);print(json.dumps(report,indent=2));return report['particle_spectral_reference_pass']
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);a=p.parse_args();raise SystemExit(0 if main(a.root) else 1)
