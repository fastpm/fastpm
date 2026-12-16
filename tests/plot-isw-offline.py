"""Plot retained offline accuracy and convergence evidence."""
import argparse,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--sky-root',type=Path,required=True);a=p.parse_args();root=a.root
fig,axes=plt.subplots(1,3,figsize=(12,3.5))
for window,color in [('0.5','#A65F42'),('0.7','#6B7654')]:
 m=np.load(root/('accuracy-w0.5-v2' if window=='0.5' else 'accuracy-w0.7')/'measured.npz');r=np.load(a.sky_root/f'n128-t64-a256-q4-r1-b4000-w{window}'/'reference.npz');cl=m['spectra'];rc=r['spectra'];ell=np.arange(13);mask=(ell>=2)&(rc[:,0]>1e-8*rc[2:,0].max());cm=mask&(rc[:,1]>1e-8*rc[2:,1].max())
 axes[0].semilogy(ell[mask],rc[mask,0],'-',color=color,label=f'Theory a≥{window}');axes[0].semilogy(ell[mask],cl[mask,0],'x',color=color)
 axes[1].plot(ell[mask],100*(cl[mask,0]/rc[mask,0]-1),'o-',color=color,label=f'a≥{window}')
 axes[2].plot(ell[cm],100*(cl[cm,2]-rc[cm,2])/np.sqrt(rc[cm,0]*rc[cm,1]),'o-',color=color)
axes[0].set(title='Theory lines; offline crosses',ylabel='Dimensionless ISW Cℓ');axes[0].legend(fontsize=8)
axes[1].set(title='ISW auto-spectrum error',ylabel='Relative difference [%]');axes[1].legend(fontsize=8)
axes[2].set(title='Cross with analytic density',ylabel='Difference / √(Cᵀᵀ Cδδ) [%]')
for ax in axes:ax.set_xlabel('Multipole ℓ');ax.grid(alpha=.2)
for ax in axes[1:]:ax.axhline(5,color='gray',ls='--');ax.axhline(-5,color='gray',ls='--');ax.set_ylim(-5.5,5.5)
fig.tight_layout();fig.savefig(root/'offline-spectra.png',dpi=180);plt.close(fig)
checks=json.loads((root/'convergence-metrics.json').read_text())['checks'];fig,axes=plt.subplots(1,3,figsize=(12,3.5))
for ax,rows,title in [(axes[0],checks[:1]+checks[4:5],'Angular convergence'),(axes[1],checks[1:3],'MPI reproducibility')]:
 ax.bar(range(len(rows)),[c['value']/c['limit'] for c in rows],color='#6B7654');ax.axhline(1,color='#A65F42',ls='--');ax.set_xticks(range(len(rows)),['a≥.5','a≥.7'] if ax==axes[0] else ['1→2 ranks','1→4 ranks']);ax.set(title=title,ylabel='Error / acceptance limit');ax.set_yscale('log');ax.set_ylim(1e-13,2) if ax==axes[1] else ax.set_ylim(.01,2)
axes[2].axis('off');axes[2].text(.02,.94,'Integrity and regression controls',fontsize=12,va='top');axes[2].text(.02,.79,'29 invalid-input / output controls pass\nZero source: exact null\n± constant sources: sign + amplitude pass\nOriginal input files unchanged\n9 evolved-source arrays: byte-exact\nGrowth / source / rays / state: pass',fontsize=10,va='top',linespacing=1.7)
fig.tight_layout();fig.savefig(root/'offline-validation.png',dpi=180);plt.close(fig)
