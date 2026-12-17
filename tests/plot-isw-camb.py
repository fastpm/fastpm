"""Scientific figures for the finite-band external linear comparison."""
import argparse,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);a=p.parse_args();root=a.root;final=root/'k513-t512-b4h4';d=np.load(final/'transfers.npz');plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
fig,ax=plt.subplots(1,3,figsize=(12,3.5),layout='constrained')
for j,(name,label) in enumerate([('phi','Potential'),('source','Time-derivative source')]):
 residual=100*np.max(abs(d['fastpm_'+name]/d[name]-1),axis=1);ax[j].semilogx(d['kh'],residual,color='#A65F42');ax[j].axhline(2,color='k',ls='--',label='2% bound');ax[j].set(xlabel='k (h/Mpc)',ylabel='Max relative difference (%)',title=label);ax[j].legend(fontsize=8)
ax[2].plot(d['a'][:-1],100*abs(d['fastpm_chi'][:-1]/d['chi'][:-1]-1),color='#6B7654');ax[2].axhline(.2,color='k',ls='--',label='0.2% bound');ax[2].set(xlabel='Scale factor a',ylabel='Relative distance difference (%)',title='Radiation-free distance');ax[2].legend(fontsize=8)
fig.savefig(root/'camb-source.png',dpi=180);plt.close(fig)
fig,ax=plt.subplots(1,3,figsize=(12,3.5),layout='constrained');ells=np.arange(2,31)
for amin,color in [(.5,'#A65F42'),(.7,'#6B7654')]:
 s=np.load(final/f'spectra-w{amin}.npz')['fine'];fac=ells*(ells+1)/(2*np.pi)
 for j,title in enumerate(['ISW auto','Density-shell auto','ISW × density']):
  if j==1 and amin==.7:continue
  ax[j].plot(ells,fac*s[:,0,j],color=color,label=f'CAMB, a≥{amin}');ax[j].plot(ells[::3],(fac*s[:,1,j])[::3],'o',ms=3,color=color,label=f'FastPM, a≥{amin}');ax[j].set(xlabel='Multipole ell',ylabel='ell(ell+1) C_ell / 2π',title=title);ax[j].set_yscale('log')
for axis in ax:axis.legend(fontsize=7);axis.grid(alpha=.2)
fig.savefig(root/'camb-spectra.png',dpi=180);plt.close(fig)
fig,ax=plt.subplots(1,3,figsize=(12,3.5),layout='constrained')
for amin,color in [(.5,'#A65F42'),(.7,'#6B7654')]:
 s=np.load(final/f'spectra-w{amin}.npz')['fine'];err=100*abs(s[:,1]-s[:,0]);ax[0].semilogy(ells,err[:,0]/s[:,0,0],color=color,label=f'ISW, a≥{amin}');ax[1].semilogy(ells,err[:,2]/np.sqrt(s[:,0,0]*s[:,0,1]),color=color,label=f'a≥{amin}')
for axis,title in zip(ax[:2],['ISW auto residual','ISW–density residual']):axis.axhline(5,color='k',ls='--',label='5% bound');axis.set(xlabel='Multipole ell',ylabel='Residual (%)',title=title);axis.legend(fontsize=8)
b=json.loads((root/'batch-metrics.json').read_text());kinds=['k quadrature','time quadrature','hierarchy 1→2','hierarchy 2→4','accuracy 2→4'];values=[100*max(max(c['values']) for c in b['checks'] if k in c['name']) for k in kinds];ax[2].bar(np.arange(5),values,color='#6B7654');ax[2].set_yscale('log');ax[2].axhline(.2,color='k',ls='--');ax[2].set(xticks=np.arange(5),xticklabels=['k','time','l:1→2','l:2→4','acc:2→4'],ylabel='Max spectral change (%)',title='Independent refinements');ax[2].tick_params(axis='x',labelsize=8)
fig.savefig(root/'camb-validation.png',dpi=180);plt.close(fig)
