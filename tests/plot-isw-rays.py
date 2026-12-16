"""Scientific plots for gate4 analytic sampler and ray controls."""
import argparse,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator,FixedLocator,FixedFormatter
p=argparse.ArgumentParser();p.add_argument('directory',type=Path);a=p.parse_args();root=a.directory
rows=json.loads((root/'rays-final/metrics.json').read_text());sam=json.loads((root/'sampler-final/summary.json').read_text())['metrics']
plt.rcParams.update({'font.family':'serif','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
rust='#A65F42';sage='#6B7654';ochre='#B08B45'
fig,ax=plt.subplots(1,3,figsize=(12,3.5),layout='constrained')
for c,label,color in [(2,'Axis wave',rust),(3,'Oblique wave',sage)]:
 rr=[x for x in sam if x['case']==c and x['ranks']==1];n=np.array([x['mesh'] for x in rr]);e=np.array([x['error'] for x in rr]);ax[0].loglog(n,e,'o-',color=color,label=label)
ax[0].loglog(n,e[0]*(n/n[0])**-2,':',color=ochre,label='Second order');ax[0].set(title='Spatial interpolation',xlabel='Mesh cells per side',ylabel='Maximum sampling error');ax[0].legend(fontsize=8)
for c,title,index in [(6,'Radial quadrature',1),(4,'Source-time interpolation',2)]:
 rr=[x for x in rows if x['case']==c and x['ranks']==1 and x['mesh']==128 and x['ray']==0];xx=np.array([x['nodes']-(1 if c==6 else 0) for x in rr]);ee=np.array([x['scaled_error'] for x in rr]);ax[index].loglog(xx,ee,'o-',color=rust);ax[index].loglog(xx,ee[0]*(xx/xx[0])**-2,':',color=ochre,label='Second order');ax[index].set(title=title,xlabel='Intervals',ylabel='Absolute error / integral scale');ax[index].legend(fontsize=8)
for aa,ticks in zip(ax,[[16,32,64,128],[4,8,16,32,64,128],[2,4,8,16,32]]):
 aa.xaxis.set_major_locator(FixedLocator(ticks));aa.xaxis.set_major_formatter(FixedFormatter([str(x) for x in ticks]));aa.xaxis.set_minor_locator(NullLocator())
fig.savefig(root/'ray-convergence.png',dpi=180);plt.close(fig)
fig,ax=plt.subplots(1,3,figsize=(12,3.5),layout='constrained')
for c,color,label in [(2,rust,'Static source wave'),(3,sage,'Time-varying wave')]:
 rr=[x for x in rows if x['case']==c and x['mesh']==128 and x['ranks']==1];ax[0].plot([x['expected'] for x in rr],[x['measured'] for x in rr],'o',color=color,label=label)
ax[0].plot([0,.7],[0,.7],':',color=ochre);ax[0].set(title='Analytic ray recovery',xlabel='Analytic integral',ylabel='Measured integral');ax[0].legend(fontsize=8)
rr=[x for x in rows if x['case']==5 and x['mesh']==128 and x['ranks']==1];ax[1].plot([x['ray'] for x in rr],[x['scaled_error'] for x in rr],'o',color=rust);ax[1].axhline(.001,color=ochre,ls=':');ax[1].set(title='Near-zero / signed-ray control',xlabel='Ray index',ylabel='Absolute error / integral scale',yscale='log');ax[1].text(.5,.72,'Zero input: exactly zero output',ha='center',transform=ax[1].transAxes,fontsize=9)
ax[2].plot([1,2,4],[max(x['cross_rank'] for x in rows if x['ranks']==r) for r in [1,2,4]],'o-',color=sage);ax[2].set(title='MPI consistency',xlabel='Ranks',ylabel='Maximum absolute discrepancy');ax[2].ticklabel_format(axis='y',style='sci',scilimits=(0,0))
fig.savefig(root/'ray-validation.png',dpi=180);plt.close(fig)
