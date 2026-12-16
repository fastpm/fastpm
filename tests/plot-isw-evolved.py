"""Plot gate-3c measured diagnostics without filtering failed cases."""
import argparse,json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator,FixedLocator,FixedFormatter
p=argparse.ArgumentParser();p.add_argument('directory',type=Path);args=p.parse_args();root=args.directory
plt.rcParams.update({'font.family':'serif','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
colors=['#A65F42','#6B7654','#B08B45','#45392F']
fig,ax=plt.subplots(1,3,figsize=(12,3.5),layout='constrained')
for name,c in zip(['pilot-fixed','p16-m32-s40-r1','p16-m64-s40-r1'],colors):
 m=json.loads((root/name/'metrics.json').read_text());ss=m['shells'];k=[r['k'] for r in ss]
 ax[0].loglog(k,[r['relative_rms'] for r in ss],color=c,label=f"source mesh {m['mesh']}³")
 ax[1].semilogx(k,[r['correlation'] for r in ss],color=c)
 ax[2].plot([r['h'] for r in m['fd_comparisons']],[r['relative_rms'] for r in m['fd_comparisons']],'-o',color=c)
ax[0].axhline(.05,ls=':',color='black');ax[1].axhline(.99,ls=':',color='black');ax[2].axhline(.05,ls=':',color='black')
for a in ax[:2]:a.axvline(2*2*3.141592653589793/400,ls='--',color='#aaaaaa');a.set_xlabel('k [h/Mpc]')
ax[0].set(title='CIC spatial convergence',ylabel='RMS source discrepancy');ax[0].legend(fontsize=8)
ax[1].set(title='Source / potential-difference correlation',ylabel='Correlation coefficient')
ax[2].set(title='Centered-difference spacing',xlabel='Half-spacing in ln(a)',ylabel='Low-k RMS discrepancy')
for aa in ax[:2]:
 aa.xaxis.set_major_locator(FixedLocator([.02,.05,.1,.2,.5]));aa.xaxis.set_major_formatter(FixedFormatter(['.02','.05','.1','.2','.5']));aa.xaxis.set_minor_locator(NullLocator())
ax[2].set_xticks([.005,.01,.02])
fig.savefig(root/'spatial-temporal.png',dpi=180);plt.close(fig)
# The higher-resolution case, with all measured shells shown.
name='p32-m128-s160-r1';m=json.loads((root/name/'metrics.json').read_text());ss=m['shells'];k=[r['k'] for r in ss]
fig,ax=plt.subplots(1,3,figsize=(12,3.5),layout='constrained')
ax[0].loglog(k,[r['source_power'] for r in ss],label='Momentum source',color=colors[0]);ax[0].loglog(k,[r['fd_power'] for r in ss],'--',label='Potential difference',color=colors[1]);ax[0].legend(fontsize=8)
ax[1].semilogx(k,[r['power_ratio'] for r in ss],color=colors[0]);ax[1].axhline(1,color='black',ls=':')
ax[2].loglog(k,[r['relative_rms'] for r in ss],color=colors[0]);ax[2].axhline(.05,color='black',ls=':')
for a in ax:a.axvline(.031415926535897934,color='#aaaaaa',ls='--');a.set_xlabel('k [h/Mpc]')
ax[0].set(title='Evolved source power',ylabel='Mean squared Fourier amplitude');ax[1].set(title='Power ratio',ylabel='Momentum / finite difference');ax[2].set(title='Residual beyond the accepted range',ylabel='RMS discrepancy')
for aa in ax:
 aa.xaxis.set_major_locator(FixedLocator([.02,.05,.1,.2,.5,1.]));aa.xaxis.set_major_formatter(FixedFormatter(['.02','.05','.1','.2','.5','1']));aa.xaxis.set_minor_locator(NullLocator())
fig.savefig(root/'evolved-spectra.png',dpi=180);plt.close(fig)
fig,ax=plt.subplots(1,3,figsize=(12,3.5),layout='constrained')
for name,label,c in [('strong-p32-m64-s160-r1','64³ mesh / 160 steps',colors[0]),('strong-p32-m128-s160-r1','128³ mesh / 160 steps',colors[1]),('strong-p32-m64-s320-r1','64³ mesh / 320 steps',colors[2])]:
 m=json.loads((root/name/'metrics.json').read_text());rows=m['fd_comparisons'];ax[0].plot([r['h'] for r in rows],[r['relative_rms'] for r in rows],'-o',label=label,color=c)
 ss=m['shells'];ax[1].plot([r['k'] for r in ss],[r['correlation'] for r in ss],color=c);ax[2].plot([r['k'] for r in ss],[r['relative_rms'] for r in ss],color=c)
ax[0].set(title='Stronger-clustering source',xlabel='Half-spacing in ln(a)',ylabel='Low-k RMS discrepancy',yscale='log',xticks=[.005,.01,.02]);ax[0].axhline(.05,ls=':',color='black');ax[0].legend(fontsize=7)
for aa in ax[1:]:aa.set(xlabel='k [h/Mpc]',xlim=(0,.15));aa.axvline(.031415926535897934,color='#aaaaaa',ls='--')
ax[1].set(title='Mode correlation',ylabel='Correlation coefficient',ylim=(.9,1.002));ax[1].axhline(.99,ls=':',color='black')
ax[2].set(title='Scale dependence',ylabel='RMS discrepancy',yscale='log');ax[2].axhline(.05,ls=':',color='black')
fig.savefig(root/'strong-source.png',dpi=180);plt.close(fig)
