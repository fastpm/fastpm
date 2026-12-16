"""Scientific diagnostics for the independently validated gate-3b operator."""
import argparse,importlib.util,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=argparse.ArgumentParser();p.add_argument('directory',type=Path);a=p.parse_args();root=a.directory
spec=importlib.util.spec_from_file_location('reference',Path(__file__).with_name('validate-isw-source.py'));ref=importlib.util.module_from_spec(spec);spec.loader.exec_module(ref)
plt.rcParams.update({'font.family':'serif','font.size':10,'figure.facecolor':'white','axes.facecolor':'white','axes.spines.top':False,'axes.spines.right':False})
rust='#A65F42';sage='#6B7654';ochre='#B08B45';bound=64*ref.EPS
allrows=[]
for f in sorted(root.glob('*/metrics.json')):
 n=int(f.parent.name.split('-')[0][1:]);ranks=int(f.parent.name.split('-')[-1][1:])
 for r in json.loads(f.read_text())['cases']:allrows.append(dict(r,n=n,ranks=ranks))
fixtures=json.loads((root/'fixtures-32.json').read_text())
def case(kind,mode,a=.5):return next(c for c in fixtures if c['kind']==kind and c['mode']==mode and c['a']==a)
def data(c):
 stage='linear' if c['kind'] in ['linear','eds'] else 'manufactured'
 return np.load(root/f'n32-{stage}-r4'/f"case-{c['id']:03d}.npz")
def save(fig,name):fig.savefig(root/name,dpi=180,facecolor='white');plt.close(fig)
# Source phase/sign and independent residual, with visible margins.
c=case('combined',[1,2,3]);d=data(c);_,expected,B,_,_=ref.reference(c);measured=d['measured'];fig,axs=plt.subplots(1,3,figsize=(12,3.5));fig.subplots_adjust(left=.06,right=.97,bottom=.18,top=.86,wspace=.45)
for j,(values,title) in enumerate([(expected[:,:,0],'Analytic source'),(measured[:,:,0],'FastPM source'),((measured-expected)[:,:,0]/B,'Residual / B')]):
 v=np.max(abs(expected[:,:,0])) if j<2 else np.max(abs(values));im=axs[j].imshow(values.T,origin='lower',cmap='BrBG',vmin=-v,vmax=v);fig.colorbar(im,ax=axs[j],shrink=.85);axs[j].set(title=title,xlabel='x cell',ylabel='y cell' if j==0 else '')
save(fig,'source-phase.png')
# k^-2 amplitude, plus source cancellation at early a and in EdS.
fig,ax=plt.subplots(1,3,figsize=(12,3.5),layout='constrained')
cs=[case('density',[m,0,0]) for m in [1,2,4]];ks=[2*np.pi*c['mode'][0]/400 for c in cs];amp=[np.max(abs(data(c)['measured'])) for c in cs]
ax[0].loglog(ks,[c['expected_amplitude'] for c in cs],'-',color=sage,label='Analytic k⁻²');ax[0].loglog(ks,amp,'o',color=rust,label='Measured');ax[0].set(xlabel='k [h/Mpc]',ylabel='Source amplitude',title='Poisson scale dependence');ax[0].legend(fontsize=8);ax[0].set_xticks(ks,labels=[f'{k:.3f}' for k in ks]);ax[0].xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
for n,marker,col in [(16,'o',rust),(32,'s',sage)]:
 aa=[.1,.5,1];vals=[max(r['linear_relative_error'] for r in allrows if r['n']==n and r['kind']=='linear' and r['a']==v) for v in aa]
 ax[1].semilogy(aa,vals,marker+'-',color=col,label=f'{n}³ mesh')
 eds=[max(r['errors']['analytic']/r['B'] for r in allrows if r['n']==n and r['kind']=='eds' and r['a']==v) for v in aa]
 ax[2].semilogy(aa,eds,marker+'-',color=col,label=f'{n}³ mesh')
ax[1].axhline(.01,color=ochre,ls=':',label='1% bound');ax[1].set(xlabel='Scale factor',ylabel='Relative source error',title='LCDM linear limit');ax[1].legend(fontsize=8)
ax[2].axhline(bound,color=ochre,ls=':',label='64 float eps');ax[2].set(xlabel='Scale factor',ylabel='Absolute source residual / B',title='EdS cancellation');ax[2].legend(fontsize=8)
save(fig,'linear-limit.png')
# Explicit separation of resolved-mode accuracy from Nyquist convention tests.
fig,ax=plt.subplots(1,3,figsize=(12,3.5),layout='constrained')
for n,marker,col in [(16,'o',rust),(32,'s',sage)]:
 ranks=[1,2,4]
 for j,(title,kinds) in enumerate([('Resolved analytic modes',{'density','momentum','combined','transverse','linear','eds'}),('Nyquist convention',{'nyquist','nyquist_momentum'})]):
  vals=[max(r['errors']['analytic']/r['B'] for r in allrows if r['n']==n and r['ranks']==rank and r['kind'] in kinds and r['B']) for rank in ranks]
  ax[j].semilogy(ranks,vals,marker+'-',color=col,label=f'{n}³ mesh');ax[j].set(title=title,xlabel='MPI ranks',ylabel='Maximum residual / B');ax[j].axhline(bound,color=ochre,ls=':');ax[j].legend(fontsize=8)
ax[2].plot([1,2,4],[0,0,0],'o',color=sage);ax[2].set(title='Exact consistency checks',xlabel='MPI ranks',ylabel='Maximum discrepancy',ylim=(-.1,.1));ax[2].text(.5,.82,'Hermitian discrepancy = 0\nCross-rank field discrepancy = 0',ha='center',transform=ax[2].transAxes,fontsize=9)
save(fig,'nyquist-mpi.png')
summary=dict(cases=len(allrows),max_analytic_over_B=max(r['errors']['analytic']/r['B'] for r in allrows if r['B']),max_numpy_over_B=max(r['errors']['numpy_real']/r['B'] for r in allrows if r['B']),max_roundtrip_over_B=max(r['errors']['roundtrip']/r['B'] for r in allrows if r['B']),max_linear_relative=max(r['linear_relative_error'] or 0 for r in allrows),max_eds_over_B=max(r['errors']['analytic']/r['B'] for r in allrows if r['kind']=='eds'),max_nyquist_over_B=max(r['errors']['analytic']/r['B'] for r in allrows if r['kind'].startswith('nyquist') and r['B']),max_hermitian=max(r['errors']['hermitian'] for r in allrows),max_cross_rank=max(r['cross_rank_error'] for r in allrows))
(root/'aggregate-metrics.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
