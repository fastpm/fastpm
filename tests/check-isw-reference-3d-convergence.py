"""Frozen3D source accuracy, separated refinement, and full-field MPI checks."""
import argparse,importlib.util,json
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline,interp1d
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
spec=importlib.util.spec_from_file_location('runner',Path(__file__).with_name('validate-isw-reference-3d-source.py'));runner=importlib.util.module_from_spec(spec);spec.loader.exec_module(runner);refcheck=runner.refcheck

def main(root):
 names=dict(mesh64='fastpm-p64-m64-t0.005-r1',mesh128='fastpm-p64-m128-t0.005-r1',particles32='fastpm-p32-m128-t0.005-r1',fine='fastpm-p64-m128-t0.0025-r1',mpi2='fastpm-p64-m128-t0.0025-r2',mpi4='fastpm-p64-m128-t0.0025-r4')
 data={k:np.load(root/v/'source-modes.npz') for k,v in names.items()};metrics={k:json.loads((root/v/'source-metrics.json').read_text()) for k,v in names.items()};checks={k:metrics[k]['passed'] for k in ['fine','mpi2','mpi4']};checks.update({k+'_import':m['checks']['import_closure'] and m['checks']['external_density'] for k,m in metrics.items()});changes={};interpolation={}
 for key,a,b,bound in [('mesh','mesh64','mesh128',.03),('particles','particles32','mesh128',.03),('time','mesh128','fine',.01),('mpi2','fine','mpi2',1e-5),('mpi4','fine','mpi4',1e-5)]:
  coarse,fine=data[a],data[b];tc=np.log(coarse['a']);tf=np.log(fine['a']);target=CubicSpline(tf,fine['source'])(tc);alternative=interp1d(tf,fine['source'],axis=0,kind='linear',fill_value='extrapolate')(tc);reference=CubicSpline(tf,fine['reference'])(tc)
  # Normalize refinement errors by the same independent source at the compared epoch.
  change=np.linalg.norm(coarse['source']-target,axis=1)/np.linalg.norm(reference,axis=1);ic=np.linalg.norm(alternative-target,axis=1)/np.linalg.norm(reference,axis=1)
  changes[key]=float(change.max());interpolation[key]=float(ic.max());checks[key+'_convergence']=changes[key]<bound;checks[key+'_interpolation']=interpolation[key]<.002
 full={}
 for tag in ['mpi2','mpi4']:
  errors=[]
  for index in range(2,7):
   a,L,base=runner.base.read_fields(root/names['fine']/f'fields-{index:03d}.bin');aa,LL,other=runner.base.read_fields(root/names[tag]/f'fields-{index:03d}.bin');assert a==aa and L==LL;errors.append(float(abs(base[4]-other[4]).max()/abs(base[4]).max()))
  full[tag]=max(errors);checks[tag+'_full_field']=full[tag]<1e-5
 checks['independent_reference']=json.loads((root/'reference-convergence.json').read_text())['passed'];fine=metrics['fine']
 result=dict(passed=all(checks.values()),checks=checks,coarse_accuracy_pass={k:metrics[k]['passed'] for k in ['mesh64','mesh128','particles32']},changes=changes,interpolation_changes=interpolation,full_field_mpi=full,max_reference_error=max(r['source_reference_error'] for r in fine['rows']),max_shell_power_error=max(max(r['shell_power_error']) for r in fine['rows']),min_correlation=min(r['correlation'] for r in fine['rows']),max_painting=max(max(r['painting_errors']) for m in metrics.values() for r in m['rows']),source_run_seconds=sum(m['seconds'] for m in metrics.values()),peak_sum_rank_rss_bytes=max(m['peak_sum_rank_rss_bytes'] for m in metrics.values()),scope='16 complex modes0<|q|²≤4, five native epochs near a=.7, deterministic3D fixture. No general nonlinear sky, cosmological ensemble or all-scale claim.')
 (root/'source-convergence.json').write_text(json.dumps(result,indent=2))
 fig,axs=plt.subplots(1,3,figsize=(12,3.5),layout='constrained');j=2;p=data['fine'];rows=fine['rows'];q2=refcheck.Q2
 for key,label in [('reference','Independent reference'),('source','Full momentum'),('semilinear','Semilinear')]:axs[0].plot(range(1,5),[np.sum(abs(p[key][j,q2==s])**2)/2 for s in range(1,5)],'o-',label=label)
 axs[0].set(yscale='log',xlabel='Shell |q|²',ylabel='Source shell power',title='Central epoch source power');axs[0].legend(fontsize=7)
 for key,label in [('mesh64','64³ source mesh'),('mesh128','128³ source mesh'),('fine','128³, half time step')]:axs[1].plot(data[key]['a'],[100*r['source_reference_error'] for r in metrics[key]['rows']],'o-',label=label)
 axs[1].axhline(5,color='brown',ls='--');axs[1].set(xlabel='Actual scale factor a',ylabel='Band RMS residual [%]',title='Matched source error');axs[1].legend(fontsize=7)
 for j,row in enumerate(rows):axs[2].plot(range(1,5),100*np.array(row['shell_power_error']),'o-',label=f'a={row["a"]:.3f}')
 axs[2].axhline(5,color='brown',ls='--');axs[2].set(xlabel='Shell |q|²',ylabel='Absolute power error [%]',title='Resolved shell accuracy');axs[2].legend(fontsize=7)
 for ax in axs:ax.grid(alpha=.2)
 fig.savefig(root/'matched-source.png',dpi=160);plt.close(fig)
 fig,axs=plt.subplots(1,3,figsize=(12,3.5),layout='constrained');axs[0].plot(p['a'],[r['correlation'] for r in rows],'o-');axs[0].axhline(.995,color='brown',ls='--');axs[0].set(title='Band correlation',xlabel='Actual scale factor a',ylabel='r(source, reference)')
 axs[1].plot(p['a'],[100*r['source_reference_error'] for r in rows],'o-',label='Full');axs[1].plot(p['a'],[100*r['semilinear_reference_error'] for r in rows],'o-',label='Semilinear');axs[1].set(title='Nonlinear contribution matters',xlabel='Actual scale factor a',ylabel='Band RMS residual [%]');axs[1].legend()
 labels=['Mesh','Particles','Time','MPI2','MPI4'];keys=['mesh','particles','time','mpi2','mpi4'];bounds=[.03,.03,.01,1e-5,1e-5];axs[2].bar(labels,[changes[k]/b for k,b in zip(keys,bounds)],color='#6b7654');axs[2].axhline(1,color='brown',ls='--');axs[2].set(title='Separated refinements',ylabel='Measured / frozen bound');axs[2].tick_params(axis='x',labelrotation=20)
 for ax in axs:ax.grid(alpha=.2)
 fig.savefig(root/'source-validation.png',dpi=160);plt.close(fig);print(json.dumps(result,indent=2));return result['passed']
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);a=p.parse_args();raise SystemExit(0 if main(a.root) else 1)
