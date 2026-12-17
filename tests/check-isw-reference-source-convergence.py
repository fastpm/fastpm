"""Final separated refinement/MPI gates for the matched nonlinear plane source."""
import argparse,importlib.util,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
spec=importlib.util.spec_from_file_location('runner',Path(__file__).with_name('validate-isw-reference-source.py'));runner=importlib.util.module_from_spec(spec);spec.loader.exec_module(runner)

def main(root):
    names=dict(mesh64='fastpm-n64-t0.005-r1',mesh128='fastpm-p64-m128-t0.005-r1',particles32='fastpm-p32-m128-t0.005-r1',fine='fastpm-p64-m128-t0.0025-r1',mpi2='fastpm-p64-m128-t0.0025-r2',mpi4='fastpm-p64-m128-t0.0025-r4')
    data={k:np.load(root/v/'source-modes.npz') for k,v in names.items()};metrics={k:json.loads((root/v/'source-metrics.json').read_text()) for k,v in names.items()}
    normalized={k:v['source'][:,:2]/v['theory'][:,:2] for k,v in data.items()};changes={};checks={k:m['passed'] for k,m in metrics.items()}
    for key,a,b,bound in [('mesh','mesh64','mesh128',.03),('particles','particles32','mesh128',.03),('time','mesh128','fine',.01),('mpi2','fine','mpi2',1e-5),('mpi4','fine','mpi4',1e-5)]:
        changes[key]=float(abs(normalized[a]-normalized[b]).max());checks[key+'_convergence']=changes[key]<bound
    full_field_mpi={}
    for tag in ['mpi2','mpi4']:
        errors=[]
        for index in range(2,7):
            a,L,base=runner.read_fields(root/names['fine']/f'fields-{index:03d}.bin');aa,LL,other=runner.read_fields(root/names[tag]/f'fields-{index:03d}.bin');assert a==aa and L==LL
            errors.append(float(abs(base[4]-other[4]).max()/abs(base[4]).max()))
        full_field_mpi[tag]=max(errors);checks[tag+'_full_field']=max(errors)<1e-5
    reference=json.loads((root/'reference-convergence.json').read_text());checks['independent_reference']=reference['particle_spectral_reference_pass']
    fine=metrics['fine'];allruns=[json.loads(p.read_text()) for p in root.glob('fastpm-*/source-metrics.json')]
    result=dict(passed=all(checks.values()),checks=checks,changes=changes,full_field_mpi=full_field_mpi,max_theory=max(r['source_theory_error'] for r in fine['rows']),max_reference=max(r['source_reference_error'] for r in fine['rows']),max_painting=max(max(r['painting_errors']) for m in metrics.values() for r in m['rows']),min_correlation=min(m['correlation'] for m in metrics.values()),source_run_seconds=sum(m['seconds'] for m in allruns),peak_sum_rank_rss_bytes=max(m['peak_sum_rank_rss_bytes'] for m in allruns),original_grid_reference_pass=False,coarse_fastpm32_pass=False,scope='m=1,2; k<=.03141593 h/Mpc; a≈.673–.729; plane-symmetric single-stream LCDM. Final64³ particles,128³ source mesh, external step.0025. No arbitrary-grid, generic3D, shell-crossed or sky validation.')
    (root/'source-convergence.json').write_text(json.dumps(result,indent=2))
    fig,axs=plt.subplots(1,3,figsize=(12,3.5),layout='constrained')
    for key,label in [('mesh64','64³ source mesh'),('mesh128','128³ source mesh'),('fine','128³, half time step')]:
        p=data[key]
        for j in range(2):axs[j].plot(p['a'],100*(p['source'][:,j]/p['theory'][:,j]-1).real,'o-',label=label)
    p=data['fine'];j=2;axs[2].bar(np.arange(2)-.25,p['theory'][j,:2].real,width=.25,label='Exact theory');axs[2].bar(np.arange(2),p['source'][j,:2].real,width=.25,label='Full momentum');axs[2].bar(np.arange(2)+.25,p['semilinear'][j,:2].real,width=.25,label='Semilinear');axs[2].set_xticks([0,1],['m=1','m=2']);axs[2].set(title='Nonlinear term changes the sign',ylabel='Source coefficient per ln(a)');axs[2].ticklabel_format(axis='y',style='sci',scilimits=(0,0));axs[2].axhline(0,color='.5',lw=.7)
    for j in range(2):axs[j].set(title=f'Full source: m={j+1}',xlabel='Actual scale factor a',ylabel='Signed error / exact [%]');axs[j].axhline(0,color='.5',lw=.7)
    for ax in axs:ax.grid(alpha=.2);ax.legend(fontsize=7)
    fig.savefig(root/'matched-source.png',dpi=160);plt.close(fig)
    fig,ax=plt.subplots(figsize=(12,3.5),layout='constrained');labels=['Mesh64→128','Particles32→64','Time step /2','MPI1→2','MPI1→4'];values=np.array([changes[k] for k in ['mesh','particles','time','mpi2','mpi4']]);bounds=np.array([.03,.03,.01,1e-5,1e-5]);ax.bar(np.arange(5),values/bounds,color='#6b7654');ax.axhline(1,color='#a65f42',ls='--',label='Acceptance limit');ax.set_xticks(np.arange(5),labels);ax.set(ylabel='Measured change / frozen bound',title='Separated convergence checks');ax.legend();fig.savefig(root/'source-validation.png',dpi=160);plt.close(fig)
    print(json.dumps(result,indent=2));return result['passed']
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);a=p.parse_args();raise SystemExit(0 if main(a.root) else 1)
