"""Exact nonlinear plane versus independent particle and potential snapshots."""
import argparse,importlib.util,json,re
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def load(name,file):
    spec=importlib.util.spec_from_file_location(name,Path(__file__).with_name(file));module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module);return module
fixture=load('fixture','validate-isw-gevolution.py');linear=load('linear','check-isw-gevolution.py');analytic=load('analytic','validate-isw-plane-theory.py')

def derivative(times,values,index,width):
    sel=np.arange(index-width,index+width+1);offset=times[sel]-times[index]
    mat=np.array([offset**power for power in range(len(sel))]);rhs=np.zeros(len(sel));rhs[1]=1
    return np.linalg.solve(mat,rhs)@values[sel]

def analyze(root):
    cfg=json.loads((root/'config.json').read_text());n=cfg['n'];k=2*np.pi/cfg['L'];modes=np.arange(1,9)
    bg=np.loadtxt(root/'reference_background.dat');cycles=[int(x) for x in re.findall(r'writing snapshot.*?\(cycle (\d+)\)',(root/'run.log').read_text())];snaps=sorted(root.glob('snap*_cdm'));assert len(snaps)==len(cycles)==9
    times=[];density=[];momentum=[];phi=[];rawphi=[];theory=[];mass=[];poisson=[];clocks=[]
    for path,cycle in zip(snaps,cycles):
        a,L,pos,vel,ids=fixture.read_gadget(path);assert len(ids)==n**3 and L==cfg['L']
        stem=str(path)[:-4];rho=linear.field(stem+'_rhoN.h5');potential=linear.field(stem+'_psiN.h5');force=linear.field(stem+'_phi.h5')
        previous_a=bg[bg[:,0]==cycle-1,2][0];dtau=min(48/n,cfg['step']/(previous_a*np.sqrt(.3/previous_a**3+.7)*L/2997.92458))
        vel=linear.synchronized_velocity(pos,vel,force,dtau)
        phase=np.exp(-1j*np.outer(modes,k*pos[:,0]));density.append(2*phase.mean(axis=1));momentum.append(2*(phase*vel[:,0]).mean(axis=1))
        # Store only the scientifically required converted data, with original files intact.
        times.append(a);theory.append(analytic.theory(a));rr=2*np.fft.fftn(rho)[0,0,modes]/n**3;pp=2*np.fft.fftn(potential)[0,0,modes]/n**3
        keff=2*n*np.sin(np.pi*modes/n)/L;rawphi.append(pp);phi.append(pp*keff**2/(modes*k)**2)
        poisson.append(float(np.max(abs(pp/(-1.5*rr/(2997.92458**2*a*keff**2))-1))))
        mass.append(float(abs(rho.mean()/.3-1)));clocks.append(float(abs(bg[bg[:,0]==cycle,2][0]/a-1)))
    times=np.array(times);density=np.array(density);momentum=np.array(momentum);phi=np.array(phi);rawphi=np.array(rawphi);tt=np.log(times);center=np.arange(2,7)
    refs={key:np.array([t[key] for t in theory]) for key in theory[0]}
    source3=np.array([2*derivative(tt,phi,i,1) for i in center]);source5=np.array([2*derivative(tt,phi,i,2) for i in center]);source_raw=np.array([2*derivative(tt,rawphi,i,2) for i in center])
    particle_phi=-1.5*.3*density/(2997.92458**2*times[:,None]*(modes*k)[None,:]**2)
    particle_source3=np.array([2*derivative(tt,particle_phi,i,1) for i in center]);particle_source5=np.array([2*derivative(tt,particle_phi,i,2) for i in center])
    density_error=abs(density/refs['delta']-1);momentum_error=abs(momentum/refs['momentum']-1);source_error=abs(source5/refs['source'][center]-1);fd_change=abs((source5-source3)/refs['source'][center])
    primary=slice(0,2);bounds=dict(density=.05 if n==32 else .02,momentum=.05 if n==32 else .02,source=.05,derivative=.01,poisson=1e-5,mass=1e-6,clock=1e-6)
    maxima=dict(density=float(density_error[:,primary].max()),momentum=float(momentum_error[:,primary].max()),source=float(source_error[:,primary].max()),derivative=float(fd_change[:,primary].max()),poisson=max(poisson),mass=max(mass),clock=max(clocks))
    checks={key:maxima[key]<bounds[key] for key in maxima};particle_pass=all(checks[k] for k in ['density','momentum','poisson','mass','clock']);reference_pass=particle_pass and checks['source'] and checks['derivative']
    grid_reference_pass=reference_pass
    particle_source_error=float(abs(particle_source5/refs['source'][center]-1)[:,:2].max());particle_derivative_change=float(abs((particle_source5-particle_source3)/refs['source'][center])[:,:2].max())
    particle_spectral_reference_pass=particle_pass and particle_source_error<.05 and particle_derivative_change<.01
    result=dict(grid_reference_pass=grid_reference_pass,particle_spectral_reference_pass=particle_spectral_reference_pass,particle_source_error=particle_source_error,particle_derivative_change=particle_derivative_change,maxima=maxima,bounds=bounds,checks=checks,particle_pass=particle_pass,reference_pass=reference_pass,primary_modes=[1,2],diagnostic_modes=list(range(3,9)),actual_a=times.tolist(),source_a=times[center].tolist(),scope='Nonlinear single-stream plane; continuum-mapped potential; no generic3D/sky claim')
    np.savez_compressed(root/'plane-reference.npz',a=times,modes=modes,density=density,momentum=momentum,phi=phi,rawphi=rawphi,center=center,source3=source3,source5=source5,source_raw=source_raw,particle_phi=particle_phi,particle_source3=particle_source3,particle_source5=particle_source5,**{'theory_'+key:value for key,value in refs.items()})
    (root/'plane-metrics.json').write_text(json.dumps(result,indent=2))
    fig,axs=plt.subplots(1,3,figsize=(12,3.5),layout='constrained')
    for j in range(2):
        axs[0].plot(times,100*(density[:,j]/refs['delta'][:,j]-1).real,'o-',label=f'm={j+1}')
        axs[1].plot(times,100*(momentum[:,j]/refs['momentum'][:,j]-1).real,'o-')
        axs[2].plot(times[center],100*(source5[:,j]/refs['source'][center,j]-1).real,'o-')
    for ax,title in zip(axs,['Particle density','Synchronized momentum','Potential-difference source']):ax.axhline(0,color='.5',lw=.7);ax.set(title=title,xlabel='Actual scale factor a',ylabel='Signed error / exact theory [%]');ax.grid(alpha=.2)
    axs[0].legend();fig.savefig(root/'plane-reference.png',dpi=160);plt.close(fig);print(json.dumps(result,indent=2));return result
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);p.add_argument('--particles-only',action='store_true');a=p.parse_args();r=analyze(a.root);raise SystemExit(0 if r['particle_pass' if a.particles_only else 'particle_spectral_reference_pass'] else 1)
