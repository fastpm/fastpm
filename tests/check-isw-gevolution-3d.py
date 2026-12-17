"""Independent particle-potential source in a fixed3D Fourier band."""
import argparse,importlib.util,itertools,json,re
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline,interp1d
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def load(name,file):
    s=importlib.util.spec_from_file_location(name,Path(__file__).with_name(file));m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
fixture=load('fixture','validate-isw-gevolution.py');linear=load('linear','check-isw-gevolution.py');plane=load('plane','check-isw-gevolution-plane.py')
MODES=np.array([q for q in itertools.product(range(-2,3),repeat=3) if 0<sum(x*x for x in q)<=4 and next(x for x in q if x)!=0 and next(x for x in q if x)>0]);Q2=np.sum(MODES**2,axis=1)
assert len(MODES)==16

def band_error(value,reference):return np.linalg.norm(value-reference,axis=-1)/np.linalg.norm(reference,axis=-1)
def grid_modes(field,native=False):
    n=field.shape[0];q=MODES[:,::-1] if native else MODES
    return 2*np.fft.fftn(field)[tuple((q%n).T)]/n**3

def analyze(root):
    cfg=json.loads((root/'config.json').read_text());n=cfg['n'];L=cfg['L'];k=2*np.pi/L*MODES;k2=np.sum(k*k,axis=1);keff2=np.sum((2*n*np.sin(np.pi*MODES/n)/L)**2,axis=1)
    bg=np.loadtxt(root/'reference_background.dat');cycles=[int(x) for x in re.findall(r'writing snapshot.*?\(cycle (\d+)\)',(root/'run.log').read_text())];snaps=sorted(root.glob('snap*_cdm'));assert len(snaps)==len(cycles)==9
    times=[];density=[];potential=[];gridphi=[];mass=[];clocks=[];poisson=[];contrasts=[];weakfield=[];speed=[]
    for path,cycle in zip(snaps,cycles):
        a,box,pos,vel,ids=fixture.read_gadget(path);assert len(ids)==n**3 and box==L
        stem=str(path)[:-4];rho=linear.field(stem+'_rhoN.h5');phi=linear.field(stem+'_psiN.h5');weakfield.append(float(abs(phi).max()));speed.append(float(np.linalg.norm(vel,axis=1).max()/299792.458));delta=np.array([2*np.exp(-1j*(pos@kk)).mean() for kk in k]);pp=-1.5*.3*delta/(2997.92458**2*a*k2)
        rr=grid_modes(rho,True);gg=grid_modes(phi,True);expected=-1.5*rr/(2997.92458**2*a*keff2)
        times.append(a);density.append(delta);potential.append(pp);gridphi.append(gg*keff2/k2);mass.append(float(abs(rho.mean()/.3-1)));clocks.append(float(abs(bg[bg[:,0]==cycle,2][0]/a-1)));poisson.append(float(np.linalg.norm(gg-expected)/np.linalg.norm(expected)));contrasts.append([float((rho/.3-1).min()),float((rho/.3-1).max()),float(np.std(rho/.3-1))])
        if len(times)==5:
            fig,ax=plt.subplots(figsize=(5,4),layout='constrained');im=ax.imshow(rho[n//2]/.3-1,origin='lower',extent=(0,L,0,L),cmap='RdBu_r');ax.set(xlabel='x [Mpc/h]',ylabel='y [Mpc/h]',title=f'3D density slice, a={a:.4f}');fig.colorbar(im,ax=ax,label='Density contrast');fig.savefig(root/'density-slice.png',dpi=160);plt.close(fig)
    times=np.array(times);potential=np.array(potential);gridphi=np.array(gridphi);center=np.arange(2,7);tt=np.log(times)
    s3=np.array([2*plane.derivative(tt,potential,i,1) for i in center]);s5=np.array([2*plane.derivative(tt,potential,i,2) for i in center]);sg=np.array([2*plane.derivative(tt,gridphi,i,2) for i in center]);fd=band_error(s3,s5)
    checks=dict(weak_field=max(weakfield)<.01,newtonian_speed=max(speed)<.1,ic=json.loads((root/'ic-roundtrip.json').read_text())['passed'],mass=max(mass)<1e-6,clock=max(clocks)<1e-6,poisson=max(poisson)<1e-5,derivative=float(fd.max())<.01)
    report=dict(passed=all(checks.values()),checks=checks,modes=MODES.tolist(),shells=Q2.tolist(),derivative_band_rms=fd.tolist(),max_abs_potential=max(weakfield),max_speed_over_c=max(speed),max_mass_error=max(mass),max_clock_error=max(clocks),max_poisson_error=max(poisson),density_contrast_min_max_rms=contrasts,actual_a=times.tolist(),source_a=times[center].tolist(),scope='Deterministic3D fixture;16 complex modes0<|q|²≤4; no analytic late-time or sky claim')
    np.savez_compressed(root/'3d-reference.npz',a=times,center=center,modes=MODES,density=density,phi=potential,source3=s3,source5=s5,grid_source5=sg)
    (root/'3d-metrics.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2));return report['passed']

def convergence(root):
    names=['3d-n32-t0.005-r4','3d-n64-t0.005-r4','3d-n64-t0.0025-r4'];data=[np.load(root/n/'3d-reference.npz') for n in names];metrics=[json.loads((root/n/'3d-metrics.json').read_text()) for n in names];checks={n:m['passed'] for n,m in zip(names,metrics)};changes={};interp_changes={};epoch_offsets={}
    for label,coarse,fine,bound in [('spatial',data[0],data[1],.03),('time',data[1],data[2],.01)]:
        tc=np.log(coarse['a'][coarse['center']]);tf=np.log(fine['a'][fine['center']]);target=CubicSpline(tf,fine['source5'])(tc);alternative=interp1d(tf,fine['source5'],axis=0,kind='linear',fill_value='extrapolate')(tc)
        change=band_error(coarse['source5'],target);ic=band_error(alternative,target);changes[label]=change.tolist();interp_changes[label]=ic.tolist();epoch_offsets[label]=float(np.max(abs(tc-tf)));checks[label]=float(change.max())<bound;checks[label+'_interpolation']=float(ic.max())<.002
    runs=[json.loads((root/n/'run.json').read_text()) for n in names];result=dict(passed=all(checks.values()),checks=checks,changes=changes,interpolation_changes=interp_changes,max_ln_a_offsets=epoch_offsets,interpolation='CubicSpline vs piecewise linear in ln(a), slight endpoint extrapolation when needed; <0.2% band RMS',seconds=sum(r['seconds'] for r in runs),peak_descendant_rss_bytes=max(r['peak_descendant_rss_bytes'] for r in runs),scope=metrics[-1]['scope'])
    (root/'reference-convergence.json').write_text(json.dumps(result,indent=2))
    fig,axs=plt.subplots(1,3,figsize=(12,3.5),layout='constrained')
    for ax,label,bound in zip(axs[:2],['spatial','time'],[3,1]):ax.plot(range(5),100*np.array(changes[label]),'o-');ax.axhline(bound,color='brown',ls='--');ax.set(title=label.capitalize()+' refinement',xlabel='Central output index',ylabel='Band RMS change [%]');ax.grid(alpha=.2)
    for name,m in zip(names,metrics):axs[2].plot(range(5),100*np.array(m['derivative_band_rms']),'o-',label=name.replace('3d-',''))
    axs[2].axhline(1,color='brown',ls='--');axs[2].set(title='Three vs five-point derivative',xlabel='Central output index',ylabel='Band RMS change [%]');axs[2].legend(fontsize=7);axs[2].grid(alpha=.2);fig.savefig(root/'reference-convergence.png',dpi=160);plt.close(fig);print(json.dumps(result,indent=2));return result['passed']

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);p.add_argument('--convergence',action='store_true');args=p.parse_args();raise SystemExit(0 if (convergence if args.convergence else analyze)(args.root) else 1)
