"""Signed plane-mode and lattice-Poisson checks for the optional reference code."""
import argparse,importlib.util,json,re
from pathlib import Path
import numpy as np
import h5py
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
spec=importlib.util.spec_from_file_location('fixture',Path(__file__).with_name('validate-isw-gevolution.py'));fixture=importlib.util.module_from_spec(spec);spec.loader.exec_module(fixture)

def field(path):
    with h5py.File(path) as f:
        datasets=[]
        f.visititems(lambda name,obj:datasets.append(name) if isinstance(obj,h5py.Dataset) else None)
        assert len(datasets)==1,datasets
        return np.asarray(f[datasets[0]]).squeeze()

def synchronized_velocity(pos,vel,phi,dtau):
    # Newtonian q=a v/c: advance the native half-step q to the position epoch.
    # The force is the derivative of the trilinear potential (GRADIENT_ORDER=1).
    n=phi.shape[0];coords=(pos/fixture.L*n)%n;lo=np.floor(coords).astype(int);w=coords-lo
    out=vel.copy()
    for axis in range(3):
        grad=np.zeros(len(pos));other=[j for j in range(3) if j!=axis]
        for b in (0,1):
            for c in (0,1):
                ind=lo.copy();weight=np.ones(len(pos))
                for j,bit in zip(other,(b,c)):
                    ind[:,j]=(ind[:,j]+bit)%n;weight*=w[:,j] if bit else 1-w[:,j]
                high=ind.copy();high[:,axis]=(high[:,axis]+1)%n
                grad+=weight*(phi[high[:,2],high[:,1],high[:,0]]-phi[ind[:,2],ind[:,1],ind[:,0]])*n
        out[:,axis]-=299792.458*.5*dtau*grad
    return out

def analyze(root):
    cfg=json.loads((root/'config.json').read_text());n=cfg['n'];L=cfg['L'];k=2*np.pi/L
    background=np.loadtxt(root/'reference_background.dat');cycles=[int(x) for x in re.findall(r'writing snapshot.*?\(cycle (\d+)\)',(root/'run.log').read_text())]
    snaps=sorted(root.glob('snap*_cdm'))
    assert len(snaps)==len(cycles)==4,(snaps,cycles)
    rows=[]
    for path,cycle in zip(snaps,cycles):
        a,box,pos,vel,ids=fixture.read_gadget(path);assert box==L and len(ids)==n**3
        d,f=fixture.growth(a);dd=fixture.EPS*d;vamp=a*100*np.sqrt(.3/a**3+.7)*f*dd/k
        phase=np.exp(-1j*k*pos[:,0]);density=2*np.mean(phase);raw_velocity=2*np.mean(vel[:,0]*phase)
        prefix=str(path)[:-4];rho=field(prefix+'_rhoN.h5');phi=field(prefix+'_psiN.h5');forcephi=field(prefix+'_phi.h5')
        assert rho.shape==phi.shape==(n,n,n)
        previous_a=background[background[:,0]==cycle-1,2][0]
        dtau=min(48/n,cfg['step']/(previous_a*np.sqrt(.3/previous_a**3+.7)*L/2997.92458))
        vel=synchronized_velocity(pos,vel,forcephi,dtau);velocity=2*np.mean(vel[:,0]*phase)
        rr=np.fft.fftn(rho)/n**3;pp=np.fft.fftn(phi)/n**3
        # LATfield2 HDF5 reverses lattice dimensions: x is the last file axis.
        rhomode=2*rr[0,0,1];phimode=2*pp[0,0,1];keff=2*n*np.sin(np.pi/n)/L
        lattice=-1.5/(2997.92458**2*a)*rhomode/keff**2
        continuum=-1.5*.3*dd/(2997.92458**2*a*k**2)
        total=np.sum(abs(pp)**2)-abs(pp[0,0,0])**2;longitudinal=np.sum(abs(pp[0,0,:])**2)-abs(pp[0,0,0])**2
        bg=background[background[:,0]==cycle,2];assert len(bg)==1
        rows.append(dict(a=a,cycle=cycle,previous_dtau=float(dtau),raw_velocity_error=float(abs(raw_velocity/(1j*vamp)-1)),density_real=float(density.real),density_imag=float(density.imag),density_expected=float(dd),velocity_real=float(velocity.real),velocity_imag=float(velocity.imag),velocity_expected_imag=float(vamp),potential_real=float(phimode.real),potential_imag=float(phimode.imag),potential_expected=float(continuum),density_error=float(abs(density/dd-1)),velocity_error=float(abs(velocity/(1j*vamp)-1)),potential_error=float(abs(phimode/continuum-1)),poisson_error=float(abs(phimode/lattice-1)),mass_error=float(abs(rho.mean()/.3-1)),time_error=float(abs(bg[0]/a-1)),transverse_velocity_ratio=float(np.max(abs(vel[:,1:]))/vamp),transverse_potential_power_ratio=float(max(0,total-longitudinal)/total),force_potential_relative=float(np.max(abs(forcephi-phi))/np.max(abs(phi)))))
    tolerance=.03 if n==32 else .01
    bounds=dict(density_error=tolerance,velocity_error=tolerance,potential_error=tolerance,poisson_error=1e-5,mass_error=1e-6,time_error=1e-6,transverse_velocity_ratio=1e-6,transverse_potential_power_ratio=1e-6)
    maxima={key:max(row[key] for row in rows) for key in bounds};checks={key:maxima[key]<bound for key,bound in bounds.items()}
    result=dict(rows=rows,maxima=maxima,bounds=bounds,checks=checks,passed=all(checks.values()))
    (root/'linear-metrics.json').write_text(json.dumps(result,indent=2))
    fig,axs=plt.subplots(1,3,figsize=(12,3.5),layout='constrained');aa=np.array([r['a'] for r in rows])
    for ax,key,label in zip(axs,['density','velocity','potential'],['Density mode','Velocity mode','Potential / c²']):
        obs=[r[key+('_imag' if key=='velocity' else '_real')] for r in rows];theory=[r[key+('_expected_imag' if key=='velocity' else '_expected')] for r in rows]
        ax.plot(aa,obs,'o-',label='gevolution');ax.plot(aa,theory,'--',label='Growing-mode theory');ax.set(xlabel='Actual scale factor a',title=label);ax.ticklabel_format(axis='y',style='sci',scilimits=(0,0));ax.grid(alpha=.2)
    axs[0].legend(fontsize=8);fig.savefig(root/'linear-control.png',dpi=160);plt.close(fig)
    print(json.dumps(dict(maxima=maxima,checks=checks,passed=result['passed']),indent=2));return result
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);args=p.parse_args();result=analyze(args.root);raise SystemExit(0 if result['passed'] else 1)
