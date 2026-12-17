"""Matched late-time FastPM/CAMB transfer control; not total CMB TT."""
import argparse,json,time,subprocess,shutil,sys,resource,platform
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import simpson
from scipy.special import spherical_jn
import camb

def parameters(boost,hierarchy):
 p=camb.CAMBparams();p.set_cosmology(H0=70,ombh2=.0245,omch2=.1225,omk=0,mnu=0,nnu=3.044,tau=.054,TCMB=2.7255)
 p.InitPower.set_params(As=2.1e-9,ns=.965,pivot_scalar=.05);p.set_accuracy(AccuracyBoost=boost,lAccuracyBoost=hierarchy,lSampleBoost=boost);p.NonLinear=camb.model.NonLinear_none;p.WantCls=False;p.WantTransfer=True;p.set_matter_power(redshifts=[0],kmax=.1)
 return p

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);p.add_argument('--mpiexec',required=True);p.add_argument('--nk',type=int,choices=[129,257,513,1025],default=129);p.add_argument('--nt',type=int,choices=[256,512,1024],default=256);p.add_argument('--boost',type=int,choices=[2,4],default=2);p.add_argument('--source-only',action='store_true');p.add_argument('--hierarchy',type=int,choices=[1,2,4,8],default=4);a=p.parse_args();root=a.output.resolve();root.mkdir(parents=True,exist_ok=False);repo=Path(__file__).resolve().parents[1]
 config=dict(nk=a.nk,nt=a.nt,boost=a.boost,hierarchy=a.hierarchy,camb_version=camb.__version__,h=.7,omega_m=.3,omega_b=.05,mnu=0,nnu=3.044,Tcmb=2.7255,As=2.1e-9,ns=.965,pivot_mpc_inverse=.05,k_h_min=.0003,k_h_max=.05,amin=.5,observable='Unattenuated late-time gravitational integral, dimensionless DeltaT/T; band-limited linear transfer prediction')
 (root/'config.json').write_text(json.dumps(config,indent=2));cmd=[a.mpiexec,'-n','1',str(repo/'tests/testiswtransfer'),str(a.nt)];(root/'command.json').write_text(json.dumps(cmd));start=time.monotonic()
 with (root/'fastpm.csv').open('w') as stdout,(root/'fastpm.stderr').open('w') as stderr:subprocess.run(cmd,stdout=stdout,stderr=stderr,check=True,timeout=120)
 table=np.genfromtxt(root/'fastpm.csv',delimiter=',',names=True);aa=table['a'];t=np.log(aa);kh=np.geomspace(.0003,.05,a.nk);q=kh*.7;pars=parameters(a.boost,a.hierarchy);(root/'camb-params.txt').write_text(str(pars));background=camb.get_background(pars)
 evolved=background.get_redshift_evolution(q,1/aa-1,vars=['Weyl','delta_tot'],lAccuracyBoost=a.hierarchy)
 phi=evolved[:,:,0]/q[:,None]**2;delta=evolved[:,:,1];delta0=delta[:,-1];source=2*CubicSpline(t,phi,axis=1)(t,1)
 fp_phi=delta0[:,None]*table['potential_coefficient'][None,:]/kh[:,None]**2;fp_source=delta0[:,None]*table['source_coefficient'][None,:]/kh[:,None]**2
 chi=background.comoving_radial_distance(1/aa-1);fp_chi=table['chi_mpc_h']/.7;fd=2*(phi[:,2:]-phi[:,:-2])/(t[2:]-t[:-2])[None,:]
 metrics=dict(potential_max_relative=float(np.max(abs(fp_phi/phi-1))),source_max_relative=float(np.max(abs(fp_source/source-1))),source_max_absolute=float(np.max(abs(fp_source-source))),distance_max_relative=float(np.max(abs(fp_chi[:-1]/chi[:-1]-1))),observer_distance_zero=bool(chi[-1]==0 and fp_chi[-1]==0),derivative_method_max_relative=float(np.max(abs(fd/source[:,1:-1]-1))))
 metrics['normalization_pass']=bool(metrics['potential_max_relative']<.02 and metrics['source_max_relative']<.02 and metrics['distance_max_relative']<.002 and metrics['observer_distance_zero'] and metrics['derivative_method_max_relative']<.002)
 np.savez_compressed(root/'transfers.npz',a=aa,t=t,kh=kh,q=q,phi=phi,source=source,density=delta,delta0=delta0,fastpm_phi=fp_phi,fastpm_source=fp_source,fastpm_D=table['D'],chi=chi,fastpm_chi=fp_chi)
 (root/'metrics.json').write_text(json.dumps(metrics,indent=2));run=dict(seconds=time.monotonic()-start,peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*(1 if platform.system()=='Darwin' else 1024));(root/'run.json').write_text(json.dumps(run,indent=2));assert run['peak_rss_bytes']<2*1024**3 and run['seconds']<1800
 for name in ['tests/testiswtransfer.c','tests/validate-isw-camb.py','libfastpm/isw.c','libfastpm/cosmology.c']:
  dest=root/'source'/name;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(repo/name,dest)
 shutil.copy2(Path(camb.__file__).parent/'results.py',root/'source/camb-results.py');print(json.dumps(metrics,indent=2),flush=True)
 if not metrics['normalization_pass']:raise SystemExit(1)
if __name__=='__main__':main()
