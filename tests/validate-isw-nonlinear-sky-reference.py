"""Independent finite-band nonlinear Fourier rays and Bessel harmonics."""
import argparse,importlib.util,json,shutil,time
from pathlib import Path
import numpy as np
from scipy.interpolate import interp1d,CubicSpline
from scipy.special import spherical_jn,sph_harm_y

def load(name,file):
 s=importlib.util.spec_from_file_location(name,Path(__file__).with_name(file));m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
sky=load('sky','validate-isw-sky.py');LMAX=30;L=400.;OBS=np.array([.37,.43,.51])*L

def transform(maps,w,theta,phi,lmax=LMAX):
 maps=np.atleast_2d(maps);nt=int(round(np.sqrt(maps.shape[1]/2)));assert maps.shape[1]==2*nt**2
 fft=np.fft.fft(maps.reshape(len(maps),nt,2*nt),axis=2);th=theta.reshape(nt,2*nt)[:,0];weights=w.reshape(nt,2*nt)[:,0];out=[]
 for ell in range(lmax+1):
  for m in range(-ell,ell+1):out.append(np.sum(fft[:,:,m%(2*nt)]*(weights*np.conj(sph_harm_y(ell,m,th,0)))[None,:],axis=1))
 return np.array(out).T

def clean_map(values,alm,theta,phi):
 out=values.copy()
 for ell in range(2):
  for m in range(-ell,ell+1):out-=np.real(alm[ell*ell+ell+m]*sph_harm_y(ell,m,theta,phi))
 return out

def rms(delta,reference,w):return float(np.sqrt(np.sum(w*delta**2)/np.sum(w*reference**2)))

def project(a,coeff,density,modes,dirs,order,cubic=False):
 tt=np.log(a);nodes,weights=np.polynomial.legendre.leggauss(order);t=np.concatenate([(nodes+1)*(hi-lo)/2+lo for lo,hi in zip(tt[:-1],tt[1:])]);w=np.concatenate([weights*(hi-lo)/2 for lo,hi in zip(tt[:-1],tt[1:])]);chi=np.array([sky.distance(aa) for aa in np.exp(t)]);chistar=sky.distance(a[len(a)//2]);c=(CubicSpline(tt,coeff) if cubic else interp1d(tt,coeff,axis=0))(t)
 maps=np.zeros((2,len(dirs)));alm=np.zeros((2,(LMAX+1)**2),complex)
 for j,q in enumerate(modes):
  kv=2*np.pi*q/L;k=np.linalg.norm(kv);kh=kv/k;phase=kv@OBS;cc=c[:,j]*np.exp(1j*phase);dd=density[j]*np.exp(1j*phase)
  for begin in range(0,len(dirs),2048):
   end=min(begin+2048,len(dirs));mu=dirs[begin:end]@kh;arg=np.outer(k*chi,mu);maps[0,begin:end]+=(w*cc.real)@np.cos(arg)-(w*cc.imag)@np.sin(arg);maps[1,begin:end]+=np.real(dd*np.exp(1j*k*chistar*mu))
  theta=np.arccos(kh[2]);phi=np.arctan2(kh[1],kh[0])%(2*np.pi)
  for ell in range(LMAX+1):
   radial=np.sum(w*cc*spherical_jn(ell,k*chi))/2;radial_density=dd*spherical_jn(ell,k*chistar)/2;fac=4*np.pi*1j**ell*np.array([radial+(-1)**ell*radial.conjugate(),radial_density+(-1)**ell*radial_density.conjugate()])
   for m in range(-ell,ell+1):alm[:,ell*ell+ell+m]+=fac*np.conj(sph_harm_y(ell,m,theta,phi))
 return maps,alm

def spectrum_errors(measured,reference):
 cl=sky.spectra(measured,LMAX);ref=sky.spectra(reference,LMAX);ell=np.arange(LMAX+1);mask=(ell>=2)&(ref[:,0]>=1e-8*ref[2:,0].max());auto=abs(cl[:,0]-ref[:,0])/np.maximum(ref[:,0],1e-300);cross=abs(cl[:,2]-ref[:,2])/np.sqrt(np.maximum(ref[:,0]*ref[:,1],1e-300))
 return dict(auto=float(auto[mask].max()),cross=float(cross[2:].max()),accepted_ell=ell[mask].tolist()),cl,ref

def main(args):
 root=args.root.resolve();source=args.source.resolve();assert json.loads((source/'source-convergence.json').read_text())['passed'];root.mkdir(parents=True,exist_ok=False);shutil.copy2(Path(__file__).parents[1]/'docs/isw-batch-6e-plan.md',root/'frozen-plan.md')
 reference=np.load(source/'3d-n64-t0.0025-r4/3d-reference.npz');native=np.load(source/'fastpm-p64-m128-t0.0025-r1/source-modes.npz');a=reference['a'][reference['center']];coeff=reference['source5'];density=reference['density'][4];modes=reference['modes'];assert np.array_equal(a,native['a'])
 config=dict(source=str(source),a=a.tolist(),modes=modes.tolist(),observer=OBS.tolist(),box=L,lmax=LMAX,window=a[[0,-1]].tolist(),scope='Matched deterministic nonlinear16-mode periodic projection; no cosmological ensemble claim');(root/'config.json').write_text(json.dumps(config,indent=2));np.savez_compressed(root/'input-coefficients.npz',a=a,modes=modes,reference=coeff,density=density,source=native['source'],semilinear=native['semilinear'])
 checks={};metrics={};start=time.monotonic();angular_results={}
 for nt in [128,192]:
  dirs,w,theta,phi=sky.angular(nt);maps,alm=project(a,coeff,density,modes,dirs,64);measured=transform(maps,w,theta,phi);closure=np.linalg.norm(measured[:,4:]-alm[:,4:],axis=1)/np.linalg.norm(alm[:,4:],axis=1);err,cl,refcl=spectrum_errors(measured,alm);checks[f'angular{nt}_harmonic_closure']=float(closure.max())<.001;checks[f'angular{nt}_spectra']=max(err['auto'],err['cross'])<.001
  clean=clean_map(maps[0],alm[0],theta,phi);np.savez_compressed(root/f'reference-a{nt}.npz',maps=maps,clean_map=clean,alm=alm,spectra=refcl,directions=dirs,weights=w,theta=theta,phi=phi,transformed=measured);angular_results[nt]=measured;metrics[f'angular{nt}']=dict(harmonic_closure=closure.tolist(),spectra=err)
  if nt==128:
   coarse,coarsealm=project(a,coeff,density,modes,dirs,32);cc=clean_map(coarse[0],coarsealm[0],theta,phi);quadmap=rms(cc-clean,clean,w);quadharm=float(np.linalg.norm(coarsealm[0,4:]-alm[0,4:])/np.linalg.norm(alm[0,4:]));checks['radial_map']=quadmap<.001;checks['radial_harmonic']=quadharm<.001;metrics['radial']=dict(map=quadmap,harmonic=quadharm)
   cubic,cubicalm=project(a,coeff,density,modes,dirs,64,cubic=True);cubicclean=clean_map(cubic[0],cubicalm[0],theta,phi);sensitivity=rms(cubicclean-clean,clean,w);checks['time_interpolation']=sensitivity<.002;metrics['time_interpolation']=sensitivity
   semi,semialm=project(a,native['semilinear'],density,modes,dirs,64);np.savez_compressed(root/'interpretation-a128.npz',semilinear_maps=semi,semilinear_alm=semialm,cubic_maps=cubic,cubic_alm=cubicalm)
  assert time.monotonic()-start<600,'Reference analysis runtime cap'
 angular,_,_=spectrum_errors(angular_results[128],angular_results[192]);checks['angular_refinement']=max(angular['auto'],angular['cross'])<.001;metrics['angular_refinement']=angular
 # Independent fast-transform control against direct spherical-harmonic summation.
 dirs,w,theta,phi=sky.angular(16);test=np.array([dirs[:,0]**2+dirs[:,1],dirs[:,2]*dirs[:,0]]);direct=sky.transform(test,w,theta,phi,lmax=8);fast=transform(test,w,theta,phi,lmax=8);transform_error=float(abs(direct-fast).max());checks['transform_control']=transform_error<1e-12;metrics['transform_control']=transform_error
 result=dict(passed=all(checks.values()),checks=checks,metrics=metrics,seconds=time.monotonic()-start,scope=config['scope']);(root/'reference-metrics.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2));return result['passed']
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,required=True);p.add_argument('--source',type=Path,required=True);args=p.parse_args();raise SystemExit(0 if main(args) else 1)
