"""Finite-mode sky vs independent growth, distance and exact Bessel harmonics.
A single run records diagnostic acceptance; cross-run convergence is separate.
"""
import argparse,json,subprocess,time,shutil,re
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp,quad
from scipy.special import spherical_jn,sph_harm_y
MODES=np.array([(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,0,1),(0,1,1),(1,1,1),(2,0,0),(0,2,0),(0,0,2),(2,1,0),(1,-1,2)])
COEFF=np.random.default_rng(20261217).normal(scale=.01,size=(12,2));RH=2997.92458;OBS=np.array([.37,.43,.51])*4000

def angular(n):
 mu,w=np.polynomial.legendre.leggauss(n);phi=np.arange(2*n)*np.pi/n;theta=np.arccos(mu)
 th,ph=np.meshgrid(theta,phi,indexing='ij');ww=np.repeat(w,2*n)*np.pi/n
 direction=np.stack([np.sin(th)*np.cos(ph),np.sin(th)*np.sin(ph),np.cos(th)],axis=-1).reshape(-1,3)
 return direction,ww,th.ravel(),ph.ravel()
def growth():
 def rhs(t,y):
  om=.3/(.3+.7*np.exp(3*t));return [y[1],1.5*om*y[0]-(2-1.5*om)*y[1]]
 initial=1e-5;s=solve_ivp(rhs,(np.log(initial),0),[initial,initial],method='DOP853',rtol=2e-12,atol=2e-14,dense_output=True);assert s.success
 return lambda t:s.sol(t)/s.y[0,-1]
def distance(a):return RH*quad(lambda aa:1/(aa*aa*np.sqrt(.3/aa**3+.7)),a,1,epsabs=1e-12,epsrel=1e-12)[0]
def reference(amin,nt,dirs,lmax=12):
 g=growth();xx,ww=np.polynomial.legendre.leggauss(nt);t=(xx+1)*(-np.log(amin))/2+np.log(amin);w=ww*(-np.log(amin))/2;aa=np.exp(t);chi=np.array([distance(a) for a in aa]);D,Dx=g(t);Dstar=g(np.log(.75))[0];chistar=distance(.75)
 alm=np.zeros((2,(lmax+1)**2),complex);maps=np.zeros((2,len(dirs)))
 for m,(A,B) in zip(MODES,COEFF):
  kv=2*np.pi*m/4000;k=np.linalg.norm(kv);kh=kv/k;phase=kv@OBS;kernel=3*.3*(D-Dx)/(aa*RH**2*k*k)
  if len(dirs):
   for begin in range(0,len(dirs),4096):
    end=min(begin+4096,len(dirs));mu=dirs[begin:end]@kh;arg=phase+np.outer(k*chi,mu);maps[0,begin:end]+=np.sum((w*kernel)[:,None]*(A*np.cos(arg)+B*np.sin(arg)),axis=0);arg=phase+k*chistar*mu;maps[1,begin:end]+=Dstar*(A*np.cos(arg)+B*np.sin(arg))
  theta=np.arccos(kh[2]);phi=np.arctan2(kh[1],kh[0])%(2*np.pi);cp=(A-1j*B)/2*np.exp(1j*phase)
  for ell in range(lmax+1):
   radial=np.sum(w*kernel*spherical_jn(ell,k*chi));dens=Dstar*spherical_jn(ell,k*chistar);factor=4*np.pi*1j**ell*(cp+(-1)**ell*cp.conjugate())
   for mm in range(-ell,ell+1):alm[:,ell*ell+ell+mm]+=factor*np.conj(sph_harm_y(ell,mm,theta,phi))*np.array([radial,dens])
 return alm,maps

def spectra(alm,lmax=12):
 rows=[]
 for ell in range(lmax+1):
  x,y=alm[:,ell*ell:(ell+1)**2];rows.append([np.vdot(x,x).real/(2*ell+1),np.vdot(y,y).real/(2*ell+1),np.vdot(y,x).real/(2*ell+1)])
 return np.array(rows)
def transform(maps,w,theta,phi,lmax=12):
 return np.array([[(maps[f]*w*np.conj(sph_harm_y(ell,mm,theta,phi))).sum() for ell in range(lmax+1) for mm in range(-ell,ell+1)] for f in range(2)])
def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);p.add_argument('--mpiexec',required=True);p.add_argument('--mesh',type=int,default=32);p.add_argument('--times',type=int,default=16);p.add_argument('--theta',type=int,default=16);p.add_argument('--radial',type=int,default=4);p.add_argument('--ranks',type=int,default=1);p.add_argument('--box',type=int,choices=[4000,8000],default=4000);p.add_argument('--amin',type=float,choices=[.5,.7],default=.5);a=p.parse_args()
 if a.mesh not in [32,64,128] or a.times not in [16,32,64,128] or a.theta not in [16,32,48,64,96,128,192,256] or a.radial not in [4,8] or a.ranks not in [1,2,4]:p.error('Outside frozen diagnostic dimensions')
 root=a.output.resolve();root.mkdir(parents=True,exist_ok=False);repo=Path(__file__).resolve().parents[1];dirs,w,theta,phi=angular(a.theta)
 config=vars(a);config.update(modes=(MODES*(a.box//4000)).tolist(),coefficients=COEFF.tolist(),observer=OBS.tolist());(root/'config.json').write_text(json.dumps(config,default=str,indent=2))
 fixture=f'{len(MODES)} {len(dirs)} {a.box} '+ ' '.join(map(str,OBS))+f' {a.amin}\n';fixture+=''.join(' '.join(map(str,[*m,*c]))+'\n' for m,c in zip(MODES*(a.box//4000),COEFF));fixture+=''.join(' '.join(format(x,'.17g') for x in [*d,weight])+'\n' for d,weight in zip(dirs,w));(root/'fixture.txt').write_text(fixture)
 # Freeze independent reference before running the C code.
 ref,refmap=reference(a.amin,256,dirs);ref_coarse,_=reference(a.amin,128,np.empty((0,3)));refcl=spectra(ref);coarsecl=spectra(ref_coarse);ells=np.arange(13);masks=(refcl[:,:2]>1e-8*refcl[2:,:2].max(axis=0))&(ells[:,None]>=2)
 referr=float(np.max(abs((coarsecl-refcl)[:,:2][masks])/refcl[:,:2][masks]));assert referr<.001,'Reference quadrature not converged'
 closure=float(np.max(np.linalg.norm(transform(refmap,w,theta,phi)[:,4:]-ref[:,4:],axis=1)/np.linalg.norm(ref[:,4:],axis=1)));assert closure<.001,'Plane-wave / harmonic reference closure failed'
 np.savez_compressed(root/'reference.npz',alm=ref,maps=refmap,spectra=refcl,directions=dirs,weights=w,theta=theta,phi=phi)
 cmd=[a.mpiexec,'-n',str(a.ranks),str(repo/'tests/testiswsky'),str(a.mesh),str(a.times),str(a.radial),str(root/'fixture.txt'),str(root/'maps.bin')];(root/'command.json').write_text(json.dumps(cmd));t=time.monotonic()
 with (root/'stdout.log').open('w') as stdout,(root/'stderr.log').open('w') as stderr:r=subprocess.run(cmd,stdout=stdout,stderr=stderr,timeout=600)
 run=dict(seconds=time.monotonic()-t,returncode=r.returncode);(root/'run.json').write_text(json.dumps(run,indent=2));r.check_returncode();rss=re.search(r'sum_rank_peak_rss_bytes=(\d+)',(root/'stderr.log').read_text());assert rss and int(rss[1])<2*1024**3;run['sum_rank_peak_rss_bytes']=int(rss[1]);(root/'run.json').write_text(json.dumps(run,indent=2))
 maps=np.fromfile(root/'maps.bin',dtype='f8').reshape(2,len(dirs));alm=transform(maps,w,theta,phi);cl=spectra(alm);autoerr=abs(cl[:,:2]-refcl[:,:2])/np.maximum(refcl[:,:2],1e-300);cross=abs(cl[:,2]-refcl[:,2])/np.sqrt(np.maximum(refcl[:,0]*refcl[:,1],1e-300));sel=masks[:,0]&masks[:,1]
 maperr=np.sqrt(np.sum(w*(maps-refmap)**2,axis=1)/np.sum(w*refmap**2,axis=1));almerr=np.linalg.norm(alm[:,4:]-ref[:,4:],axis=1)/np.linalg.norm(ref[:,4:],axis=1)
 result=dict(local_accuracy_pass=bool(np.all(autoerr[masks]<.05) and np.all(cross[sel]<.05) and np.all(maperr<.01) and np.all(almerr<.01)),isw_max_relative=float(autoerr[masks[:,0],0].max()),density_max_relative=float(autoerr[masks[:,1],1].max()),cross_max_scaled=float(cross[sel].max()),map_relative_rms=maperr.tolist(),harmonic_relative_rms=almerr.tolist(),reference_refinement=referr,reference_harmonic_closure=closure,certified_ell_isw=ells[masks[:,0]].tolist(),certified_ell_density=ells[masks[:,1]].tolist(),scope='Finite diagnostic modes and matched window only; cross-run convergence and cosmological external reference still required')
 (root/'metrics.json').write_text(json.dumps(result,indent=2));np.savez_compressed(root/'measured.npz',maps=maps,alm=alm,spectra=cl)
 for name in ['tests/testiswsky.c','tests/validate-isw-sky.py','libfastpm/isw-ray.c','libfastpm/isw.c','api/fastpm/isw.h']:
  dest=root/'source'/name;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(repo/name,dest)
 print(json.dumps(result,indent=2))
if __name__=='__main__':main()
