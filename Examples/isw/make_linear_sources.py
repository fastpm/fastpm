"""Generate a deterministic analytic source bundle; not an N-body simulation."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from bundle import write_array,write_manifest,sha256_manifest
MODES=np.array([(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,0,1),(0,1,1),(1,1,1),(2,0,0),(0,2,0),(0,0,2),(2,1,0),(1,-1,2)])
COEFF=np.random.default_rng(20261217).normal(scale=.01,size=(12,2))
def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);p.add_argument('--mesh',type=int,choices=[16,32,64,128],default=64);p.add_argument('--times',type=int,choices=[16,32,64,128],default=64);p.add_argument('--theta',type=int,choices=[16,32,48,64,128,192,256],default=256);p.add_argument('--amin',type=float,choices=[.5,.7],default=.5);a=p.parse_args();root=a.output.resolve();root.mkdir(parents=True,exist_ok=False);box=4000.;n=a.mesh
 grid=np.arange(n)*2*np.pi/n;base=np.zeros((n,n,n))
 for mode,(cosine,sine) in zip(MODES,COEFF):
  phase=mode[0]*grid[:,None,None]+mode[1]*grid[None,:,None]+mode[2]*grid[None,None,:];k2=np.sum(mode**2)*(2*np.pi/box)**2;base+=(cosine*np.cos(phase)+sine*np.sin(phase))/k2
 def rhs(t,y):
  om=.3/(.3+.7*np.exp(3*t));return [y[1],1.5*om*y[0]-(2-1.5*om)*y[1]]
 initial=1e-5;growth=solve_ivp(rhs,(np.log(initial),0),[initial,initial],method='DOP853',rtol=2e-12,atol=2e-14,dense_output=True);assert growth.success
 times=np.exp(np.linspace(np.log(a.amin),0,a.times+1));D,Dx=growth.sol(np.log(times))/growth.y[0,-1];sources=[]
 for i,scale in enumerate(times):
  name=f'source-{i:03}.bin';field=base*(3*.3*(D[i]-Dx[i])/(scale*2997.92458**2));checksum=write_array(root/name,field);sources.append((float(scale),name,checksum))
 mu,w=np.polynomial.legendre.leggauss(a.theta);phi=np.arange(2*a.theta)*np.pi/a.theta;th,ph=np.meshgrid(np.arccos(mu),phi,indexing='ij');directions=np.stack([np.sin(th)*np.cos(ph),np.sin(th)*np.sin(ph),np.cos(th)],axis=-1).reshape(-1,3);weights=np.repeat(w,2*a.theta)*np.pi/a.theta
 write_manifest(root,n,box,np.array([.37,.43,.51])*box,directions,sources)
 np.savez_compressed(root/'quadrature.npz',weights=weights,theta=th.ravel(),phi=ph.ravel())
 (root/'example.json').write_text(json.dumps(dict(mesh=n,time_intervals=a.times,theta=a.theta,amin=a.amin,modes=MODES.tolist(),coefficients=COEFF.tolist(),seed=20261217,source='analytic plane waves; independent ODE growth; no FastPM source helper',scope='Diagnostic realization; no cosmological ensemble or nonlinear claim'),indent=2));sha256_manifest(root);print(root/'manifest.txt')
if __name__=='__main__':main()
