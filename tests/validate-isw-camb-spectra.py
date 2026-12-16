"""Exact Bessel spectra from saved, normalization-validated CAMB/C tables."""
import argparse,json,time
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import simpson
from scipy.special import spherical_jn

def predict(data,amin,stride_k=1,stride_t=1):
 q=data['q'][::stride_k];t=data['t'][::stride_t];nt=len(t)-1;nodes=np.linspace(np.log(amin),0,nt+1);phi=data['phi'][::stride_k,::stride_t]
 source=2*CubicSpline(t,phi,axis=1)(nodes,1);fp=CubicSpline(t,data['fastpm_source'][::stride_k,::stride_t],axis=1)(nodes);chi=CubicSpline(t,data['chi'][::stride_t])(nodes);fchi=CubicSpline(t,data['fastpm_chi'][::stride_t])(nodes)
 ds=CubicSpline(t,data['density'][::stride_k,::stride_t],axis=1)(np.log(.75));fs=data['delta0'][::stride_k]*CubicSpline(t,data['fastpm_D'][::stride_t])(np.log(.75));cs=CubicSpline(t,data['chi'][::stride_t])(np.log(.75));fcs=CubicSpline(t,data['fastpm_chi'][::stride_t])(np.log(.75));prim=2.1e-9*(q/.05)**(.965-1);result=[];trans=[]
 for ell in range(2,31):
  tt=simpson(source*spherical_jn(ell,q[:,None]*chi),x=nodes,axis=1);ft=simpson(fp*spherical_jn(ell,q[:,None]*fchi),x=nodes,axis=1);dd=ds*spherical_jn(ell,q*cs);fd=fs*spherical_jn(ell,q*fcs)
  result.append([[4*np.pi*simpson(prim*x*y,x=np.log(q)) for x,y in [(tt,tt),(dd,dd),(tt,dd)]],[4*np.pi*simpson(prim*x*y,x=np.log(q)) for x,y in [(ft,ft),(fd,fd),(ft,fd)]]]);trans.append([tt,dd,ft,fd])
 return np.array(result),np.array(trans)
def discrepancy(x,y):
 err=abs(x-y);return [float((err[:,i]/y[:,i]).max()) for i in range(2)]+[float((err[:,2]/np.sqrt(y[:,0]*y[:,1])).max())]
def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--run',type=Path,required=True);a=p.parse_args();root=a.run;m=json.loads((root/'metrics.json').read_text());assert m['normalization_pass'];data=np.load(root/'transfers.npz');checks=[];start=time.monotonic()
 for amin in [.5,.7]:
  fine,trans=predict(data,amin);kcoarse,_=predict(data,amin,stride_k=2);tcoarse,_=predict(data,amin,stride_t=2);np.savez_compressed(root/f'spectra-w{amin}.npz',fine=fine,k_coarse=kcoarse,t_coarse=tcoarse,transfers=trans,ell=np.arange(2,31))
  for label,vals,bound in [('matched spectrum',discrepancy(fine[:,1],fine[:,0]),.05),('k quadrature',discrepancy(kcoarse[:,0],fine[:,0]),.002),('time quadrature',discrepancy(tcoarse[:,0],fine[:,0]),.002)]:checks.append(dict(name=f'{amin}: {label}',values=vals,bound=bound,passed=bool(max(vals)<bound)))
 result=dict(passed=all(c['passed'] for c in checks),checks=checks,seconds=time.monotonic()-start,scope='ell 2..30; 0.0003..0.05 h/Mpc; unattenuated late-time linear potential integral; independent CAMB accuracy comparison still required');(root/'spectral-metrics.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
 if not result['passed']:raise SystemExit(1)
if __name__=='__main__':main()
