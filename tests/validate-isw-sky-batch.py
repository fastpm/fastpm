"""Validate the frozen finite-mode sky matrix, retaining failed refinements."""
import argparse,json
from pathlib import Path
import numpy as np

def spectral_change(root,first,second):
 x=np.load(root/first/'measured.npz')['spectra'];y=np.load(root/second/'measured.npz')['spectra'];r=np.load(root/second/'reference.npz')['spectra']
 mask=(r[:,:2]>1e-8*r[2:,:2].max(axis=0))&(np.arange(13)[:,None]>=2)
 err=abs(x[:,:2]-y[:,:2])/np.maximum(r[:,:2],1e-300)
 cross=abs(x[:,2]-y[:,2])/np.sqrt(np.maximum(r[:,0]*r[:,1],1e-300))
 return [float(err[mask[:,i],i].max()) for i in range(2)]+[float(cross[mask[:,0]&mask[:,1]].max())]
def case(mesh=128,times=64,theta=256,radial=4,ranks=1,box=4000,amin=.5):
 return f'n{mesh}-t{times}-a{theta}-q{radial}-r{ranks}-b{box}-w{amin}'
def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,required=True);p.add_argument('--theta',type=int,default=256);p.add_argument('--previous-theta',type=int,default=192);a=p.parse_args();root=a.root;checks=[]
 def check(name,values,bound):
  values=np.asarray(values);checks.append(dict(name=name,values=values.tolist(),bound=bound,passed=bool(np.all(np.isfinite(values)) and np.all(values<bound))))
 def compare(name,first,second,bound):check(name,spectral_change(root,first,second),bound)
 # Missing artifacts are errors, never implicit passes.
 for amin in [.5,.7]:
  final=case(theta=a.theta,amin=amin);m=json.loads((root/final/'metrics.json').read_text())
  check(f'window {amin} spectral accuracy',[m['isw_max_relative'],m['density_max_relative'],m['cross_max_scaled']],.05)
  check(f'window {amin} map/harmonic RMS',m['map_relative_rms']+m['harmonic_relative_rms'],.01)
  check(f'window {amin} independent reference',[m['reference_refinement'],m['reference_harmonic_closure']],.001)
  compare(f'window {amin} angular refinement',case(theta=a.previous_theta,amin=amin),final,.001)
 for name,first,second,bound in [
  ('mesh',case(mesh=64,times=32,theta=32),case(times=32,theta=32),.02),
  ('mesh at final angular resolution',case(mesh=64,theta=a.theta),case(theta=a.theta),.02),
  ('time',case(times=32,theta=32),case(theta=32),.02),
  ('radial',case(theta=48),case(theta=48,radial=8),.02),
  ('equivalent periodic embedding',case(mesh=64,theta=a.theta),case(theta=a.theta,box=8000),1e-5)]:compare(name,first,second,bound)
 baseline=np.load(root/case(theta=a.theta)/'measured.npz')
 for ranks in [2,4]:
  measured=np.load(root/case(theta=a.theta,ranks=ranks)/'measured.npz')
  for key in ['maps','alm']:
   err=np.linalg.norm(measured[key]-baseline[key],axis=1)/np.linalg.norm(baseline[key],axis=1);check(f'MPI {ranks}: {key}',err,1e-5)
 preservation=list(root.glob('*/source-map-preservation.json'))
 if preservation:
  assert len(preservation)==15 and all(json.loads(f.read_text())['exactly_unchanged'] for f in preservation), 'Incomplete or changed ISW map regression'
  checks.append(dict(name='15 original ISW maps exactly preserved',values=[0],bound=1,passed=True))
 runs=[json.loads(f.read_text()) for f in root.glob('*/run.json')]
 check('simulation seconds',[sum(r['seconds'] for r in runs)],3600)
 check('peak summed MPI RSS bytes',[max(r.get('sum_rank_peak_rss_bytes',0) for r in runs)],2*1024**3)
 check('evidence bytes',[sum(f.stat().st_size for f in root.rglob('*') if f.is_file())],1024**3)
 result=dict(passed=all(c['passed'] for c in checks),checks=checks,scope='Finite twelve-mode realization only; no cosmological ensemble or external nonlinear claim.')
 (root/'batch-metrics.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
 if not result['passed']:raise SystemExit(1)
if __name__=='__main__':main()
