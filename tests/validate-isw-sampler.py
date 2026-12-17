"""Bounded MPI sampler tests with independent analytic references."""
import argparse,io,json,shutil,subprocess,time
from pathlib import Path
import numpy as np
p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);p.add_argument('--mpiexec',required=True);a=p.parse_args();root=a.output.resolve();root.mkdir(parents=True,exist_ok=False);repo=Path(__file__).resolve().parents[1];rows=[];start=time.monotonic()
for n in [16,32,64,128]:
 baseline=None
 for ranks in [1,2,4]:
  d=root/f'n{n}-r{ranks}';d.mkdir();cmd=[a.mpiexec,'-n',str(ranks),str(repo/'tests/testiswray'),str(n)];(d/'command.json').write_text(json.dumps(cmd));t=time.monotonic()
  with (d/'stdout.log').open('w') as stdout,(d/'stderr.log').open('w') as stderr:r=subprocess.run(cmd,stdout=stdout,stderr=stderr,timeout=120)
  r.check_returncode();data=np.genfromtxt(io.StringIO(''.join(line[len('SAMPLE,'):] for line in (d/'stdout.log').read_text().splitlines(True) if line.startswith('SAMPLE,'))),delimiter=',');assert data.shape==(5*257,6)
  for c in range(5):
   x=data[data[:,0]==c];u=x[:,2:5]/400;actual=x[:,5]
   expected=np.full(257,2.) if c==0 else u[:,0]+.5*u[:,1]+.25*u[:,2] if c==1 else np.cos(2*np.pi*(u[:,0] if c==2 else u.sum(axis=1))+.37)
   bound=64*np.finfo(float).eps*2 if c<2 else 16*np.finfo('f4').eps+(0 if c==4 else (1 if c==2 else 3)*(2*np.pi/n)**2/8)
   err=float(abs(actual-expected).max());cross=0 if baseline is None else float(abs(actual-baseline[baseline[:,0]==c,5]).max());ok=err<=bound and cross<=128*np.finfo(float).eps
   rows.append(dict(mesh=n,ranks=ranks,case=c,error=err,bound=float(bound),cross_rank=cross,passed=bool(ok)))
  if baseline is None:baseline=data.copy()
  (d/'metrics.json').write_text(json.dumps(rows[-5:],indent=2));print(n,ranks,'PASS' if all(x['passed'] for x in rows[-5:]) else 'FAIL',flush=True)
  if not all(x['passed'] for x in rows[-5:]):raise RuntimeError('Sampler accuracy failure; preserve evidence')
orders={}
for c in [2,3]:
 r=[x for x in rows if x['ranks']==1 and x['case']==c];order=float(-np.polyfit(np.log([x['mesh'] for x in r]),np.log([x['error'] for x in r]),1)[0]);orders[str(c)]=order
result=dict(passed=all(x['passed'] for x in rows) and all(v>1.7 for v in orders.values()),cases=len(rows),seconds=time.monotonic()-start,convergence_orders=orders,maximum_cross_rank=max(x['cross_rank'] for x in rows),metrics=rows)
(root/'summary.json').write_text(json.dumps(result,indent=2))
for path in ['tests/testiswray.c','tests/validate-isw-sampler.py','libfastpm/isw-ray.c','api/fastpm/isw.h']:
 dest=root/'source'/path;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(repo/path,dest)
print(json.dumps({k:v for k,v in result.items() if k!='metrics'},indent=2));raise SystemExit(0 if result['passed'] else 1)
