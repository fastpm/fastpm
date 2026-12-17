"""Independent analytic and quadrature references for ISW ray segments."""
import argparse,io,json,re,shutil,subprocess,time
from pathlib import Path
import numpy as np
from scipy.integrate import quad
p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);p.add_argument('--mpiexec',required=True);a=p.parse_args();root=a.output.resolve();root.mkdir(parents=True,exist_ok=False);repo=Path(__file__).resolve().parents[1];allrows=[];runs=[];start=time.monotonic();dt=np.log(.8/.5)
def truth(c,dx):
 if c==0:return 0.,0.
 if c==1:return 3*dt,4*dt
 if c==4:return (.8**2-.5**2)/2,.8**2*dt
 if c==6:return dt*(3.375+.2*dx*2/3),5*dt
 phase=np.pi/2 if c==5 else 2*np.pi*399/400+.37;beta=2*np.pi*80/400*dx
 f=lambda u:(1+u if c==3 else 1)*np.cos(phase+beta*(1-u))
 val=dt*quad(f,0,1,epsabs=1e-13,epsrel=1e-13)[0]
 if c!=3:assert abs(val-dt*np.sinc(beta/(2*np.pi))*np.cos(phase+beta/2))<1e-13
 return val,(2 if c==3 else 1)*dt
for n in [16,32,64,128]:
 baseline=None
 for ranks in [1,2,4]:
  d=root/f'n{n}-r{ranks}';d.mkdir();cmd=[a.mpiexec,'-n',str(ranks),str(repo/'tests/testiswraysegment'),str(n)];(d/'command.json').write_text(json.dumps(cmd));t=time.monotonic()
  with (d/'stdout.log').open('w') as stdout,(d/'stderr.log').open('w') as stderr:r=subprocess.run(cmd,stdout=stdout,stderr=stderr,timeout=180)
  run=dict(mesh=n,ranks=ranks,seconds=time.monotonic()-t,returncode=r.returncode);runs.append(run);(root/'runs.json').write_text(json.dumps(runs,indent=2));r.check_returncode()
  rss=re.search(r'sum_rank_peak_rss_bytes=(\d+)',(d/'stderr.log').read_text());assert rss and int(rss[1])<2*1024**3
  run['sum_rank_peak_rss_bytes']=int(rss[1]);text=(d/'stdout.log').read_text();data=np.genfromtxt(io.StringIO(''.join(line[4:] for line in text.splitlines(True) if line.startswith('RAY,'))),delimiter=',');assert data.shape==(224,7),data.shape
  rows=[]
  for idx,(c,nodes,ray,dx,dy,dz,val) in enumerate(data):
   c,nodes,ray=int(c),int(nodes),int(ray);expected,scale=truth(c,dx);err=abs(val-expected);cross=0 if baseline is None else abs(val-baseline[idx,6]);final=n==128 and (c!=4 or nodes==32) and (c!=6 or nodes==129)
   bound=0 if c==0 else 64*np.finfo(float).eps*scale if c==1 else .001*(abs(expected) if abs(expected)>=.25*scale else scale)
   ok=(not final or err<=bound) and cross<=1e-12*max(scale,1e-30) and (c!=0 or val==0)
   rows.append(dict(mesh=n,ranks=ranks,case=c,nodes=nodes,ray=ray,expected=float(expected),measured=float(val),scale=float(scale),error=float(err),scaled_error=float(err/scale) if scale else 0.,bound=float(bound),final_acceptance=final,cross_rank=float(cross),passed=bool(ok)))
  if baseline is None:baseline=data.copy()
  distances=np.genfromtxt(io.StringIO(''.join(line[5:] for line in text.splitlines(True) if line.startswith('DIST,'))),delimiter=',')
  derr=max(abs(chi-2997.92458*quad(lambda aa:1/(aa*aa*np.sqrt(.3/aa**3+.7)),aa,1,epsabs=1e-12,epsrel=1e-12)[0]) for aa,chi in distances)
  assert derr<1e-7,derr
  (d/'metrics.json').write_text(json.dumps(dict(passed=all(x['passed'] for x in rows),distance_max_error=derr,metrics=rows),indent=2));allrows+=rows;print(n,ranks,'PASS' if all(x['passed'] for x in rows) else 'FAIL',flush=True)
  if not all(x['passed'] for x in rows):raise RuntimeError('Ray criterion failed; evidence retained')
orders={}
for kind,c,variable in [('radial',6,'nodes'),('source_time',4,'nodes'),('spatial',2,'mesh')]:
 selected=[r for r in allrows if r['case']==c and r['ranks']==1 and (r['mesh']==128 or variable=='mesh') and r['ray']==0]
 xx=np.array([r[variable]-(1 if kind=='radial' else 0) for r in selected]);yy=np.array([r['error'] for r in selected]);orders[kind]=float(-np.polyfit(np.log(xx),np.log(yy),1)[0])
result=dict(passed=all(x['passed'] for x in allrows) and all(v>1.7 for v in orders.values()),rays=len(allrows),convergence_orders=orders,max_final_scaled_error=max(x['scaled_error'] for x in allrows if x['final_acceptance']),max_cross_rank=max(x['cross_rank'] for x in allrows),seconds=time.monotonic()-start,peak_sum_rank_rss_bytes=max(r['sum_rank_peak_rss_bytes'] for r in runs),scope='Analytic source/ray controls only; no cosmological sky spectrum or external simulation comparison')
(root/'summary.json').write_text(json.dumps(result,indent=2));(root/'metrics.json').write_text(json.dumps(allrows,indent=2));(root/'runs.json').write_text(json.dumps(runs,indent=2))
for path in ['tests/testiswraysegment.c','tests/validate-isw-rays.py','libfastpm/isw-ray.c','api/fastpm/isw.h']:
 dest=root/'source'/path;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(repo/path,dest)
print(json.dumps(result,indent=2));raise SystemExit(0 if result['passed'] else 1)
