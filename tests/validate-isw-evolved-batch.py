"""Enforce the predeclared gate-3c range and refinement bounds on archived runs."""
import argparse,json
from pathlib import Path
import numpy as np
p=argparse.ArgumentParser();p.add_argument('directory',type=Path);a=p.parse_args();root=a.directory
checks=[]
def low(name):
 z=np.load(root/name/'spectra.npz');n=z['source'].shape[0]
 return np.array([z['source'][i%n,j%n,k]*(1 if k==0 else np.sqrt(2)) for i in range(-2,3) for j in range(-2,3) for k in range(3) if 0<i*i+j*j+k*k<=4])
for prefix in ['', 'strong-']:
 for name in ['p32-m64-s160-r1','p32-m128-s160-r1','p64-m64-s160-r1','p32-m64-s160-r2','p32-m64-s160-r4']:
  case=prefix+name;m=json.loads((root/case/'metrics.json').read_text());r=m['fd_comparisons'][-1]
  checks.append(dict(case=case,kind='accuracy',rms=r['relative_rms'],correlation=r['correlation'],temporal=m['temporal_reference_change'],passed=r['relative_rms']<.05 and r['correlation']>.99 and m['temporal_reference_change']<.01))
 pairs=[('source mesh','p32-m64-s160-r1','p32-m128-s160-r1',.05),('particles / force','p32-m64-s160-r1','p64-m64-s160-r1',.05),('MPI 2','p32-m64-s160-r1','p32-m64-s160-r2',1e-4),('MPI 4','p32-m64-s160-r1','p32-m64-s160-r4',1e-4)]
 pairs.append(('solver steps','p32-m64-s160-r1','p32-m64-s320-r1',.05) if prefix else ('solver steps','p32-m64-s80-r1','p32-m64-s160-r1',.05))
 for kind,first,second,bound in pairs:
  x,y=low(prefix+first),low(prefix+second);err=float(np.linalg.norm(x-y)/np.linalg.norm(y));power=float(np.linalg.norm(x)**2/np.linalg.norm(y)**2)
  checks.append(dict(kind=kind,first=prefix+first,second=prefix+second,rms=err,power_ratio=power,passed=err<bound and (abs(power-1)<.05 if bound==.05 else True)))
 # Source versus FD discrepancy must improve when refining the source mesh.
 m=[json.loads((root/(prefix+name)/'metrics.json').read_text())['fd_comparisons'][-1]['relative_rms'] for name in ['p32-m64-s160-r1','p32-m128-s160-r1']]
 checks.append(dict(kind='spatial residual improves',prefix=prefix,values=m,passed=m[1]<m[0]))
result=dict(passed=all(c['passed'] for c in checks),scope='Ordinary PM; specified weak/amplified EH cases at a=0.7; aggregate Fourier norm on 0<k<=0.0314159 h/Mpc only. No all-mode, sky, or external numerical validation.',checks=checks)
(root/'gate-summary.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2));raise SystemExit(0 if result['passed'] else 1)
