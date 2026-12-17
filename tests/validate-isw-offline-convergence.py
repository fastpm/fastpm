"""Frozen offline MPI, angular, and input-preservation controls."""
import argparse,hashlib,importlib.util,json,sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Examples/isw'))
from bundle import read_map
s=importlib.util.spec_from_file_location('sky',Path(__file__).with_name('validate-isw-sky.py'))
sky=importlib.util.module_from_spec(s);s.loader.exec_module(sky)
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,required=True);a=p.parse_args();checks=[]
def check(name,value,limit):checks.append(dict(name=name,value=float(value),limit=limit,passed=bool(value<limit)))
for window in ['0.5','0.7']:
 root=a.root/f'linear-w{window}';_,fine=read_map(root/'map-r1.csv');_,coarse=read_map(root/'map-a192.csv')
 q=np.load(root/'quadrature.npz');qc=np.load(root/'quadrature-a192.npz')
 # A zero second tracer is sufficient for the ISW angular-refinement test.
 def cl(rows,q):return sky.spectra(sky.transform(np.array([rows[:,3],np.zeros(len(rows))]),q['weights'],q['theta'],q['phi']))[:,0]
 cf,cc=cl(fine,q),cl(coarse,qc);mask=(np.arange(13)>=2)&(cf>1e-8*cf[2:].max())
 check(f'angular192_to256_w{window}',np.max(abs(cc[mask]/cf[mask]-1)),.001)
 if window=='0.5':
  for ranks in [2,4]:
   meta,other=read_map(root/f'map-r{ranks}.csv');assert meta['mpi_ranks']==ranks and np.array_equal(other[:,:3],fine[:,:3])
   check(f'mpi1_to{ranks}',np.sqrt(np.sum(q['weights']*(other[:,3]-fine[:,3])**2)/np.sum(q['weights']*fine[:,3]**2)),1e-5)
 changed=[]
 for line in (root/'SHA256SUMS').read_text().splitlines():
  expected,name=line.split('  ',1)
  if hashlib.sha256((root/name).read_bytes()).hexdigest()!=expected:changed.append(name)
 check(f'changed_original_inputs_w{window}',len(changed),1)
result=dict(passed=all(c['passed'] for c in checks),checks=checks)
(a.root/'convergence-metrics.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2));sys.exit(0 if result['passed'] else 1)
