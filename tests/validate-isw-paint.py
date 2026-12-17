"""Independent periodic CIC reference; canonical index alignment across MPI."""
import argparse,io,json
from pathlib import Path
import numpy as np
p=argparse.ArgumentParser();p.add_argument('directory',type=Path);args=p.parse_args()
ids=np.arange(4096);ijk=np.array([ids//256,(ids//16)%16,ids%16]).T
positions=(25*(ijk+.25)+8*np.sin(2*np.pi*ijk/16)+395)%400
mass=1+.25*(ids%3);cell=positions/25;base=np.floor(cell).astype(int);f=cell-base
refs=[]
for c in range(3):
 v=np.zeros((4096,3));
 if c!=2:v[:,0]=100;v[:,1]=-50
 if c==1:v+=np.array([ids%7,ids%5,ids%3-1]).T
 reference=np.zeros((4096,4));fields=np.column_stack([mass,mass[:,None]*v])
 for dx in range(2):
  for dy in range(2):
   for dz in range(2):
    off=np.array([dx,dy,dz]);ind=(base+off)%16;k=ind[:,0]*256+ind[:,1]*16+ind[:,2]
    w=np.prod(np.where(off,f,1-f),axis=1)
    np.add.at(reference,k,fields*w[:,None])
 refs.append(reference/(mass.sum()/4096))
metrics=[];first=None;passed=True
for path in sorted(args.directory.glob('paint-*.csv')):
 lines=[s for s in path.read_text().splitlines(True) if s.startswith('paint,')]
 rows=np.genfromtxt(io.StringIO(''.join(lines)),delimiter=',',names=True,dtype=None,encoding=None)
 measured=np.zeros((3,4096,4))
 for c in range(3):
  rr=rows[rows['case']==c];assert len(rr)==4096 and np.array_equal(np.sort(rr['index']),ids)
  measured[c,rr['index']]=np.column_stack([rr[k] for k in ['density','px','py','pz']])
  ref=refs[c];scale=np.maximum(1,abs(ref).max(axis=0));err=abs(measured[c]-ref).max(axis=0)/scale
  conservation=abs(measured[c,:,0].sum()/4096-1)
  uniform=0 if c==1 else float(abs(measured[c,:,1:] - measured[c,:,0,None]*([100,-50,0] if c==0 else [0,0,0])).max()/max(1,abs(ref[:,1:]).max()))
  ok=bool(np.all(err<=64*np.finfo('f4').eps) and conservation<=32*np.finfo('f4').eps and uniform<=64*np.finfo('f4').eps)
  if c==2:ok=ok and bool(np.all(measured[c,:,1:]==0))
  metrics.append(dict(file=path.name,case=c,scaled_field_errors=err.tolist(),mass_error=float(conservation),uniform_identity_error=uniform,passed=ok));passed &=ok
 if first is None:first=measured.copy()
 cross=float(np.max(abs(measured-first)/np.maximum(1,abs(first).max(axis=1,keepdims=True))))
 passed &= cross<=64*np.finfo('f4').eps
 metrics.append(dict(file=path.name,cross_rank_scaled_error=cross))
 np.savez(path.with_suffix('.npz'),measured=measured,reference=refs)
passed=bool(passed and len(metrics)>0)
(args.directory/'paint-metrics.json').write_text(json.dumps(dict(passed=passed,metrics=metrics),indent=2));print(json.dumps(dict(passed=passed,metrics=metrics)));raise SystemExit(0 if passed else 1)
