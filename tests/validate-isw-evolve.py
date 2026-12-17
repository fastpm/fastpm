"""Compare matched observer-enabled/disabled runs by checkpoint and particle ID."""
import argparse,io,json
from pathlib import Path
import numpy as np
p=argparse.ArgumentParser();p.add_argument('directory',type=Path);args=p.parse_args();metrics=[]
for off in sorted(args.directory.glob('evolve-off-*.csv')):
 on=off.with_name(off.name.replace('-off-','-on-'));arrays=[]
 for path in [off,on]:
  lines=[s for s in path.read_text().splitlines(True) if s.startswith('evolve,')]
  arrays.append(np.genfromtxt(io.StringIO(''.join(lines)),delimiter=',',names=True,dtype=None,encoding=None))
 a,b=arrays;assert len(a)==len(b) and len(a)>0
 assert np.array_equal(a[['checkpoint','id']],b[['checkpoint','id']])
 for cp in np.unique(a['checkpoint']):
  aa=a[a['checkpoint']==cp];bb=b[b['checkpoint']==cp]
  assert len(aa)==4096 and np.array_equal(np.sort(aa['id']),np.arange(4096))
  err={k:float(np.max(abs(aa[k]-bb[k]))) for k in ['ax','av','x','y','z','vx','vy','vz']}
  metrics.append(dict(ranks=int(off.stem.split('-')[-1]),checkpoint=int(cp),max_differences=err,passed=all(v==0 for v in err.values())))
passed=bool(metrics) and all(t['passed'] for t in metrics)
(args.directory/'evolve-metrics.json').write_text(json.dumps(dict(passed=passed,metrics=metrics),indent=2))
print(json.dumps(dict(passed=passed,checkpoints=len(metrics),max_difference=max((max(t['max_differences'].values()) for t in metrics),default=None))));raise SystemExit(0 if passed else 1)
