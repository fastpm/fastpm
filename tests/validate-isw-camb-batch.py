"""Final acceptance of the frozen, finite-band CAMB comparison."""
import argparse,json,importlib
from pathlib import Path
import numpy as np
spectra=importlib.import_module('validate-isw-camb-spectra')
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,required=True);a=p.parse_args();r=a.root;checks=[]
def check(name,values,bound):
 values=np.asarray(values);checks.append(dict(name=name,values=values.tolist(),bound=bound,passed=bool(np.all(np.isfinite(values)) and np.all(values<bound))))
final=r/'k513-t512-b4h4';m=json.loads((final/'metrics.json').read_text());check('Potential and source normalization',[m['potential_max_relative'],m['source_max_relative']],.02);check('Distance approximation',[m['distance_max_relative']],.002);check('Derivative methods',[m['derivative_method_max_relative']],.002);assert m['observer_distance_zero']
checks+=json.loads((final/'spectral-metrics.json').read_text())['checks']
for amin in [.5,.7]:
 for first,second,label in [('k513-t512-b2h1','k513-t512-b2h2','hierarchy 1→2'),('k513-t512-b2h2','k513-t512-b2h4','hierarchy 2→4'),('k513-t512-b2h4','k513-t512-b4h4','accuracy 2→4')]:
  for name in [first,second]:assert json.loads((r/name/'metrics.json').read_text())['normalization_pass']
  x=np.load(r/first/f'spectra-w{amin}.npz')['fine'][:,0];y=np.load(r/second/f'spectra-w{amin}.npz')['fine'][:,0];check(f'{amin}: CAMB {label}',spectra.discrepancy(x,y),.002)
runs=[json.loads(f.read_text()) for f in r.glob('*/run.json')];seconds=sum(x['seconds'] for x in runs)+sum(json.loads(f.read_text())['seconds'] for f in r.glob('*/spectral-metrics.json'));check('Successful compute seconds',[seconds],1800);check('Peak Python/CAMB RSS bytes',[max(x['peak_rss_bytes'] for x in runs)],2*1024**3);check('Evidence bytes',[sum(f.stat().st_size for f in r.rglob('*') if f.is_file())],1024**3)
result=dict(passed=all(x['passed'] for x in checks),checks=checks,scope='Linear, unattenuated late-time potential integral; ell 2..30, k=0.0003..0.05 h/Mpc, a≥0.5 or a≥0.7. No nonlinear, full-CMB or finite-volume ensemble claim.');(r/'batch-metrics.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
if not result['passed']:raise SystemExit(1)
