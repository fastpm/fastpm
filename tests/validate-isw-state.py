"""Independent ordinary-PM zero-force drift and velocity-unit checks."""
import argparse, io, json
from pathlib import Path
import numpy as np
from scipy.integrate import quad
p=argparse.ArgumentParser();p.add_argument('csv',type=Path);args=p.parse_args()
lines=[s for s in args.csv.read_text().splitlines(True) if s.startswith(('case,','unit,','drift,'))]
r=np.genfromtxt(io.StringIO(''.join(lines)),delimiter=',',names=True,dtype=None,encoding=None)
metrics=[]
for row in r:
 a=float(row['a']);x0=np.fmod([399.9,400.03,400.16],400)
 integral=quad(lambda t:1/(t**3*np.sqrt(.3/t**3+.7)),.1,a,epsabs=1e-12,epsrel=1e-12)[0] if row['case']=='drift' else 0
 expected=(x0+np.array([1,-2,0])*integral)%400
 got=np.array([row['x0'],row['x1'],row['x2']]);e=float(np.max(np.abs((got-expected+200)%400-200))/400)
 vref=np.array([1,-2,0])*100/a;vgot=np.array([row['v0'],row['v1'],row['v2']]);ev=float(np.max(abs(vgot-vref))/max(1,np.max(abs(vref))))
 ok=bool(e<=1e-8 and ev<=8*np.finfo('f4').eps and row['ax']==a and row['av']==a and row['unchanged']==1)
 metrics.append(dict(case=str(row['case']),a=a,position_error_over_box=e,velocity_scaled_error=ev,passed=ok))
passed=len(metrics)==6 and all(t['passed'] for t in metrics)
args.csv.with_suffix('.json').write_text(json.dumps(dict(passed=passed,rows=metrics),indent=2))
print(json.dumps(dict(passed=passed,max_position_error=max(t['position_error_over_box'] for t in metrics),max_velocity_error=max(t['velocity_scaled_error'] for t in metrics))))
raise SystemExit(0 if passed else 1)
