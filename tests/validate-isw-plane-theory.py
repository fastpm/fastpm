"""Independent Bessel / Lagrangian-quadrature closure for a nonlinear plane."""
import argparse,importlib.util,json
from pathlib import Path
import numpy as np
from scipy.special import jv,jvp
spec=importlib.util.spec_from_file_location('fixture',Path(__file__).with_name('validate-isw-gevolution.py'));fixture=importlib.util.module_from_spec(spec);spec.loader.exec_module(fixture)

def theory(a,epsilon=.5,modes=np.arange(1,9)):
    d,f=fixture.growth(a);A=epsilon*d;k=2*np.pi/fixture.L;H=100*np.sqrt(.3/a**3+.7)
    delta=2*jv(modes,modes*A);derivative=2*modes*A*f*jvp(modes,modes*A)
    potential=-1.5*.3/(2997.92458**2*a)*(delta/(modes*k)**2)
    source=3*.3/(2997.92458**2*a)*((delta-derivative)/(modes*k)**2)
    momentum=1j*a*H*derivative/(modes*k)
    return dict(delta=delta,derivative=derivative,potential=potential,source=source,momentum=momentum)

def quadrature(a,n,epsilon=.5,modes=np.arange(1,9)):
    d,f=fixture.growth(a);A=epsilon*d;k=2*np.pi/fixture.L;H=100*np.sqrt(.3/a**3+.7)
    q=(np.arange(n)+.5)*2*np.pi/n;x=q-A*np.sin(q);vel=-a*H*f*A*np.sin(q)/k
    phase=np.exp(-1j*np.outer(modes,x));delta=2*phase.mean(axis=1);momentum=2*(phase*vel).mean(axis=1);derivative=-1j*modes*k*momentum/(a*H)
    return dict(delta=delta,derivative=derivative,momentum=momentum,potential=-1.5*.3*delta/(2997.92458**2*a*(modes*k)**2),source=3*.3*(delta-derivative)/(2997.92458**2*a*(modes*k)**2))

def main(root):
    root.mkdir(parents=True,exist_ok=True);rows=[]
    for a in [.4,.65,.7,.76]:
        ref=theory(a);q1=quadrature(a,8192);q2=quadrature(a,16384)
        for key in ref:
            rows.append(dict(a=a,quantity=key,max_relative=float(np.max(abs(q2[key]/ref[key]-1))),quadrature_change=float(np.max(abs((q2[key]-q1[key])/ref[key])))))
    result=dict(rows=rows,bound=1e-8,passed=all(r['max_relative']<1e-8 and r['quadrature_change']<1e-8 for r in rows),scope='m=1..8; exact single-stream plane, epsilon=.5; no shell crossing')
    (root/'theory-closure.json').write_text(json.dumps(result,indent=2));print(json.dumps(dict(passed=result['passed'],max_relative=max(r['max_relative'] for r in rows),max_quadrature_change=max(r['quadrature_change'] for r in rows)),indent=2));return result['passed']
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);a=p.parse_args();raise SystemExit(0 if main(a.root) else 1)
