"""Frozen three-dimensional external fixture; see docs/isw-batch-6d-plan.md."""
import argparse,importlib.util,json,shutil,hashlib
from pathlib import Path
import numpy as np
spec=importlib.util.spec_from_file_location('fixture',Path(__file__).with_name('validate-isw-gevolution.py'));fixture=importlib.util.module_from_spec(spec);spec.loader.exec_module(fixture)
MODES=np.array([[1,0,0],[0,1,0],[0,0,1],[1,1,1]])
AMPLITUDES=np.array([.6,.5,.4,.3]);PHASES=np.array([.2,.7,1.1,1.7])

def prepare(out,n,step):
    a=.2;d,f=fixture.growth(a);L=fixture.L
    fixture.prepare(out,n,step,epsilon=0,initial_a=a,requested_a=.7*np.exp(.02*np.arange(-4,5)))
    q=np.stack(np.meshgrid(*([(np.arange(n)+.5)*L/n]*3),indexing='ij'),axis=-1).reshape(-1,3)
    k=2*np.pi/L*MODES;disp=-d*np.einsum('pm,m,mi->pi',np.sin(q@k.T+PHASES),AMPLITUDES,k/np.sum(k*k,axis=1)[:,None])
    x=(q+disp)%L;v=a*100*np.sqrt(.3/a**3+.7)*f*disp
    with (out/'ic.dat').open('rb') as inp:inp.read(4);header=inp.read(256)
    with (out/'ic.dat').open('wb') as file:
        for data in [header,(x*1000).astype('<f4').tobytes(),(v/np.sqrt(a)).astype('<f4').tobytes(),np.arange(1,n**3+1,dtype='<u8').tobytes()]:fixture.block(file,data)
    aa,box,xx,vv,ids=fixture.read_gadget(out/'ic.dat')
    checks=dict(a=aa==a,box=box==L,count=len(ids)==n**3,ids=bool(np.array_equal(ids,np.arange(1,n**3+1))),position_error=float(abs(xx-x).max()),velocity_error=float(abs(vv-v).max()),jacobian_lower_bound=float(1-d*np.sum(abs(AMPLITUDES))),velocity_rms_components=np.sqrt(np.mean(v*v,axis=0)).tolist(),finite=bool(np.isfinite(x).all() and np.isfinite(v).all()),ic_sha256=hashlib.sha256((out/'ic.dat').read_bytes()).hexdigest())
    checks['passed']=all(checks[z] for z in ['a','box','count','ids','finite']) and checks['position_error']<2e-5 and checks['velocity_error']<2*np.finfo(np.float32).eps*abs(v).max() and checks['jacobian_lower_bound']>0 and min(checks['velocity_rms_components'])>0
    (out/'ic-roundtrip.json').write_text(json.dumps(checks,indent=2));assert checks['passed']
    cfg=json.loads((out/'config.json').read_text());cfg.pop('epsilon');cfg.update(modes=MODES.tolist(),amplitudes=AMPLITUDES.tolist(),phases=PHASES.tolist(),initial_data='Growing Zel’dovich displacement; not exact late-time3D theory')
    (out/'config.json').write_text(json.dumps(cfg,indent=2));return checks

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,required=True);p.add_argument('--reference',type=Path,required=True);p.add_argument('--plane',type=Path,required=True);p.add_argument('--n',type=int,choices=[32,64],required=True);p.add_argument('--step',type=float,choices=[.005,.0025],required=True);a=p.parse_args()
    assert json.loads((a.reference/'linear-batch-metrics.json').read_text())['passed']
    assert json.loads((a.plane/'source-convergence.json').read_text())['passed']
    out=(a.root/f'3d-n{a.n}-t{a.step:g}-r4').resolve();checks=prepare(out,a.n,a.step);print(json.dumps(checks),flush=True)
    for script in ['validate-isw-gevolution.py','validate-isw-gevolution-3d.py']:shutil.copy2(Path(__file__).with_name(script),out/script)
    fixture.run(out,a.reference.resolve(),4,time_cap=600 if a.n==32 else 1500)
