"""Gate-3b analytic/NumPy references and bounded MPI evidence runner.

This reference never calls FastPM source/transfer/growth helpers. Fixtures and
term scales are frozen before C execution. No evolved-source or sky test.
"""
import argparse
import importlib.metadata
import json
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp

EPS=float(np.finfo('f4').eps)
RH=2997.92458
BOX=400.

def growth_rate(omega, a):
    def rhs(x,y):
        om=omega/(omega+(1-omega)*np.exp(3*x))
        return [y[1],1.5*om*y[0]-(2-1.5*om)*y[1]]
    initial=1e-5
    sol=solve_ivp(rhs,(np.log(initial),0),[initial,initial],method='DOP853',rtol=2e-12,atol=2e-14,dense_output=True)
    if not sol.success:raise RuntimeError(sol.message)
    d,dx=sol.sol(np.log(a))
    return float(dx/d)

def waves(n,m):
    grid=np.indices((n,n,n));phase=np.zeros((n,n,n));parity=np.ones_like(phase)
    for j in range(3):
        if m[j]==n//2:parity*=1-2*(grid[j]%2)
        else:phase+=2*np.pi*m[j]*grid[j]/n
    return parity*np.cos(phase),parity*np.sin(phase)

def reference(case):
    n=case['n'];a=case['a'];om=case['omega'];m=np.array(case['mode']);c=np.array(case['coeff']).reshape(4,2)
    cos,sin=waves(n,m);fields=c[:,0,None,None,None]*cos+c[:,1,None,None,None]*sin
    k=2*np.pi*m/BOX;kd=k.copy();kd[m==n//2]=0;k2=float(k@k)
    H=100*np.sqrt(om/a**3+1-om);pref=3*om/(a*RH**2)
    if k2:
        density=pref/k2*fields[0]
        momentum=pref/k2*((kd@c[1:,1])*cos-(kd@c[1:,0])*sin)/(a*H)
    else:density=np.zeros_like(cos);momentum=density.copy()
    B=float(np.max(abs(density))+np.max(abs(momentum)))
    # Independent full-complex FFT implementation, operating on float-rounded
    # fields to distinguish discretization rounding from algebraic mistakes.
    ft=np.fft.fftn(fields.astype('f4').astype('f8'),axes=(1,2,3))/n**3
    kk=np.array(np.meshgrid(*([2*np.pi*np.fft.fftfreq(n,d=BOX/n)]*3),indexing='ij'))
    lap=np.sum(kk*kk,axis=0);der=kk.copy()
    for j in range(3):
        sl=[slice(None)]*3;sl[j]=n//2;der[(j,*sl)]=0
    div=1j*np.sum(der*ft[1:],axis=0)/(a*H)
    source=np.zeros_like(ft[0]);mask=lap>0;source[mask]=pref*(ft[0][mask]+div[mask])/lap[mask]
    inverse=np.fft.ifftn(source*n**3)
    return fields,density+momentum,B,source,inverse

def fixtures(n):
    cases=[]
    def add(kind,a,om,m,coeff):
        case=dict(id=len(cases),n=n,kind=kind,a=a,omega=om,mode=list(m),coeff=np.asarray(coeff).ravel().tolist())
        _,expected,B,_,_=reference(case)
        case['B']=B;case['expected_amplitude']=float(np.max(abs(expected)))
        cases.append(case)
    modes=[(1,0,0),(0,1,0),(0,0,1),(1,2,3),(2,0,0),(4,0,0)]
    for a in [.1,.5,1.]:
        H=100*np.sqrt(.3/a**3+.7)
        for m in modes:
            k=2*np.pi*np.array(m)/BOX;v=a*H*k/(k@k)
            add('density',a,.3,m,[[.8,-.35],*[ [0,0] for _ in range(3)]])
            add('momentum',a,.3,m,[[0,0],*[[.3*x,1*x] for x in v]])
            add('combined',a,.3,m,[[.8,-.35],*[[.3*x,.2*x] for x in v]])
        m=(1,2,3);k=2*np.pi*np.array(m)/BOX;v=a*H*np.array([-k[1],k[0],0])/(k@k)
        add('transverse',a,.3,m,[[.8,-.35],*[[.3*x,.2*x] for x in v]])
        for m in [(n//2,0,0),(0,n//2,0),(0,0,n//2),(n//2,1,2),(1,2,n//2)]:
            k=2*np.pi*np.array(m)/BOX;v=a*H*k/(k@k)
            add('nyquist',a,.3,m,[[.8,-.35],*[[.3*x,.2*x] for x in v]])
            add('nyquist_momentum',a,.3,m,[[0,0],*[[.3*x,.2*x] for x in v]])
        add('constant',a,.3,(0,0,0),[[1,0],[100,0],[-50,0],[2,0]])
        add('zero',a,.3,(0,0,0),np.zeros((4,2)))
    for om in [.3,1.]:
        for a in [.1,.5,1.]:
            f=growth_rate(om,a);H=100*np.sqrt(om/a**3+1-om)
            for m in modes:
                k=2*np.pi*np.array(m)/BOX;v=a*H*f*k/(k@k)
                add('linear' if om==.3 else 'eds',a,om,m,[[1,.3],*[[.3*x,-x] for x in v]])
                cases[-1]['growth_rate']=f
    return cases

def validate(directory,cases,baseline=None):
    metrics=[];n=cases[0]['n'];nr=n**3;nk=n*n*(n//2+1)
    log=(directory/'stdout.log').read_text();rt={int(i):float(e) for i,e,_ in re.findall(r'METRIC (\d+) (\S+) (\S+)',log)}
    for case in cases:
        path=directory/f"case-{case['id']:03d}.bin";raw=np.fromfile(path,dtype='f8')
        if raw.size!=2*nk+2*nr:raise RuntimeError(f'Truncated output: {path}')
        fourier=(raw[:2*nk:2]+1j*raw[1:2*nk:2]).reshape(n,n,n//2+1)
        measured=raw[2*nk:2*nk+nr].reshape(n,n,n);linear=raw[2*nk+nr:].reshape(n,n,n)
        _,analytic,B,fftref,inverse=reference(case)
        assert B==case['B'],'Pre-run bound changed'
        bound=64*EPS*B
        errors=dict(analytic=float(abs(measured-analytic).max()),numpy_real=float(abs(measured-inverse.real).max()),numpy_fourier=float(abs(fourier-fftref[:,:,:n//2+1]).max()),roundtrip=rt[case['id']],reference_imaginary=float(abs(inverse.imag).max()))
        ok=all(np.isfinite(v) and v<=bound for v in errors.values())
        # A round trip through a real grid must reproduce the stored spectrum,
        # including conjugate partners on the kz=0 and kz=Nyquist planes.
        herm=0.
        ix=(-np.arange(n))%n
        for iz in [0,n//2]:herm=max(herm,float(abs(fourier[:,:,iz]-fourier[:,:,iz][np.ix_(ix,ix)].conj()).max()))
        errors['hermitian']=herm;ok &= herm<=bound
        ratio=None;linear_control=None
        if case['kind']=='linear':
            ratio=errors['analytic']/case['expected_amplitude'];linear_control=float(abs(measured-linear).max()/case['expected_amplitude'])
            ok &= ratio<.01 and linear_control<.01
        if case['kind'] in ('constant','zero'):
            ok &= np.all(measured==0) and np.all(fourier==0)
        cross=0.
        if baseline:
            other=np.load(baseline/f"case-{case['id']:03d}.npz")
            cross=float(abs(measured-other['measured']).max());ok &= cross<=bound
        rec=dict(id=case['id'],kind=case['kind'],mode=case['mode'],a=case['a'],omega=case['omega'],B=B,bound=bound,errors=errors,linear_relative_error=ratio,existing_linear_relative_error=linear_control,cross_rank_error=cross,passed=bool(ok));metrics.append(rec)
        # Lossless compressed evidence retains every emitted value.
        np.savez_compressed(path.with_suffix('.npz'),fourier=fourier,measured=measured,linear_control=linear)
        if ok:path.unlink()
    report=dict(passed=all(m['passed'] for m in metrics),cases=metrics)
    (directory/'metrics.json').write_text(json.dumps(report,indent=2))
    if not report['passed']:
        print(json.dumps([m for m in metrics if not m['passed']],indent=2));raise RuntimeError('Kernel validation failed; evidence retained')
    return report

def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,required=True);parser.add_argument('--mpiexec',required=True);parser.add_argument('--meshes',nargs='+',type=int,default=[16,32]);parser.add_argument('--ranks',nargs='+',type=int,default=[1,2,4]);a=parser.parse_args()
    if not set(a.meshes)<={16,32} or not set(a.ranks)<={1,2,4} or a.ranks[0]!=1:parser.error('Use meshes 16/32 and ranks beginning with 1, at most 4')
    root=a.output.resolve();root.mkdir(parents=True,exist_ok=False);repo=Path(__file__).resolve().parents[1];sources=root/'source';sources.mkdir();runs=[];start=time.monotonic()
    for rel in ['libfastpm/isw.c','api/fastpm/isw.h','tests/testiswsource.c','tests/validate-isw-source.py','tests/Makefile','Makefile.local']:
        dest=sources/rel;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(repo/rel,dest)
    (root/'revision.txt').write_text(subprocess.check_output(['git','rev-parse','HEAD'],cwd=repo,text=True));(root/'tracked.diff').write_text(subprocess.check_output(['git','diff'],cwd=repo,text=True));(root/'packages.json').write_text(json.dumps({p:importlib.metadata.version(p) for p in ['numpy','scipy','matplotlib']},indent=2))
    total_cases=0
    for n in a.meshes:
        cases=fixtures(n);(root/f'fixtures-{n}.json').write_text(json.dumps(cases,indent=2))
        for stage in ['manufactured','linear']:
            subset=[c for c in cases if (c['kind'] in ('linear','eds'))==(stage=='linear')]
            config=root/f'fixtures-{n}-{stage}.txt'
            config.write_text(''.join(' '.join(map(str,[c['id'],c['a'],c['omega'],*c['mode'],*c['coeff']]))+'\n' for c in subset))
            for ranks in a.ranks:
                dest=root/f'n{n}-{stage}-r{ranks}';dest.mkdir();remaining=1800-(time.monotonic()-start)
                if remaining<=0:raise RuntimeError('30 minute experiment ceiling exceeded')
                cmd=[a.mpiexec,'-n',str(ranks),str(repo/'tests/testiswsource'),str(n),str(config),str(dest)];t=time.monotonic()
                with (dest/'stdout.log').open('w') as stdout,(dest/'stderr.log').open('w') as stderr:run=subprocess.run(cmd,stdout=stdout,stderr=stderr,timeout=min(remaining,180))
                log=(dest/'stderr.log').read_text();rss=re.search(r'sum_rank_peak_rss_bytes=(\d+)',log);record=dict(command=cmd,wall_seconds=time.monotonic()-t,returncode=run.returncode,sum_rank_peak_rss_bytes=int(rss[1]) if rss else None);runs.append(record);(root/'runs.json').write_text(json.dumps(runs,indent=2));run.check_returncode()
                if not rss or int(rss[1])>2*1024**3:raise RuntimeError('Missing memory measurement or 2 GiB limit exceeded')
                report=validate(dest,subset,None if ranks==1 else root/f'n{n}-{stage}-r1');total_cases+=len(subset)
                size=sum(p.stat().st_size for p in root.rglob('*') if p.is_file())
                if size>500*1024**2:raise RuntimeError('Evidence budget exceeded')
                print(f'{dest.name}: {len(subset)} cases PASS; {record["wall_seconds"]:.2f}s; {size/1024**2:.1f} MiB evidence',flush=True)
    summary=dict(passed=True,cases=total_cases,wall_seconds=time.monotonic()-start,peak_sum_rank_rss_bytes=max(r['sum_rank_peak_rss_bytes'] for r in runs),scope='Manufactured Fourier source and linear limit only; no evolved-field or sky validation')
    (root/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary))
if __name__=='__main__':main()
