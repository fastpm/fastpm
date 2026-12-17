"""Matched external particles -> native FastPM source; bounded optional diagnostic."""
import argparse,hashlib,importlib.util,json,re,struct,subprocess,time,shutil
from pathlib import Path
import numpy as np

def load(name,file):
    s=importlib.util.spec_from_file_location(name,Path(__file__).with_name(file));m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
fixture=load('fixture','validate-isw-gevolution.py');linear=load('linear','check-isw-gevolution.py');analytic=load('analytic','validate-isw-plane-theory.py')

def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def cic(pos,vel,n,L):
    u=pos*n/L;lo=np.floor(u).astype(int);w=u-lo;out=np.zeros((4,n**3))
    for corner in range(8):
        ind=lo.copy();weight=np.ones(len(pos))
        for d in range(3):
            bit=(corner>>d)&1;ind[:,d]=(ind[:,d]+bit)%n;weight*=w[:,d] if bit else 1-w[:,d]
        flat=(ind[:,0]*n+ind[:,1])*n+ind[:,2];out[0]+=np.bincount(flat,weights=weight,minlength=n**3)
        for d in range(3):out[d+1]+=np.bincount(flat,weights=weight*vel[:,d],minlength=n**3)
    out*=n**3/len(pos);out[0]-=1;return out.reshape(4,n,n,n)

def read_fields(path):
    with Path(path).open('rb') as f:
        magic,n,a,L=struct.unpack('<8sQdd',f.read(32));assert magic==b'ISWFLD1\0' and n in (32,64,128)
        data=np.frombuffer(f.read(),dtype='<f8');assert data.size==6*n**3 and np.isfinite(data).all()
    return a,L,data.reshape(6,n,n,n)

def main(args):
    reference=args.reference.resolve();out=args.output.resolve();repo=Path(__file__).resolve().parents[1]
    assert json.loads((reference.parent/'reference-convergence.json').read_text())['particle_spectral_reference_pass']
    out.mkdir(parents=True,exist_ok=False);cfg=json.loads((reference/'config.json').read_text());n=args.mesh
    (out/'config.json').write_text(json.dumps(dict(reference=str(reference),mesh=n,ranks=args.ranks,format='ISWREF1 / ISWFLD1 little-endian float64; six output fields delta,px,py,pz,full,semilinear',cosmology=dict(omega_m=.3,h=.7,radiation=False),primary_modes=[1,2]),indent=2))
    ref=np.load(reference/'plane-reference.npz');bg=np.loadtxt(reference/'reference_background.dat');cycles=[int(x) for x in re.findall(r'writing snapshot.*?\(cycle (\d+)\)',(reference/'run.log').read_text())];paths=sorted(reference.glob('snap*_cdm'));rows=[];modes=np.arange(1,9);coefficients=[];semilinear=[];delta_modes=[];input_hashes={};run_records=[]
    for j,index in enumerate(ref['center']):
        path=paths[index];originals=[path,Path(str(path)[:-4]+'_phi.h5'),Path(str(path)[:-4]+'_rhoN.h5')];hashes={str(p):digest(p) for p in originals}
        a,L,pos,vel,ids=fixture.read_gadget(path);previous_a=bg[bg[:,0]==cycles[index]-1,2][0];dtau=min(48/cfg['n'],cfg['step']/(previous_a*np.sqrt(.3/previous_a**3+.7)*L/2997.92458))
        phi=linear.field(originals[1]);vel=linear.synchronized_velocity(pos,vel,phi,dtau);state=np.concatenate([pos,vel],axis=1).astype('<f8')
        inp=out/f'state-{index:03d}.bin';inp.write_bytes(struct.pack('<8sQdd',b'ISWREF1\0',len(pos),a,L)+state.tobytes());raw=inp.read_bytes();roundtrip=np.frombuffer(raw,offset=32,dtype='<f8').reshape(-1,6);assert np.array_equal(roundtrip,state)
        before=digest(inp);dest=out/f'fields-{index:03d}.bin';cmd=[args.mpiexec,'-n',str(args.ranks),str(repo/'tests/testiswreference'),str(inp),str(dest),str(n)];start=time.monotonic()
        with (out/f'run-{index:03d}.log').open('w') as log:completed=subprocess.run(cmd,stdout=log,stderr=log,timeout=180)
        seconds=time.monotonic()-start;log=(out/f'run-{index:03d}.log').read_text();rss=re.findall(r'sum_rank_peak_rss_bytes=(\d+)',log);run_records.append(dict(command=cmd,returncode=completed.returncode,seconds=seconds,sum_rank_peak_rss_bytes=int(rss[-1]) if rss else None));(out/'runs.json').write_text(json.dumps(run_records,indent=2));assert completed.returncode==0 and rss and int(rss[-1])<4*1024**3
        assert digest(inp)==before and all(digest(p)==sha for p,sha in hashes.items());input_hashes.update(hashes);input_hashes[str(inp)]=before
        aa,LL,fields=read_fields(dest);assert aa==a and LL==L
        expected=cic(pos,vel,n,L);scales=np.array([np.max(abs(expected[0])),*[np.max(abs(expected[1]))]*3]);paint_errors=np.max(abs(fields[:4]-expected),axis=(1,2,3))/scales
        row=dict(index=int(index),a=a,painting_errors=paint_errors.tolist(),painting_pass=bool(np.max(paint_errors)<2e-6),roundtrip_exact=True,input_unchanged=True)
        rows.append(row);(out/'import-metrics.json').write_text(json.dumps(dict(rows=rows,passed=all(r['painting_pass'] for r in rows)),indent=2));assert row['painting_pass'],'CIC import closure failed; source acceptance stops'
        theory=analytic.theory(a);source=2*np.fft.fftn(fields[4])[modes,0,0]/n**3;semi=2*np.fft.fftn(fields[5])[modes,0,0]/n**3;delta=2*np.fft.fftn(fields[0])[modes,0,0]/n**3
        external_rho=linear.field(originals[2]);external_delta=2*np.fft.fftn(external_rho)[0,0,modes]/cfg['n']**3/.3
        grid_closure=float(abs(delta[:2]/external_delta[:2]-1).max()) if n==cfg['n'] else None
        row.update(source_theory_error=float(abs(source[:2]/theory['source'][:2]-1).max()),source_reference_error=float(abs((source[:2]-ref['particle_source5'][j,:2])/theory['source'][:2]).max()),density_external_grid_error=grid_closure,second_harmonic_full_negative=bool(source[1].real<0),second_harmonic_semilinear_positive=bool(semi[1].real>0))
        coefficients.append(source);semilinear.append(semi);delta_modes.append(delta)
    theory_source=ref['theory_source'][ref['center']];coefficients=np.array(coefficients);external=ref['particle_source5'];aa=ref['a'][ref['center']]
    correlation=float(np.vdot(external[:,:2].ravel(),coefficients[:,:2].ravel()).real/(np.linalg.norm(external[:,:2])*np.linalg.norm(coefficients[:,:2])))
    checks=dict(import_closure=all(r['painting_pass'] for r in rows),theory=all(r['source_theory_error']<.05 for r in rows),external_reference=all(r['source_reference_error']<.05 for r in rows),external_density=all(r['density_external_grid_error'] is None or r['density_external_grid_error']<1e-4 for r in rows),signs=all(r['second_harmonic_full_negative'] and r['second_harmonic_semilinear_positive'] for r in rows),correlation=correlation>.995)
    result=dict(rows=rows,checks=checks,correlation=correlation,passed=all(checks.values()),seconds=sum(r['seconds'] for r in run_records),peak_sum_rank_rss_bytes=max(r['sum_rank_peak_rss_bytes'] for r in run_records),scope='First two harmonics of a nonlinear single-stream plane; independent particle-potential reference; grid-potential failures not accepted.')
    np.savez_compressed(out/'source-modes.npz',a=aa,modes=modes,source=coefficients,semilinear=np.array(semilinear),density=np.array(delta_modes),theory=theory_source,reference=external)
    (out/'source-metrics.json').write_text(json.dumps(result,indent=2));(out/'input-sha256.json').write_text(json.dumps(input_hashes,indent=2))
    for name in ['tests/testiswreference.c','tests/validate-isw-reference-source.py','libfastpm/isw.c','api/fastpm/isw.h']:
        dest=out/'source'/name;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(repo/name,dest)
    print(json.dumps(result,indent=2));return result['passed']
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--reference',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--mpiexec',required=True);p.add_argument('--mesh',type=int,choices=[32,64,128],required=True);p.add_argument('--ranks',type=int,choices=[1,2,4],default=1);a=p.parse_args();raise SystemExit(0 if main(a) else 1)
