"""Guarded3D independent-state import and native-source comparison."""
import argparse,hashlib,importlib.util,json,re,struct,subprocess,time,shutil
from pathlib import Path
import numpy as np

def load(name,file):
 s=importlib.util.spec_from_file_location(name,Path(__file__).with_name(file));m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
base=load('base','validate-isw-reference-source.py');refcheck=load('refcheck','check-isw-gevolution-3d.py');fixture=base.fixture;linear=base.linear

def main(args):
 reference=args.reference.resolve();out=args.output.resolve();repo=Path(__file__).resolve().parents[1]
 assert json.loads((reference.parent/'reference-convergence.json').read_text())['passed'],'Independent3D reference must pass before import'
 out.mkdir(parents=True,exist_ok=False);cfg=json.loads((reference/'config.json').read_text());n=args.mesh
 (out/'config.json').write_text(json.dumps(dict(reference=str(reference),mesh=n,ranks=args.ranks,format='ISWREF1 / ISWFLD1; six fields delta,px,py,pz,full,semilinear',primary_modes=refcheck.MODES.tolist()),indent=2))
 ref=np.load(reference/'3d-reference.npz');bg=np.loadtxt(reference/'reference_background.dat');cycles=[int(x) for x in re.findall(r'writing snapshot.*?\(cycle (\d+)\)',(reference/'run.log').read_text())];paths=sorted(reference.glob('snap*_cdm'));rows=[];coefficients=[];semilinear=[];delta_modes=[];input_hashes={};runs=[]
 for j,index in enumerate(ref['center']):
  path=paths[index];originals=[path,Path(str(path)[:-4]+'_phi.h5'),Path(str(path)[:-4]+'_rhoN.h5')];hashes={str(p):base.digest(p) for p in originals}
  a,L,pos,vel,ids=fixture.read_gadget(path);previous_a=bg[bg[:,0]==cycles[index]-1,2][0];dtau=min(48/cfg['n'],cfg['step']/(previous_a*np.sqrt(.3/previous_a**3+.7)*L/2997.92458));vel=linear.synchronized_velocity(pos,vel,linear.field(originals[1]),dtau)
  state=np.concatenate([pos,vel],axis=1).astype('<f8');inp=out/f'state-{index:03d}.bin';inp.write_bytes(struct.pack('<8sQdd',b'ISWREF1\0',len(pos),a,L)+state.tobytes());assert np.array_equal(np.frombuffer(inp.read_bytes(),offset=32,dtype='<f8').reshape(-1,6),state)
  before=base.digest(inp);dest=out/f'fields-{index:03d}.bin';cmd=[args.mpiexec,'-n',str(args.ranks),str(repo/'tests/testiswreference'),str(inp),str(dest),str(n)];start=time.monotonic()
  with (out/f'run-{index:03d}.log').open('w') as log:completed=subprocess.run(cmd,stdout=log,stderr=log,timeout=180)
  seconds=time.monotonic()-start;log=(out/f'run-{index:03d}.log').read_text();rss=re.findall(r'sum_rank_peak_rss_bytes=(\d+)',log);runs.append(dict(command=cmd,returncode=completed.returncode,seconds=seconds,sum_rank_peak_rss_bytes=int(rss[-1]) if rss else None));(out/'runs.json').write_text(json.dumps(runs,indent=2));assert completed.returncode==0 and rss and int(rss[-1])<4*1024**3
  assert base.digest(inp)==before and all(base.digest(p)==sha for p,sha in hashes.items());input_hashes.update(hashes);input_hashes[str(inp)]=before
  aa,LL,fields=base.read_fields(dest);assert aa==a and LL==L;expected=base.cic(pos,vel,n,L);scale=np.max(abs(expected),axis=(1,2,3));assert np.all(scale>0);paint=np.max(abs(fields[:4]-expected),axis=(1,2,3))/scale
  row=dict(index=int(index),a=a,painting_errors=paint.tolist(),painting_pass=bool(paint.max()<2e-6),roundtrip_exact=True,input_unchanged=True);rows.append(row);(out/'import-metrics.json').write_text(json.dumps(dict(rows=rows,passed=all(r['painting_pass'] for r in rows)),indent=2));assert row['painting_pass'],'Painting import failed'
  source=refcheck.grid_modes(fields[4]);semi=refcheck.grid_modes(fields[5]);delta=refcheck.grid_modes(fields[0]);external=ref['source5'][j];grid_delta=refcheck.grid_modes(linear.field(originals[2]),True)/.3
  grid_error=float(refcheck.band_error(delta,grid_delta)) if n==cfg['n'] else None
  power=np.array([np.sum(abs(source[refcheck.Q2==s])**2)/2 for s in range(1,5)]);refpower=np.array([np.sum(abs(external[refcheck.Q2==s])**2)/2 for s in range(1,5)]);accepted=refpower>=1e-8*refpower.max();power_error=np.where(accepted,abs(power-refpower)/np.maximum(refpower,np.finfo(float).tiny),0)
  corr=float(np.vdot(external,source).real/(np.linalg.norm(external)*np.linalg.norm(source)));err=float(refcheck.band_error(source,external))
  row.update(source_reference_error=err,correlation=corr,density_external_grid_error=grid_error,shell_power=power.tolist(),reference_shell_power=refpower.tolist(),relative_shell_accepted=accepted.tolist(),shell_power_error=power_error.tolist(),shell_absolute_power_error=abs(power-refpower).tolist(),mode_absolute_error=abs(source-external).tolist(),mode_band_normalized_error=(abs(source-external)/np.linalg.norm(external)).tolist(),semilinear_reference_error=float(refcheck.band_error(semi,external)),full_semilinear_difference=float(refcheck.band_error(semi,source)))
  coefficients.append(source);semilinear.append(semi);delta_modes.append(delta)
 checks=dict(import_closure=all(r['painting_pass'] for r in rows),external_density=all(r['density_external_grid_error'] is None or r['density_external_grid_error']<1e-4 for r in rows),source=all(r['source_reference_error']<.05 for r in rows),correlation=all(r['correlation']>.995 for r in rows),shell_power=all(max(r['shell_power_error'])<.05 for r in rows))
 result=dict(passed=all(checks.values()),checks=checks,rows=rows,seconds=sum(r['seconds'] for r in runs),peak_sum_rank_rss_bytes=max(r['sum_rank_peak_rss_bytes'] for r in runs),scope='Fixed16-mode3D band, five native epochs, independent particle-potential reference; no sky or ensemble claim')
 np.savez_compressed(out/'source-modes.npz',a=ref['a'][ref['center']],modes=refcheck.MODES,source=coefficients,semilinear=semilinear,density=delta_modes,reference=ref['source5'])
 (out/'source-metrics.json').write_text(json.dumps(result,indent=2));(out/'input-sha256.json').write_text(json.dumps(input_hashes,indent=2))
 for name in ['tests/testiswreference.c','tests/validate-isw-reference-3d-source.py','tests/validate-isw-reference-source.py','tests/check-isw-gevolution-3d.py','libfastpm/isw.c','api/fastpm/isw.h']:
  dest=out/'source'/name;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(repo/name,dest)
 print(json.dumps({k:v for k,v in result.items() if k!='rows'},indent=2));return result['passed']
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--reference',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--mpiexec',required=True);p.add_argument('--mesh',type=int,choices=[64,128],required=True);p.add_argument('--ranks',type=int,choices=[1,2,4],default=1);a=p.parse_args();raise SystemExit(0 if main(a) else 1)
