"""Bounded native nonlinear finite-band maps; independent reference required."""
import argparse,hashlib,importlib.util,json,os,re,shutil,signal,subprocess,sys,time
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Examples/isw'))
import bundle
s=importlib.util.spec_from_file_location('reference',Path(__file__).with_name('validate-isw-nonlinear-sky-reference.py'));reference=importlib.util.module_from_spec(s);s.loader.exec_module(reference)

def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def prepare(root,mesh,angular):
 out=root/f'bundle-m{mesh}-a{angular}';out.mkdir(exist_ok=False);p=np.load(root/'input-coefficients.npz');r=np.load(root/f'reference-a{angular}.npz');sources=[];errors=[];q=p['modes']
 for j,(a,c) in enumerate(zip(p['a'],p['source'])):
  fourier=np.zeros((mesh,mesh,mesh),complex);fourier[tuple((q%mesh).T)]=c/2*mesh**3;fourier[tuple((-q%mesh).T)]=c.conjugate()/2*mesh**3;field=np.fft.ifftn(fourier).real;back=2*np.fft.fftn(field)[tuple((q%mesh).T)]/mesh**3;errors.append(float(np.linalg.norm(back-c)/np.linalg.norm(c)));name=f'source-{j:03}.bin';h=bundle.write_array(out/name,field);sources.append((float(a),name,h))
 bundle.write_manifest(out,mesh,reference.L,reference.OBS,r['directions'],sources,model='full_momentum');checks=dict(fourier_roundtrip=max(errors)<1e-12,unit_rays=bool(np.max(abs(np.linalg.norm(r['directions'],axis=1)-1))<1e-12),ordered_epochs=bool(np.all(np.diff(p['a'])>0)),finite_sources=True)
 (out/'preparation.json').write_text(json.dumps(dict(passed=all(checks.values()),checks=checks,max_fourier_roundtrip=max(errors),input_mode_source='Final gate6d128³ source coefficients; fixed16-mode band'),indent=2));bundle.sha256_manifest(out);assert all(checks.values());return out

def run_native(cmd,folder):
 start=time.monotonic();peak=0;reason=None
 with (folder/'run.log').open('w') as log:
  proc=subprocess.Popen(cmd,stdout=log,stderr=log,start_new_session=True)
  while proc.poll() is None:
   rows=[tuple(map(int,row.split())) for row in subprocess.check_output(['ps','-axo','pid=,ppid=,rss='],text=True).splitlines()];desc={proc.pid}
   while True:
    expanded=desc|{pid for pid,parent,rss in rows if parent in desc}
    if expanded==desc:break
    desc=expanded
   peak=max(peak,sum(rss*1024 for pid,parent,rss in rows if pid in desc))
   if peak>4*1024**3 or time.monotonic()-start>180:
    reason='resource cap';os.killpg(proc.pid,signal.SIGTERM);proc.wait(timeout=20);break
   time.sleep(.25)
 result=dict(command=cmd,seconds=time.monotonic()-start,peak_descendant_rss_bytes=peak,returncode=proc.returncode,cap_stop=reason);rss=re.findall(r'sum_rank_peak_rss_bytes=(\d+)',(folder/'run.log').read_text());result['sum_rank_peak_rss_bytes']=int(rss[-1]) if rss else None;(folder/'run.json').write_text(json.dumps(result,indent=2));assert proc.returncode==0 and reason is None and rss and int(rss[-1])<4*1024**3;return result

def analyze(folder,root,angular):
 r=np.load(root/f'reference-a{angular}.npz');meta,rows=bundle.read_map(folder/'map.csv');assert rows.shape==(len(r['weights']),4) and np.max(abs(rows[:,:3]-r['directions']))<1e-15
 assert meta['quantity']=='DeltaT_over_T' and meta['source_units']=='S_DLOGA_PHI_C2' and meta['distance_units']=='Mpc_h' and not meta['Tcmb_applied'] and not meta['optical_depth_weighting'] and meta['periodic'] and meta['source_model']=='full_momentum'
 p=np.load(root/'input-coefficients.npz');assert np.array_equal(meta['window'],p['a'][[0,-1]]) and np.array_equal(meta['observer'],reference.OBS)
 maps=np.array([rows[:,3],r['maps'][1]]);alm=reference.transform(maps,r['weights'],r['theta'],r['phi']);clean=reference.clean_map(maps[0],alm[0],r['theta'],r['phi']);rms=reference.rms(clean-r['clean_map'],r['clean_map'],r['weights']);harm=float(np.linalg.norm(alm[0,4:]-r['alm'][0,4:])/np.linalg.norm(r['alm'][0,4:]));err,cl,refcl=reference.spectrum_errors(alm,r['alm']);checks=dict(map=rms<.01,harmonics=harm<.01,auto=err['auto']<.05,cross=err['cross']<.05)
 result=dict(passed=all(checks.values()),checks=checks,map_rms=rms,harmonic_rms=harm,spectra=err,metadata=meta);(folder/'metrics.json').write_text(json.dumps(result,indent=2));np.savez_compressed(folder/'measured.npz',maps=maps,clean_map=clean,alm=alm,spectra=cl);return result

def main(args):
 root=args.root.resolve();repo=Path(__file__).resolve().parents[1];assert json.loads((root/'reference-metrics.json').read_text())['passed'];records=[];bundles={}
 for mesh,angular in [(64,128),(128,128),(128,192)]:bundles[mesh,angular]=prepare(root,mesh,angular)
 for mesh,radial,angular,ranks in [(64,16,128,1),(128,8,128,1),(128,16,128,1),(128,16,192,1),(128,16,192,2),(128,16,192,4)]:
  folder=root/f'm{mesh}-q{radial}-a{angular}-r{ranks}';folder.mkdir(exist_ok=False);inputs=bundles[mesh,angular];hashes={str(p):digest(p) for p in inputs.iterdir() if p.is_file()};cmd=[args.mpiexec,'-n',str(ranks),str(repo/'src/fastpm-isw-raytrace'),str(inputs/'manifest.txt'),str(folder/'map.csv'),str(radial)];run=run_native(cmd,folder);assert all(digest(p)==h for p,h in hashes.items());(folder/'input-sha256.json').write_text(json.dumps(hashes,indent=2));result=analyze(folder,root,angular);records.append(dict(name=folder.name,passed=result['passed'],map_rms=result['map_rms'],harmonic_rms=result['harmonic_rms'],auto=result['spectra']['auto'],cross=result['spectra']['cross'],seconds=run['seconds']));(root/'native-run-summary.json').write_text(json.dumps(records,indent=2));print(json.dumps(records[-1]),flush=True)
  if mesh==128 and radial==16:assert result['passed'],'Final-resolution accuracy failure; stop dependent advancement'
  assert sum(p.stat().st_size for p in root.rglob('*') if p.is_file())<2*1024**3
 return True
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,required=True);p.add_argument('--mpiexec',required=True);args=p.parse_args();raise SystemExit(0 if main(args) else 1)
