"""Convert gate-3c diagnostic arrays; conversion does not certify sky accuracy."""
import argparse,json,re,hashlib
from pathlib import Path
import numpy as np
from bundle import write_array,write_manifest,sha256_manifest

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input-run',type=Path,required=True);p.add_argument('--mesh',type=int,choices=[16,32,64,128],required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--theta',type=int,choices=[16,32,64],default=16);a=p.parse_args();src=a.input_run.resolve();raw=src/'fields.bin';log=(src/'stderr.log').read_text();config=json.loads((src/'config.json').read_text())
 if config['mesh']!=a.mesh:raise ValueError('Mesh disagrees with archived run configuration')
 code=src/'testiswevolved.c'
 if not code.is_file():raise ValueError('Archived gate-3c generator source is required for provenance')
 if [int(x) for x in re.findall(r'SAMPLE (\d+)',log)]!=list(range(9)):raise ValueError('Expected exactly the nine ordered gate-3c snapshots')
 if raw.stat().st_size!=9*2*a.mesh**3*8:raise ValueError('Input binary length does not match gate-3c layout')
 # Gate3c writes native float64; the validated run platform was little-endian.
 field=np.memmap(raw,dtype='<f8',mode='r',shape=(9,2,a.mesh,a.mesh,a.mesh));times=.7*np.exp(np.arange(-4,5)*.005);root=a.output.resolve();root.mkdir(parents=True,exist_ok=False);sources=[]
 for i,t in enumerate(times):
  name=f'source-{i:03}.bin';sources.append((float(t),name,write_array(root/name,field[i,1])))
 mu,w=np.polynomial.legendre.leggauss(a.theta);phi=np.arange(2*a.theta)*np.pi/a.theta;th,ph=np.meshgrid(np.arccos(mu),phi,indexing='ij');dirs=np.stack([np.sin(th)*np.cos(ph),np.sin(th)*np.sin(ph),np.cos(th)],axis=-1).reshape(-1,3)
 write_manifest(root,a.mesh,400.,np.array([.37,.43,.51])*400,dirs,sources,model='full_momentum')
 np.savez_compressed(root/'quadrature.npz',weights=np.repeat(w,2*a.theta)*np.pi/a.theta,theta=th.ravel(),phi=ph.ravel())
 with raw.open('rb') as f:input_hash=hashlib.file_digest(f,'sha256').hexdigest()
 (root/'provenance.json').write_text(json.dumps(dict(input=str(raw),sha256=input_hash,generator_sha256=hashlib.sha256(code.read_bytes()).hexdigest(),configuration=config,source_times=times.tolist(),layout='9 x [density, source] x n x n x n; float64 little-endian',scientific_limit='Gate3c validates only a=.7 and aggregate 0<k<=.0314159 h/Mpc. These unfiltered source meshes and any derived sky need further scale/time validation; conversion is not an RS-map accuracy claim.'),indent=2));sha256_manifest(root);print(root/'manifest.txt')
if __name__=='__main__':main()
