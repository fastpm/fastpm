"""Fail-closed input/output controls for the offline ISW executable."""
import argparse,json,subprocess,shutil,hashlib,sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Examples/isw'))
from bundle import fnv1a64,read_map
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--base',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--mpiexec',required=True);a=p.parse_args();root=a.output.resolve();root.mkdir(exist_ok=False);repo=Path(__file__).resolve().parents[1];checks=[]
def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()
before={str(f):digest(f) for f in a.base.iterdir() if f.is_file()}
cases={
 'magic':('FASTPM_ISW_SOURCE 1','FASTPM_ISW_SOURCE 9'),
 'units':('S_DLOGA_PHI_C2','density'),
 'encoding':('float64_le','float32_le'),
 'mesh':('grid 16 ','grid 129 '),
 'cosmology':('flat_lcdm 0.3 0.7','flat_lcdm 0.4 0.7'),
 'duplicate_time':('0.75 source-001','0.5 source-001'),
 'early_time':('0.5 source-000','0.4 source-000'),
 'observer_nan':('observer 0 0 0','observer nan 0 0'),
 'nonlocal_filename':('source-000.bin','../source-000.bin'),
 'zero_rays':('rays 3 ','rays 0 '),
 'one_source':('sources 3','sources 1'),
 'integer_overflow':('sources 3','sources 999999999999999999999999'),
 'invalid_integer':('sources 3','sources 3x'),
 'trailing_content':('',None),
}
for name in list(cases)+['ray_nonunit','ray_nan','source_nan','source_overflow','source_checksum','source_truncated','source_extra','source_missing','output_exists','output_directory','missing_parent','radial_zero','radial_big','radial_text','bundle with spaces']:
 bundle=root/name;shutil.copytree(a.base,bundle);manifest=bundle/'manifest.txt';text=manifest.read_text();radial='4';out=bundle/'map.csv'
 if name in cases:
  old,new=cases[name];text=text+'extra\n' if new is None else text.replace(old,new)
 if name.startswith('ray_'):
  f=bundle/'rays.bin';arr=np.fromfile(f,dtype='<f8');arr[0]=2 if name=='ray_nonunit' else np.nan;f.write_bytes(arr.astype('<f8').tobytes());lines=text.splitlines();i=next(i for i,x in enumerate(lines) if x.startswith('rays '));fields=lines[i].split();fields[-1]=f'{fnv1a64(f.read_bytes()):016x}';lines[i]=' '.join(fields);text='\n'.join(lines)+'\n'
 if name.startswith('source_'):
  f=bundle/'source-000.bin';data=f.read_bytes()
  if name in ['source_nan','source_overflow']:
   arr=np.frombuffer(data,dtype='<f8').copy();arr[0]=np.nan if name=='source_nan' else 1e300;data=arr.tobytes();lines=text.splitlines();i=next(i for i,x in enumerate(lines) if 'source-000.bin' in x);fields=lines[i].split();fields[-1]=f'{fnv1a64(data):016x}';lines[i]=' '.join(fields);text='\n'.join(lines)+'\n'
  elif name=='source_checksum':data=bytes([data[0]^1])+data[1:]
  elif name=='source_truncated':data=data[:-8]
  elif name=='source_extra':data+=b'12345678'
  if name=='source_missing':f.unlink()
  else:f.write_bytes(data)
 manifest.write_text(text)
 sentinel=b'existing science result\n'
 if name=='output_exists':out.write_bytes(sentinel)
 if name=='output_directory':out.mkdir()
 if name=='missing_parent':out=bundle/'absent'/'map.csv'
 if name=='radial_zero':radial='0'
 if name=='radial_big':radial='17'
 if name=='radial_text':radial='4junk'
 cmd=[a.mpiexec,'-n','2',str(repo/'src/fastpm-isw-raytrace'),str(manifest),str(out),radial]
 with (bundle/'run.log').open('w') as f:result=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,timeout=30)
 if name=='bundle with spaces':
  assert result.returncode==0;m,rows=read_map(out);assert np.all(rows[:,3]==0)
 else:
  assert result.returncode!=0,name
  if name=='output_exists':assert out.read_bytes()==sentinel
  elif name=='output_directory':assert out.is_dir() and not list(out.iterdir())
  else:assert not out.exists(),name
  assert not list(bundle.glob('map.csv.tmp.*')),name
 checks.append(dict(case=name,returncode=result.returncode,passed=True))
assert before=={str(f):digest(f) for f in a.base.iterdir() if f.is_file()}
(root/'metrics.json').write_text(json.dumps(dict(passed=True,checks=checks,base_inputs_unchanged=True),indent=2));print(f'{len(checks)} failure/space-path controls PASS')
