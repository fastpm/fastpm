"""Explicit, versioned data bundles for the bounded ISW reference executable."""
from pathlib import Path
import hashlib,json
import numpy as np

def fnv1a64(data):
 value=14695981039346656037
 for byte in memoryview(data).cast('B'):
  value=((value^byte)*1099511628211)&0xffffffffffffffff
 return value

def write_array(path,array):
 array=np.ascontiguousarray(array,dtype='<f8')
 if not np.all(np.isfinite(array)):raise ValueError('Nonfinite input array')
 raw=array.tobytes();Path(path).write_bytes(raw)
 return fnv1a64(raw)

def write_manifest(directory,nmesh,box,observer,directions,sources,model='linear'):
 """sources is a sequence of (scale factor, basename, FNV checksum)."""
 root=Path(directory);directions=np.asarray(directions);norm=np.sum(directions**2,axis=1)
 if directions.shape[1:]!=(3,) or not np.all(abs(norm-1)<1e-10):raise ValueError('Directions must be unit vectors')
 rhash=write_array(root/'rays.bin',directions)
 lines=['FASTPM_ISW_SOURCE 1','units S_DLOGA_PHI_C2 Mpc_h','encoding float64_le',f'grid {nmesh} {box:.17g}','cosmology flat_lcdm 0.3 0.7','observer '+' '.join(format(float(x),'.17g') for x in observer),f'source_model {model}',f'rays {len(directions)} rays.bin {rhash:016x}',f'sources {len(sources)}']
 lines += [f'{a:.17g} {name} {checksum:016x}' for a,name,checksum in sources]
 (root/'manifest.txt').write_text('\n'.join(lines)+'\n')

def sha256_manifest(directory):
 root=Path(directory);(root/'SHA256SUMS').write_text(''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.name+'\n' for p in sorted(root.iterdir()) if p.is_file() and p.name!='SHA256SUMS'))

def read_map(path):
 path=Path(path)
 with path.open() as f:
  if f.readline().strip()!='# FASTPM_ISW_MAP 1':raise ValueError('Invalid map format')
  line=f.readline()
  if not line.startswith('# metadata='):raise ValueError('Missing map metadata')
  metadata=json.loads(line[len('# metadata='):])
 rows=np.loadtxt(path,delimiter=',',comments='#',ndmin=2)
 with path.open('rb') as f:
  f.seek(max(0,path.stat().st_size-100));ending=f.read().decode()
 if metadata['status']!='complete' or rows.shape!=(metadata['nrays'],4) or not ending.endswith(f"# end rows={metadata['nrays']}\n") or not np.all(np.isfinite(rows)):raise ValueError('Incomplete/invalid map')
 return metadata,rows
