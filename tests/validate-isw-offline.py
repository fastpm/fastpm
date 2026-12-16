"""Compare an offline map with archived independent finite-mode sky evidence."""
import argparse, hashlib, importlib.util, json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Examples/isw'))
from bundle import read_map
spec=importlib.util.spec_from_file_location('sky',Path(__file__).with_name('validate-isw-sky.py'))
sky=importlib.util.module_from_spec(spec);spec.loader.exec_module(sky)

def main():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--map',type=Path,required=True);p.add_argument('--reference',type=Path,required=True)
 p.add_argument('--in-memory',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
 a=p.parse_args();a.output.mkdir(parents=True,exist_ok=False)
 meta,rows=read_map(a.map);r=np.load(a.reference)
 if a.in_memory.suffix=='.npz': memory=np.load(a.in_memory)['maps'][0]
 else: memory=np.fromfile(a.in_memory,dtype='f8').reshape(2,-1)[0]
 assert rows.shape[0]==len(r['weights'])==len(memory)
 assert np.allclose(rows[:,:3],r['directions'],rtol=0,atol=1e-15)
 assert meta['quantity']=='DeltaT_over_T' and meta['source_units']=='S_DLOGA_PHI_C2'
 assert meta['distance_units']=='Mpc_h' and meta['Tcmb_applied'] is False
 w=r['weights'];maps=np.array([rows[:,3],r['maps'][1]])
 alm=sky.transform(maps,w,r['theta'],r['phi']);cl=sky.spectra(alm);refcl=r['spectra']
 ell=np.arange(len(cl));mask=(ell>=2)&(refcl[:,0]>1e-8*refcl[2:,0].max())
 crossmask=mask&(refcl[:,1]>1e-8*refcl[2:,1].max())
 rms=lambda delta,ref:float(np.sqrt(np.sum(w*delta**2)/np.sum(w*ref**2)))
 metrics=dict(map_relative_rms=rms(maps[0]-r['maps'][0],r['maps'][0]),
  in_memory_relative_rms=rms(maps[0]-memory,memory),
  harmonic_relative_rms=float(np.linalg.norm(alm[0,4:]-r['alm'][0,4:])/np.linalg.norm(r['alm'][0,4:])),
  isw_max_relative=float(np.max(abs(cl[mask,0]/refcl[mask,0]-1))),
  cross_max_scaled=float(np.max(abs(cl[crossmask,2]-refcl[crossmask,2])/np.sqrt(refcl[crossmask,0]*refcl[crossmask,1]))),
  certified_ell=ell[mask].tolist(),scope='Finite diagnostic modes; cross uses independent analytic density tracer, not a second executable output')
 limits=dict(map_relative_rms=.01,in_memory_relative_rms=1e-5,harmonic_relative_rms=.01,isw_max_relative=.05,cross_max_scaled=.05)
 metrics['checks']={k:dict(value=metrics[k],limit=v,passed=metrics[k]<v) for k,v in limits.items()}
 metrics['passed']=all(c['passed'] for c in metrics['checks'].values())
 metrics['provenance']={str(f.resolve()):hashlib.sha256(f.read_bytes()).hexdigest() for f in [a.map,a.reference,a.in_memory]}
 (a.output/'metrics.json').write_text(json.dumps(metrics,indent=2));np.savez_compressed(a.output/'measured.npz',maps=maps,alm=alm,spectra=cl)
 print(json.dumps(metrics,indent=2));return 0 if metrics['passed'] else 1
if __name__=='__main__':sys.exit(main())
