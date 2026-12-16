"""Validate and plot the supplied analytic example against independent theory.

Requires the full checkout (tests/validate-isw-sky.py), NumPy, SciPy, Matplotlib.
This does not validate arbitrary source bundles or nonlinear simulations.
"""
import argparse,importlib.util,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from bundle import read_map
s=importlib.util.spec_from_file_location('sky',Path(__file__).resolve().parents[2]/'tests/validate-isw-sky.py')
sky=importlib.util.module_from_spec(s);s.loader.exec_module(sky)
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--bundle',type=Path,required=True);p.add_argument('--map',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
a.output.mkdir(parents=True,exist_ok=False);meta,rows=read_map(a.map);config=json.loads((a.bundle/'example.json').read_text());q=np.load(a.bundle/'quadrature.npz')
assert np.array_equal(config['modes'],sky.MODES) and np.array_equal(config['coefficients'],sky.COEFF)
assert meta['mesh']==config['mesh'] and meta['window']==[config['amin'],1]
dirs,w,theta,phi=sky.angular(config['theta']);assert np.allclose(rows[:,:3],dirs,rtol=0,atol=1e-15)
ref,refmap=sky.reference(config['amin'],256,dirs);coarse,_=sky.reference(config['amin'],128,np.empty((0,3)))
maps=np.array([rows[:,3],refmap[1]]);alm=sky.transform(maps,w,theta,phi);cl=sky.spectra(alm);rc=sky.spectra(ref);cc=sky.spectra(coarse);ell=np.arange(13);mask=(ell>=2)&(rc[:,0]>1e-8*rc[2:,0].max())
metrics=dict(map_rms=float(np.sqrt(np.sum(w*(maps[0]-refmap[0])**2)/np.sum(w*refmap[0]**2))),harmonic_rms=float(np.linalg.norm(alm[0,4:]-ref[0,4:])/np.linalg.norm(ref[0,4:])),spectrum_max=float(np.max(abs(cl[mask,0]/rc[mask,0]-1))),reference_quadrature=float(np.max(abs(cc[mask,0]/rc[mask,0]-1))))
metrics['passed']=metrics['map_rms']<.01 and metrics['harmonic_rms']<.01 and metrics['spectrum_max']<.05 and metrics['reference_quadrature']<.001
(a.output/'metrics.json').write_text(json.dumps(metrics,indent=2));np.savez_compressed(a.output/'theory.npz',maps=refmap,alm=ref,spectra=rc)
fig,axes=plt.subplots(1,3,figsize=(12,3.5));n=config['theta']
for ax,data,title in zip(axes[:2],[maps[0],maps[0]-refmap[0]],['Offline ISW: ΔT/T','Offline − independent theory']):
 im=ax.imshow(data.reshape(n,2*n),origin='lower',extent=[0,360,-1,1],aspect='auto',cmap='RdBu_r');ax.set(title=title,xlabel='Azimuth [deg]',ylabel='cos θ');fig.colorbar(im,ax=ax,shrink=.7)
axes[2].semilogy(ell[mask],rc[mask,0],'o-',label='Exact Bessel');axes[2].semilogy(ell[mask],cl[mask,0],'x--',label='Offline');axes[2].set(xlabel='Multipole ℓ',ylabel='Dimensionless Cℓ',title='Finite-mode diagnostic spectrum');axes[2].legend(fontsize=8);fig.tight_layout();fig.savefig(a.output/'validation.png',dpi=180);plt.close(fig)
print(json.dumps(metrics,indent=2));raise SystemExit(0 if metrics['passed'] else 1)
