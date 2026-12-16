"""Final nonlinear finite-band projection accuracy and refinement evidence."""
import argparse,importlib.util,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
s=importlib.util.spec_from_file_location('r',Path(__file__).with_name('validate-isw-nonlinear-sky-reference.py'));r=importlib.util.module_from_spec(s);s.loader.exec_module(r)

def main(root):
 names=dict(mesh64='m64-q16-a128-r1',radial8='m128-q8-a128-r1',angular128='m128-q16-a128-r1',fine='m128-q16-a192-r1',mpi2='m128-q16-a192-r2',mpi4='m128-q16-a192-r4');data={k:np.load(root/v/'measured.npz') for k,v in names.items()};metrics={k:json.loads((root/v/'metrics.json').read_text()) for k,v in names.items()};ref128=np.load(root/'reference-a128.npz');ref=np.load(root/'reference-a192.npz');checks={k+'_accuracy':metrics[k]['passed'] for k in ['angular128','fine','mpi2','mpi4']};changes={}
 for label,coarse,fine,bound in [('spatial','mesh64','angular128',.01),('radial','radial8','angular128',.005)]:
  a,b=data[coarse],data[fine];mapchange=r.rms(a['clean_map']-b['clean_map'],ref128['clean_map'],ref128['weights']);harm=float(np.linalg.norm(a['alm'][0,4:]-b['alm'][0,4:])/np.linalg.norm(ref128['alm'][0,4:]));changes[label]=dict(map=mapchange,harmonic=harm);checks[label]=max(mapchange,harm)<bound
 a,b=data['angular128'],data['fine'];err,_,_=r.spectrum_errors(a['alm'],b['alm']);harm=float(np.linalg.norm(a['alm'][0,4:]-b['alm'][0,4:])/np.linalg.norm(ref['alm'][0,4:]));changes['angular']=dict(harmonic=harm,auto=err['auto'],cross=err['cross']);checks['angular']=max(harm,err['auto'],err['cross'])<.001
 for key in ['mpi2','mpi4']:
  error=float(np.max(abs(data[key]['maps'][0]-data['fine']['maps'][0]))/np.max(abs(ref['maps'][0])));changes[key]=error;checks[key]=error<1e-5
 checks['independent_reference']=json.loads((root/'reference-metrics.json').read_text())['passed'];runs=[json.loads((root/v/'run.json').read_text()) for v in names.values()];fine=metrics['fine'];result=dict(passed=all(checks.values()),checks=checks,changes=changes,final_map_rms=fine['map_rms'],final_harmonic_rms=fine['harmonic_rms'],final_auto_error=fine['spectra']['auto'],final_cross_error=fine['spectra']['cross'],certified_ell=fine['spectra']['accepted_ell'],native_seconds=sum(x['seconds'] for x in runs),peak_descendant_rss_bytes=max(x['peak_descendant_rss_bytes'] for x in runs),peak_sum_rank_rss_bytes=max(x['sum_rank_peak_rss_bytes'] for x in runs),scope='16-mode nonlinear periodic fixture; native central window≈.674–.730, ell2..30; no cosmological ensemble/all-scale sky claim.');(root/'projection-convergence.json').write_text(json.dumps(result,indent=2))
 # Matched auto/cross spectra and normalized residuals.
 ell=np.arange(2,31);cl=data['fine']['spectra'];rc=ref['spectra'];fig,axs=plt.subplots(1,3,figsize=(12,3.5),layout='constrained');factor=ell*(ell+1)/(2*np.pi)
 axs[0].plot(ell,factor*rc[2:,0],label='Independent');axs[0].plot(ell,factor*cl[2:,0],'--',label='Native full');axs[0].set(yscale='log',title='Nonlinear finite-band auto power',xlabel='Multipole ℓ',ylabel='ℓ(ℓ+1) Cℓ /2π');axs[0].legend(fontsize=8)
 axs[1].plot(ell,rc[2:,2],label='Independent');axs[1].plot(ell,cl[2:,2],'--',label='Native full');axs[1].set(title='Matched density-shell cross power',xlabel='Multipole ℓ',ylabel='Cℓ(T, density)');axs[1].legend(fontsize=8)
 axs[2].plot(ell,100*abs(cl[2:,0]-rc[2:,0])/rc[2:,0],label='Auto relative');axs[2].plot(ell,100*abs(cl[2:,2]-rc[2:,2])/np.sqrt(rc[2:,0]*rc[2:,1]),label='Cross / √(TT·dd)');axs[2].axhline(5,color='brown',ls='--');axs[2].set(title='Spectral residuals',xlabel='Multipole ℓ',ylabel='Error [%]');axs[2].legend(fontsize=8)
 for ax in axs:ax.grid(alpha=.2)
 fig.savefig(root/'spectra.png',dpi=160);plt.close(fig)
 # Native and independent maps at identical angular nodes, common color scale.
 interp=np.load(root/'interpretation-a128.npz');semi=r.clean_map(interp['semilinear_maps'][0],interp['semilinear_alm'][0],ref128['theta'],ref128['phi']);values=[ref128['clean_map'],data['angular128']['clean_map'],semi];nt=128;lon=(ref128['phi'].reshape(nt,2*nt)[0]+np.pi)%(2*np.pi)-np.pi;order=np.argsort(lon);lat=np.pi/2-ref128['theta'].reshape(nt,2*nt)[:,0];limit=max(abs(v).max() for v in values)*1e6
 fig,axs=plt.subplots(1,3,figsize=(12,3.5),subplot_kw={'projection':'mollweide'},layout='constrained')
 for ax,value,title in zip(axs,values,['Independent source','Native full momentum','Semilinear interpretation']):
  im=ax.pcolormesh(lon[order],lat,value.reshape(nt,2*nt)[:,order]*1e6,shading='auto',cmap='RdBu_r',vmin=-limit,vmax=limit);ax.set_title(title,fontsize=11);ax.grid(alpha=.2);ax.set_xticklabels([]);ax.set_yticklabels([])
 fig.colorbar(im,ax=axs,label='ΔT/T ×10⁶ (monopole/dipole removed)',orientation='horizontal',fraction=.08);fig.savefig(root/'maps.png',dpi=160);plt.close(fig)
 fig,axs=plt.subplots(1,2,figsize=(12,3.5),layout='constrained');labels=['Spatial','Radial','Angular','MPI2','MPI4'];ratios=[max(changes['spatial'].values())/.01,max(changes['radial'].values())/.005,max(changes['angular'].values())/.001,changes['mpi2']/1e-5,changes['mpi4']/1e-5];axs[0].bar(labels,ratios,color='#6b7654');axs[0].axhline(1,color='brown',ls='--');axs[0].set(title='Separated convergence',ylabel='Change / frozen bound')
 for key,label in [('mesh64','Mesh64'),('radial8','Radial8'),('angular128','Angular128'),('fine','Final')]:axs[1].plot([0,1],100*np.array([metrics[key]['map_rms'],metrics[key]['harmonic_rms']]),'o-',label=label)
 axs[1].axhline(1,color='brown',ls='--');axs[1].set_xticks([0,1],['Map','Harmonics ℓ2..30']);axs[1].set(title='Native / independent residual',ylabel='RMS error [%]');axs[1].legend(fontsize=8)
 fig.savefig(root/'projection-validation.png',dpi=160);plt.close(fig);print(json.dumps(result,indent=2));return result['passed']
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);a=p.parse_args();raise SystemExit(0 if main(a.root) else 1)
