"""Plot finite-mode validation; this script does not decide acceptance."""
import argparse,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);a=p.parse_args();root=a.root
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
final=root/'n128-t64-a256-q4-r1-b4000-w0.5';r=np.load(final/'reference.npz');m=np.load(final/'measured.npz');ell=np.arange(13)
fig,ax=plt.subplots(1,3,figsize=(12,3.5),layout='constrained')
for j,title in enumerate(['ISW auto-spectrum','Density-shell auto-spectrum','ISW × density']):
 ax[j].plot(ell[2:],r['spectra'][2:,j],color='#45392F',label='Exact Bessel reference');ax[j].plot(ell[2:],m['spectra'][2:,j],'o',ms=4,color='#A65F42',label='FastPM source + rays');ax[j].set(xlabel=r'Multipole $\ell$',title=title)
 if j<2:ax[j].set_yscale('log')
 ax[j].grid(alpha=.2)

for j in [1,2]:ax[j].axvspan(8.5,12.4,color='0.92',zorder=-1);ax[j].text(.98,.97,'Below density power floor',ha='right',va='top',transform=ax[j].transAxes,fontsize=7)
ax[0].set_ylabel('Dimensionless angular power');ax[0].legend(fontsize=8)
fig.savefig(root/'sky-spectra.png',dpi=180);plt.close(fig)
fig,ax=plt.subplots(1,3,figsize=(12,3.5),layout='constrained')
mask=(r['spectra'][:,:2]>1e-8*r['spectra'][2:,:2].max(axis=0))&(ell[:,None]>=2)
for j,label in enumerate(['ISW auto','Density auto']):
 err=abs(m['spectra'][:,j]-r['spectra'][:,j])/r['spectra'][:,j];ax[0].semilogy(ell[mask[:,j]],100*err[mask[:,j]],'o-',label=label)
cr=abs(m['spectra'][:,2]-r['spectra'][:,2])/np.sqrt(r['spectra'][:,0]*r['spectra'][:,1]);s=mask[:,0]&mask[:,1];ax[0].semilogy(ell[s],100*cr[s],'s-',label='Cross / geometric mean');ax[0].axhline(5,color='k',ls='--',label='5% bound');ax[0].set(xlabel='Multipole',ylabel='Residual (%)',title='Matched spectral accuracy');ax[0].legend(fontsize=7)
angles=[32,48,64,128,192,256];last=None
for q in angles:
 c=np.load(root/f'n128-t64-a{q}-q4-r1-b4000-w0.5'/'measured.npz')['spectra']
 if last is not None:
  vals=[(abs(c[:,i]-last[:,i])/r['spectra'][:,i])[mask[:,i]].max() for i in range(2)];vals+=[(abs(c[:,2]-last[:,2])/np.sqrt(r['spectra'][:,0]*r['spectra'][:,1]))[s].max()]
  ax[1].semilogy(q,100*max(vals),'o',color='#A65F42')
 last=c
ax[1].axhline(.1,color='k',ls='--');ax[1].set(xlabel='Polar quadrature points',ylabel='Max spectral change (%)',title='Angular refinement');ax[1].set_xticks([48,128,192,256])
for i,(key,label) in enumerate([('map_relative_rms','Pixel map'),('harmonic_relative_rms','Harmonics, ell ≥ 2')]):
 vals=json.loads((final/'metrics.json').read_text())[key];ax[2].bar(np.arange(2)+i*.3,100*np.array(vals),width=.3,label=label)
ax[2].axhline(1,color='k',ls='--',label='1% bound');ax[2].set(xticks=[.15,1.15],xticklabels=['ISW','Density'],ylabel='Relative RMS (%)',title='Map and harmonic errors');ax[2].set_yscale('log');ax[2].legend(fontsize=8)
fig.savefig(root/'sky-validation.png',dpi=180);plt.close(fig)
# Rectangular longitude/latitude display of quadrature samples, not a HEALPix map.
fig,ax=plt.subplots(1,3,figsize=(12,3.5),layout='constrained');lon=r['phi'].reshape(256,512)[0]*180/np.pi;lat=90-r['theta'].reshape(256,512)[:,0]*180/np.pi
for j,(data,title) in enumerate([(m['maps'][0],'FastPM ISW / 10⁻⁶'),(r['maps'][0],'Exact ISW / 10⁻⁶'),(m['maps'][0]-r['maps'][0],'Residual / 10⁻⁹')]):
 scale=1e9 if j==2 else 1e6;v=np.max(abs(data*scale));im=ax[j].pcolormesh(lon,lat,data.reshape(256,512)*scale,cmap='RdBu_r',vmin=-v,vmax=v,shading='auto');fig.colorbar(im,ax=ax[j],shrink=.75);ax[j].set(xlabel='Longitude (degrees)',ylabel='Latitude (degrees)',title=title)
fig.savefig(root/'sky-maps.png',dpi=180);plt.close(fig)

fig=plt.figure(figsize=(12,3.5))
for j,(data,title) in enumerate([(m['maps'][1],'FastPM density shell'),(r['maps'][1],'Exact density shell'),(m['maps'][1]-r['maps'][1],'Density residual')]):
 axis=fig.add_axes([.055+.32*j,.18,.225,.69]);cax=fig.add_axes([.29+.32*j,.27,.012,.5]);v=np.max(abs(data));im=axis.pcolormesh(lon,lat,data.reshape(256,512),cmap='RdBu_r',vmin=-v,vmax=v,shading='auto');fig.colorbar(im,cax=cax);cax.tick_params(labelsize=8);axis.set(xlabel='Longitude (degrees)',title=title)
 if j==0:axis.set_ylabel('Latitude (degrees)')
fig.savefig(root/'density-maps.png',dpi=180);plt.close(fig)
