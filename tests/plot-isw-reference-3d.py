"""Spatial interpretation of the accepted3D band; no high-k source claim."""
import argparse,importlib.util
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
s=importlib.util.spec_from_file_location('runner',Path(__file__).with_name('validate-isw-reference-3d-source.py'));r=importlib.util.module_from_spec(s);s.loader.exec_module(r)
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);args=p.parse_args();folder=args.root/'fastpm-p64-m128-t0.0025-r1';a,L,fields=r.base.read_fields(folder/'fields-004.bin');m=np.load(folder/'source-modes.npz');n=fields.shape[-1];xx,yy=np.meshgrid(np.arange(n)*L/n,np.arange(n)*L/n,indexing='ij');z=L/2;phase=2*np.pi/L*(xx[...,None]*m['modes'][:,0]+yy[...,None]*m['modes'][:,1]+z*m['modes'][:,2]);full=np.real(np.exp(1j*phase)@m['source'][2]);semi=np.real(np.exp(1j*phase)@m['semilinear'][2])
 reference=args.root/'3d-n64-t0.0025-r4';path=sorted(reference.glob('snap*_cdm'))[4];aa,LL,pos,vel,ids=r.fixture.read_gadget(path);assert aa==a and LL==L;import re,json
 cfg=json.loads((reference/'config.json').read_text());bg=np.loadtxt(reference/'reference_background.dat');cycles=[int(x) for x in re.findall(r'writing snapshot.*?\(cycle (\d+)\)',(reference/'run.log').read_text())];prev=bg[bg[:,0]==cycles[4]-1,2][0];dt=min(48/64,cfg['step']/(prev*np.sqrt(.3/prev**3+.7)*L/2997.92458));vel=r.linear.synchronized_velocity(pos,vel,r.linear.field(str(path)[:-4]+'_phi.h5'),dt);paint=r.base.cic(pos,vel,64,L);rho=1+paint[0,:,:,32];v=np.divide(paint[1:3,:,:,32],rho[None,:,:],out=np.zeros_like(paint[1:3,:,:,32]),where=rho[None,:,:]>1e-8);vx,vy=np.meshgrid(np.arange(64)*L/64,np.arange(64)*L/64,indexing='ij')
 fig,axs=plt.subplots(1,3,figsize=(12,3.5),layout='constrained');im=axs[0].imshow((rho-1).T,origin='lower',extent=(0,L,0,L),cmap='RdBu_r');skip=(slice(None,None,6),slice(None,None,6));axs[0].quiver(vx[skip],vy[skip],v[0][skip],v[1][skip],color='.2',alpha=.65,angles='xy',scale_units='xy',scale=150);fig.colorbar(im,ax=axs[0],label='Density contrast');axs[0].set_title('Density and physical velocity')
 limit=max(abs(full).max(),abs(semi).max())*1e5
 for ax,value,title in zip(axs[1:],[full,semi],['Full momentum','Semilinear']):
  im=ax.imshow(value.T*1e5,origin='lower',extent=(0,L,0,L),cmap='RdBu_r',vmin=-limit,vmax=limit);fig.colorbar(im,ax=ax,label='Source ×10⁵');ax.set_title(title+' source: fixed band')
 for ax in axs:ax.title.set_fontsize(11);ax.set(xlabel='x [Mpc/h]',ylabel='y [Mpc/h]')
 fig.savefig(args.root/'spatial-interpretation.png',dpi=160);plt.close(fig)
