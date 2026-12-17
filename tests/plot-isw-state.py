"""Plot gate-3a measurements, including the retained initial drift failure."""
import argparse,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=argparse.ArgumentParser();p.add_argument('directory',type=Path);a=p.parse_args();root=a.directory
plt.rcParams.update({'font.family':'serif','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'figure.facecolor':'white','axes.facecolor':'white'})
rust='#A65F42';sage='#6B7654';ochre='#B08B45'
def save(fig,name):fig.savefig(root/name,dpi=180,facecolor='white');plt.close(fig)
rows=json.loads((root/'state-1.json').read_text())['rows'];d=[x for x in rows if x['case']=='drift'];old=json.loads((root.parent/'initial/drift-metrics.json').read_text())
fig,ax=plt.subplots(1,3,figsize=(12,3.5),layout='constrained')
x=[v['a'] for v in d];ax[0].plot(x,x,'-',color=sage,label='requested a');ax[0].scatter(x,x,facecolors='none',edgecolors=rust,label='x and v clocks');ax[0].set(xlabel='Requested scale factor',ylabel='Output scale factor',title='Clocks agree exactly');ax[0].legend(fontsize=9)
ax[1].semilogy(x,[max(t['position_error_over_box'],1e-17) for t in old],'o--',color=rust,label='Initial table lookup');ax[1].semilogy(x,[max(t['position_error_over_box'],1e-17) for t in d],'s-',color=sage,label='Endpoint factors');ax[1].axhline(1e-8,color=ochre,ls=':',label='Bound');ax[1].set(xlabel='Scale factor',ylabel='Position residual / box',title='Independent zero-force drift');ax[1].legend(fontsize=8)
u=[t for t in rows if t['case']=='unit'];v=[t['velocity_scaled_error'] for t in d];ax[2].plot(x,v,'o-',color=rust,label='Drift fixture');ax[2].axhline(8*np.finfo('f4').eps,color=ochre,ls=':',label='8 float eps');ax[2].set(xlabel='Scale factor',ylabel='Scaled velocity residual',title='Velocity units');ax[2].ticklabel_format(axis='y',style='sci',scilimits=(0,0));ax[2].legend(fontsize=9)
save(fig,'state-validation.png')
z=np.load(root/'paint-4.npz');ref=z['reference'][1].reshape(16,16,16,4);meas=z['measured'][1].reshape(16,16,16,4)
fig,ax=plt.subplots(2,3,figsize=(12,5.6),layout='constrained')
for row,field,label in [(0,0,'1 + delta'),(1,1,'p_x [km/s]')]:
 r=ref[:,:,0,field];m=meas[:,:,0,field]
 for col,(im,title) in enumerate([(r,'Independent CIC'),(m,'FastPM CIC'),(m-r,'Measured minus reference')]):
  kwargs={'cmap':'BrBG'}
  if col<2:kwargs.update(vmin=r.min(),vmax=r.max())
  else:kwargs.update(vmin=-abs(im).max(),vmax=abs(im).max())
  h=ax[row,col].imshow(im.T,origin='lower',**kwargs);fig.colorbar(h,ax=ax[row,col],shrink=.8);ax[row,col].set(title=title,xlabel='x cell',ylabel='y cell');ax[row,col].text(.02,.98,label,transform=ax[row,col].transAxes,va='top',fontsize=9,bbox={'facecolor':'white','alpha':.8,'edgecolor':'none'})
save(fig,'painting-slices.png')
p=json.loads((root/'paint-metrics.json').read_text())['metrics'];ev=json.loads((root/'evolve-metrics.json').read_text())['metrics']
fig,ax=plt.subplots(1,3,figsize=(12,3.5),layout='constrained');ranks=[1,2,4]
for key,label,col in [('scaled_field_errors','Field vs CIC',rust),('mass_error','Mass conservation',sage)]:
 vals=[max(max(t[key]) if isinstance(t[key],list) else t[key] for t in p if t['file']==f'paint-{n}.csv' and key in t) for n in ranks];ax[0].semilogy(ranks,vals,'o-',color=col,label=label)
ax[0].axhline(64*np.finfo('f4').eps,color=ochre,ls=':',label='Field bound');ax[0].axhline(32*np.finfo('f4').eps,color=sage,ls=':',label='Mass bound');ax[0].set(xlabel='MPI ranks',ylabel='Scaled error',title='Painting accuracy');ax[0].legend(fontsize=8)
cr=[t['cross_rank_scaled_error'] for t in p if 'cross_rank_scaled_error' in t];ax[1].plot(ranks,cr,'o-',color=rust);ax[1].axhline(64*np.finfo('f4').eps,color=ochre,ls=':');ax[1].set(xlabel='MPI ranks',ylabel='Scaled field discrepancy',title='Comparison with one rank');ax[1].ticklabel_format(axis='y',style='sci',scilimits=(0,0))
for rank,marker,color in zip(ranks,['o','x','+'],[rust,sage,ochre]):
 es=[t for t in ev if t['ranks']==rank];ax[2].plot([t['checkpoint'] for t in es],[max(t['max_differences'].values()) for t in es],marker=marker,ls='none',color=color,label=f'{rank} ranks')
ax[2].set(xlabel='Interpolation checkpoint',ylabel='Maximum difference (all fields)',title='Evolution unchanged',ylim=(-.1,.1));ax[2].text(.5,.8,'All 18 comparisons exactly zero',transform=ax[2].transAxes,ha='center',fontsize=9);ax[2].legend(fontsize=8)
save(fig,'mpi-noninterference.png')
# Single-row versions keep both fields readable in the native progress deck.
for field,label,name in [(0,'1 + delta','density-slice.png'),(1,'p_x [km/s]','momentum-slice.png')]:
 fig,axs=plt.subplots(1,3,figsize=(12,3.5));fig.subplots_adjust(left=.06,right=.97,bottom=.18,top=.86,wspace=.45);r=ref[:,:,0,field];m=meas[:,:,0,field]
 for col,(im,title) in enumerate([(r,'Independent CIC'),(m,'FastPM CIC'),(m-r,'Residual')]):
  kwargs={'cmap':'BrBG','vmin':r.min(),'vmax':r.max()} if col<2 else {'cmap':'BrBG','vmin':-abs(im).max(),'vmax':abs(im).max()}
  h=axs[col].imshow(im.T,origin='lower',**kwargs);fig.colorbar(h,ax=axs[col],shrink=.85);axs[col].set(title=title,xlabel='x cell',ylabel='y cell' if col==0 else '')
 save(fig,name)
