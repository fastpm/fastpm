"""Independent fixed-Eulerian potential differences for gate 3c.
No FastPM growth/source helper is used. Saved binary ordering is checked against logs.
"""
import argparse,json,re
from pathlib import Path
import numpy as np
p=argparse.ArgumentParser();p.add_argument('directory',type=Path);p.add_argument('--mesh',type=int,required=True);args=p.parse_args();root=args.directory;n=args.mesh
log=(root/'stderr.log').read_text();samples=[int(j) for j in re.findall(r'SAMPLE (\d+)',log)]
assert samples==list(range(9)),samples
raw=np.fromfile(root/'fields.bin',dtype=np.float64).reshape(9,2,n,n,n)
a=.7*np.exp(np.arange(-4,5)*.005)
d=np.fft.rfftn(raw[:,0],axes=(1,2,3))/n**3;s=np.fft.rfftn(raw[4,1])/n**3
k=np.fft.fftfreq(n)*n;kz=np.fft.rfftfreq(n)*n
m2=k[:,None,None]**2+k[None,:,None]**2+kz[None,None,:]**2;k2=m2*(2*np.pi/400)**2
inv=np.zeros_like(k2);np.divide(1,k2,out=inv,where=k2>0)
psi=-1.5*.3/(2997.92458**2)*d/a[:,None,None,None]*inv
fd=np.array([(psi[4+j]-psi[4-j])/(j*.005) for j in [4,2,1]])
w=np.ones_like(k2)*2;w[:,:,0]=1;w[:,:,-1]=1
mask=(m2>0)&(m2<=4)
def metrics(x,y,sel):
 ww=w[sel];xx=x[sel];yy=y[sel];power=lambda z:np.sum(ww*abs(z[sel])**2)
 den=power(y);px=power(x);cross=np.sum(ww*(xx*yy.conj()).real)
 return dict(relative_rms=float(np.sqrt(power(x-y)/den)),correlation=float(cross/np.sqrt(px*den)),power_ratio=float(px/den))
rows=[dict(h=h,**metrics(s,f,mask)) for h,f in zip([.02,.01,.005],fd)]
temporal=metrics(fd[1],fd[2],mask)['relative_rms']
shells=[]
for b in range(1,n//2):
 sel=(np.sqrt(m2)>=b-.5)&(np.sqrt(m2)<b+.5)
 if not np.any(sel):continue
 mm=metrics(s,fd[-1],sel);shells.append(dict(mode=b,k=b*2*np.pi/400,source_power=float(np.sum(w[sel]*abs(s[sel])**2)/w[sel].sum()),fd_power=float(np.sum(w[sel]*abs(fd[-1][sel])**2)/w[sel].sum()),**mm))
result=dict(mesh=n,low_k_max=.031415926535897934,fd_comparisons=rows,temporal_reference_change=temporal,local_accuracy_pass=rows[-1]['relative_rms']<.05 and rows[-1]['correlation']>.99 and temporal<.01,scope='Single-run diagnostic; mesh/solver/particle/MPI convergence still required',shells=shells)
(root/'metrics.json').write_text(json.dumps(result,indent=2));np.savez_compressed(root/'spectra.npz',source=s,fd=fd,density=d[4],m2=m2)
print(json.dumps({k:v for k,v in result.items() if k!='shells'},indent=2))
