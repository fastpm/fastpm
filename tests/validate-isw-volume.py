"""CAMB missing-mode assessment and Gaussian ensemble controls; no N-body claim."""
import argparse,importlib.util,json,platform,resource,shutil,time
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline,PchipInterpolator
from scipy.integrate import simpson
from scipy.special import spherical_jn
import camb
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
s=importlib.util.spec_from_file_location('calibration',Path(__file__).with_name('validate-isw-camb.py'));calibration=importlib.util.module_from_spec(s);s.loader.exec_module(calibration)
BOXES=np.array([400,1000,2000,4000,8000,16000]);ELLS=np.arange(2,31)

def transfers(kh,t,boost):
 p=calibration.parameters(boost,boost);bg=camb.get_background(p);q=.7*kh;e=bg.get_redshift_evolution(q,np.exp(-t)-1,vars=['Weyl'],lAccuracyBoost=boost);phi=e[:,:,0]/q[:,None]**2;chi=bg.comoving_radial_distance(np.exp(-t)-1);assert np.isfinite(phi).all() and np.isfinite(chi).all();return phi,chi,str(p)

def integrands(kh,t,phi,chi,amin,sk=1,st=1):
 kh=kh[::sk];t=t[::st];nodes=np.linspace(np.log(amin),0,len(t));source=2*CubicSpline(t,phi[::sk,::st],axis=1)(nodes,1);distance=CubicSpline(t,chi[::st])(nodes);q=.7*kh;prim=2.1e-9*(q/.05)**(.965-1);rows=[]
 for ell in ELLS:
  radial=simpson(source*spherical_jn(ell,q[:,None]*distance[None,:]),x=nodes,axis=1);rows.append(4*np.pi*prim*radial**2)
 return kh,np.array(rows)

def cut_integral(logk,y,lo,hi):
 curve=PchipInterpolator(logk,y);a=max(lo,logk[0]);b=min(hi,logk[-1]);assert b>a
 value=float(curve.integrate(a,b));select=(logk>a)&(logk<b);xx=np.r_[a,logk[select],b];yy=curve(xx);direct=float(simpson(yy,x=xx));return value,direct

def ensemble(root):
 count=32768;rng=np.random.default_rng(20261217);nu=2*ELLS+1;x=rng.chisquare(nu,size=(count,len(nu)))/nu;mean=x.mean(axis=0);variance=x.var(axis=0,ddof=1);expected=2/nu;mu4=12/nu**2+48/nu**3;mean_se=np.sqrt(expected/count);var_se=np.sqrt((mu4-(count-3)/(count-1)*expected**2)/count);zmean=(mean-1)/mean_se;zvar=(variance-expected)/var_se;needed=np.ceil(2/(nu*.05**2)).astype(int);result=dict(passed=bool(np.max(abs(zmean))<5 and np.max(abs(zvar))<5),seed=20261217,realizations=count,max_mean_standard_errors=float(abs(zmean).max()),max_variance_standard_errors=float(abs(zvar).max()),ell=ELLS.tolist(),single_sky_fractional_std=np.sqrt(expected).tolist(),ensemble_count_for_5percent_mean_se=needed.tolist(),scope='Isotropic Gaussian analytic estimator control; not an N-body seed ensemble or nonlinear covariance')
 (root/'ensemble-metrics.json').write_text(json.dumps(result,indent=2));np.savez_compressed(root/'ensemble.npz',ell=ELLS,mean=mean,variance=variance,expected_variance=expected,zmean=zmean,zvariance=zvar,needed=needed)
 fig,axs=plt.subplots(1,3,figsize=(12,3.5),layout='constrained');axs[0].plot(ELLS,zmean,label='Mean');axs[0].plot(ELLS,zvar,label='Variance');axs[0].axhline(5,color='brown',ls='--');axs[0].axhline(-5,color='brown',ls='--');axs[0].set(title='Fixed-seed estimator controls',xlabel='Multipole ℓ',ylabel='Residual / analytic standard error');axs[0].legend(fontsize=8);axs[1].plot(ELLS,100*np.sqrt(expected));axs[1].set(title='Single-sky cosmic variance',xlabel='Multipole ℓ',ylabel='Fractional standard deviation [%]');axs[2].step(ELLS,needed,where='mid');axs[2].set(title='Independent Gaussian skies needed',xlabel='Multipole ℓ',ylabel='Count for5% mean-spectrum SE')
 for ax in axs:ax.grid(alpha=.2)
 fig.savefig(root/'ensemble.png',dpi=160);plt.close(fig);return result

def main(args):
 root=args.root.resolve();assert json.loads((args.projection/'projection-convergence.json').read_text())['passed'];root.mkdir(parents=True,exist_ok=False);shutil.copy2(Path(__file__).parents[1]/'docs/isw-batch-6f-plan.md',root/'frozen-plan.md');start=time.monotonic();assert camb.__version__=='2.0.5';kh=np.geomspace(1e-5,.1,2049);t=np.linspace(np.log(.5),0,1025);config=dict(camb_version=camb.__version__,kh_min=1e-5,kh_max=.1,nk=len(kh),nt=len(t),boxes_mpc_h=BOXES.tolist(),ell=ELLS.tolist(),windows=[.5,.7],h=.7,omega_m=.3,omega_b=.05,As=2.1e-9,ns=.965,standard_radiation=True,observable='Unattenuated late-time CAMB potential integral; finite-k missing-mode assessment');(root/'config.json').write_text(json.dumps(config,indent=2))
 fine,chi,params=transfers(kh,t,4);(root/'camb-params.txt').write_text(params);np.savez_compressed(root/'transfers-fine.npz',kh=kh,t=t,phi=fine,chi=chi);print('CAMB fine transfers saved',flush=True)
 coarse,cchi,cparams=transfers(kh,t,2);(root/'camb-coarse-params.txt').write_text(cparams);np.savez_compressed(root/'transfers-coarse.npz',kh=kh,t=t,phi=coarse,chi=cchi);print('CAMB accuracy-control transfers saved',flush=True);checks={};results={};plotdata={}
 for amin in [.5,.7]:
  k,y=integrands(kh,t,fine,chi,amin);cl=simpson(y,x=np.log(k),axis=1);ck,cy=integrands(kh,t,fine,chi,amin,sk=2);ctk,cty=integrands(kh,t,fine,chi,amin,st=2);ak,ay=integrands(kh,t,coarse,cchi,amin);errors=dict(k=abs(simpson(cy,x=np.log(ck),axis=1)/cl-1),time=abs(simpson(cty,x=np.log(ctk),axis=1)/cl-1),camb=abs(simpson(ay,x=np.log(ak),axis=1)/cl-1));checks.update({f'{amin}_{key}':float(value.max())<.002 for key,value in errors.items()});loss=[];closure=[];low=[];high=[];x=np.log(k)
  for i,row in enumerate(y):
   full,fd=cut_integral(x,row,x[0],x[-1]);closure.append(abs(full-fd)/cl[i]);loss.append([])
   for box in BOXES:
    retained,direct=cut_integral(x,row,np.log(2*np.pi/box),x[-1]);closure.append(abs(retained-direct)/cl[i]);loss[-1].append(1-retained/full)
   low.append(cut_integral(x,row,x[0],np.log(.0003))[0]/full);high.append(cut_integral(x,row,np.log(.05),x[-1])[0]/full)
  loss=np.array(loss);checks[f'{amin}_cutoff_integration']=bool(max(closure)<.002);checks[f'{amin}_monotonic_loss']=bool(np.all(loss>=-1e-12) and np.all(loss<=1+1e-12) and np.all(np.diff(loss,axis=1)<=1e-12));result=dict(quadrature_max={key:float(value.max()) for key,value in errors.items()},cutoff_integration_max=max(closure),missing_fraction=loss.tolist(),fraction_below_previous_kmin=low,fraction_above_previous_kmax=high,boxes_meeting_5percent_all_ell=BOXES[np.max(loss,axis=0)<.05].tolist());results[str(amin)]=result;plotdata[amin]=(loss,errors);np.savez_compressed(root/f'window-{amin}.npz',kh=k,ell=ELLS,integrand=y,cl=cl,missing_fraction=loss,boxes=BOXES,**{'error_'+key:value for key,value in errors.items()});print('Window',amin,json.dumps(result['quadrature_max']),flush=True)
  assert time.monotonic()-start<900,'Runtime cap'
 stat=ensemble(root);checks['gaussian_ensemble']=stat['passed'];rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*(1 if platform.system()=='Darwin' else 1024);checks['resources']=rss<2*1024**3 and time.monotonic()-start<900;(root/'run.json').write_text(json.dumps(dict(seconds=time.monotonic()-start,peak_rss_bytes=rss),indent=2));report=dict(passed=all(checks.values()),checks=checks,windows=results,seconds=time.monotonic()-start,peak_rss_bytes=rss,scope='Finite-k continuum linear missing-mode and analytic Gaussian sampling assessment; no nonlinear cosmological ensemble validation');(root/'assessment.json').write_text(json.dumps(report,indent=2))
 fig,axs=plt.subplots(1,2,figsize=(12,3.5),layout='constrained')
 for ax,amin in zip(axs,[.5,.7]):
  loss,errors=plotdata[amin]
  for j,box in enumerate(BOXES):ax.plot(ELLS,100*loss[:,j],label=f'L={box} Mpc/h')
  ax.axhline(5,color='brown',ls='--');ax.set(title=f'Missing large-scale power: a≥{amin}',xlabel='Multipole ℓ',ylabel='Excluded linear power [%]');ax.legend(fontsize=7,ncol=2);ax.grid(alpha=.2)
 fig.savefig(root/'missing-power.png',dpi=160);plt.close(fig)
 fig,axs=plt.subplots(1,2,figsize=(12,3.5),layout='constrained')
 for ax,amin in zip(axs,[.5,.7]):
  for key,value in plotdata[amin][1].items():ax.plot(ELLS,100*value,label=key)
  ax.axhline(.2,color='brown',ls='--');ax.set(title=f'Assessment convergence: a≥{amin}',xlabel='Multipole ℓ',ylabel='Spectrum change [%]');ax.legend();ax.grid(alpha=.2)
 fig.savefig(root/'assessment-validation.png',dpi=160);plt.close(fig);print(json.dumps({k:v for k,v in report.items() if k!='windows'},indent=2));return report['passed']
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,required=True);p.add_argument('--projection',type=Path,required=True);a=p.parse_args();raise SystemExit(0 if main(a) else 1)
