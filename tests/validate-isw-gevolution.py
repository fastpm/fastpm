"""Optional independent gevolution linear fixture. See docs/isw-batch-6b-plan.md."""
import argparse,json,struct,subprocess,time,os,signal,re
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp

L=400.; OM=.3; EPS=.005

def growth(a):
    def rhs(t,y):
        aa=np.exp(t); om=OM/(OM+(1-OM)*aa**3)
        return [y[1],-(2-1.5*om)*y[1]+1.5*om*y[0]]
    sol=solve_ivp(rhs,(np.log(1e-4),np.log(1.1)),[1e-4,1e-4],method='DOP853',rtol=2e-12,atol=2e-14,dense_output=True)
    assert sol.success
    d,dx=sol.sol(np.log(a))/sol.sol(0)[0]
    return d,dx/d

def block(f,data):
    f.write(struct.pack('<I',len(data)));f.write(data);f.write(struct.pack('<I',len(data)))

def read_gadget(path):
    with Path(path).open('rb') as f:
        def get():
            size=struct.unpack('<I',f.read(4))[0];data=f.read(size)
            assert len(data)==size and struct.unpack('<I',f.read(4))[0]==size
            return data
        hdr=get();assert len(hdr)==256
        n=sum(struct.unpack_from('<6I',hdr,0));a=struct.unpack_from('<d',hdr,72)[0]
        box=struct.unpack_from('<d',hdr,128)[0]
        pos=np.frombuffer(get(),dtype='<f4').reshape(n,3).astype(float)*.001
        vel=np.frombuffer(get(),dtype='<f4').reshape(n,3).astype(float)*np.sqrt(a)
        ids=np.frombuffer(get(),dtype='<u8');assert len(ids)==n and len(np.unique(ids))==n
        assert f.read()==b''
    return a,box*.001,pos,vel,ids

def prepare(root,n,step,epsilon=EPS,initial_a=.1,requested_a=None):
    root.mkdir(parents=True,exist_ok=False);a=initial_a;d,f=growth(a)
    if requested_a is None:requested_a=[.1,.2,.5,1.]
    q=np.stack(np.meshgrid(*([(np.arange(n)+.5)*L/n]*3),indexing='ij'),axis=-1).reshape(-1,3)
    disp=-epsilon*d*np.sin(2*np.pi*q[:,0]/L)/(2*np.pi/L)
    x=q.copy();x[:,0]+=disp;v=np.zeros_like(x);v[:,0]=a*100*np.sqrt(OM/a**3+1-OM)*f*disp
    hdr=bytearray(256);npcl=n**3
    struct.pack_into('<6I',hdr,0,0,npcl,0,0,0,0)
    struct.pack_into('<6d',hdr,24,0,OM*2.77459457e11*L**3/npcl/1e10,0,0,0,0)
    struct.pack_into('<2d',hdr,72,a,1/a-1);struct.pack_into('<6I',hdr,96,0,npcl,0,0,0,0)
    struct.pack_into('<2i',hdr,120,0,1);struct.pack_into('<4d',hdr,128,L*1000,OM,1-OM,.7)
    with (root/'ic.dat').open('wb') as out:
        for data in [bytes(hdr),(x*1000).astype('<f4').tobytes(),(v/np.sqrt(a)).astype('<f4').tobytes(),np.arange(1,npcl+1,dtype='<u8').tobytes()]:block(out,data)
    aa,box,xx,vv,ids=read_gadget(root/'ic.dat')
    checks=dict(a=aa==a,box=box==L,position_max_absolute=float(np.max(abs(xx-x))),velocity_max_absolute=float(np.max(abs(vv-v))),ids=bool(np.array_equal(ids,np.arange(1,npcl+1))))
    assert checks['a'] and checks['box'] and checks['ids'] and checks['position_max_absolute']<2e-5 and checks['velocity_max_absolute']<max(2e-5,2*np.finfo(np.float32).eps*np.max(abs(v)))
    (root/'ic-roundtrip.json').write_text(json.dumps(checks,indent=2))
    config=dict(n=n,step=step,L=L,omega_m=OM,h=.7,epsilon=epsilon,initial_a=a,requested_a=list(requested_a))
    (root/'config.json').write_text(json.dumps(config,indent=2))
    (root/'settings.ini').write_text(f'''IC generator = read from disk
particle file = {root/'ic.dat'}
baryon treatment = ignore
h = .7
Omega_b = 0
Omega_cdm = .3
T_cmb = 0
N_ur = 0
initial redshift = {1/a-1:.17g}
boxsize = {L}
Ngrid = {n}
Courant factor = 48
time step limit = {step}
gravity theory = Newton
output path = {root}/
generic file base = reference
snapshot file base = snap
snapshot redshifts = {','.join(format(1/aa-1,'.17g') for aa in requested_a)}
snapshot outputs = rhoN,psiN,phi,Gadget2
''')

def run(root,reference,ranks,time_cap=600):
    cmd=[str(reference/'env/bin/mpiexec'),'-n',str(ranks),str(reference/'gevolution/gevolution'),'-s',str(root/'settings.ini'),'-n',str(2 if ranks==4 else ranks),'-m',str(2 if ranks==4 else 1)]
    start=time.monotonic();peak=0;reason=None
    with (root/'run.log').open('w') as log:
        proc=subprocess.Popen(cmd,stdout=log,stderr=log,start_new_session=True)
        while proc.poll() is None:
            rows=[tuple(map(int,row.split())) for row in subprocess.check_output(['ps','-axo','pid=,ppid=,rss='],text=True).splitlines()];desc={proc.pid}
            while True:
                expanded=desc|{pid for pid,parent,rss in rows if parent in desc}
                if expanded==desc:break
                desc=expanded
            rss=sum(rss*1024 for pid,parent,rss in rows if pid in desc);peak=max(peak,rss)
            if rss>4*1024**3 or time.monotonic()-start>time_cap:
                reason='resource cap';os.killpg(proc.pid,signal.SIGTERM);proc.wait(timeout=20);break
            time.sleep(.5)
    result=dict(command=cmd,seconds=time.monotonic()-start,peak_descendant_rss_bytes=peak,returncode=proc.returncode,cap_stop=reason,time_cap_seconds=time_cap)
    (root/'run.json').write_text(json.dumps(result,indent=2));print(json.dumps(result),flush=True)
    assert proc.returncode==0 and reason is None

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);p.add_argument('--reference',type=Path,required=True);p.add_argument('--n',type=int,choices=[32,64],default=32);p.add_argument('--step',type=float,default=.02);p.add_argument('--ranks',type=int,choices=[4],default=4);a=p.parse_args()
    prepare(a.output.resolve(),a.n,a.step);run(a.output.resolve(),a.reference.resolve(),a.ranks)
