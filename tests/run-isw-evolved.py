"""Run one bounded gate-3c diagnostic and archive its inputs; not a gate-pass declaration."""
import argparse,json,re,shutil,subprocess,sys,time
from pathlib import Path
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--output',type=Path,required=True);p.add_argument('--mpiexec',required=True)
p.add_argument('--particles',type=int,default=32);p.add_argument('--mesh',type=int,default=64);p.add_argument('--steps',type=int,default=160);p.add_argument('--ranks',type=int,default=1);p.add_argument('--norm',type=float,default=10000)
a=p.parse_args()
if a.particles not in [16,32,64] or a.mesh not in [16,32,64,128] or a.steps not in [40,80,160,320,640] or a.ranks not in [1,2,4] or not 0<a.norm<=1e8:p.error('Outside bounded diagnostic configurations')
root=a.output.resolve();root.mkdir(parents=True,exist_ok=False);repo=Path(__file__).resolve().parents[1]
(root/'config.json').write_text(json.dumps(vars(a),default=str,indent=2))
for name in ['testiswevolved.c','validate-isw-evolved.py','run-isw-evolved.py']:
 shutil.copy2(repo/'tests'/name,root/name)
(root/'revision.txt').write_text(subprocess.check_output(['git','rev-parse','HEAD'],cwd=repo,text=True));(root/'working.diff').write_text(subprocess.check_output(['git','diff'],cwd=repo,text=True))
cmd=[a.mpiexec,'-n',str(a.ranks),str(repo/'tests/testiswevolved'),str(a.particles),str(a.mesh),str(a.steps),str(root/'fields.bin'),str(a.norm)]
(root/'command.json').write_text(json.dumps(cmd,indent=2));t=time.monotonic()
with (root/'stdout.log').open('w') as stdout,(root/'stderr.log').open('w') as stderr:run=subprocess.run(cmd,stdout=stdout,stderr=stderr,timeout=600)
record=dict(returncode=run.returncode,seconds=time.monotonic()-t);(root/'run.json').write_text(json.dumps(record,indent=2));run.check_returncode()
rss=re.search(r'sum_rank_peak_rss_bytes=(\d+)',(root/'stderr.log').read_text());assert rss and int(rss[1])<2*1024**3,'Missing RSS or memory budget exceeded'
record['sum_rank_peak_rss_bytes']=int(rss[1]);(root/'run.json').write_text(json.dumps(record,indent=2))
subprocess.run([sys.executable,str(repo/'tests/validate-isw-evolved.py'),str(root),'--mesh',str(a.mesh)],check=True)
