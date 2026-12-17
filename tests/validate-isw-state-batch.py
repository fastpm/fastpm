"""Run gate 3a in a fresh evidence directory; stops at every failed subgate.
Build testiswstate first. Requires numpy/scipy; use mpiexec with local MPI access.
"""
import argparse,json,re,shutil,subprocess,sys,time
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);p.add_argument('--mpiexec',required=True);a=p.parse_args()
out=a.output.resolve();out.mkdir(parents=True,exist_ok=False);repo=Path(__file__).resolve().parents[1]
records=[];start=time.monotonic()
def check(script,*args):subprocess.run([sys.executable,str(repo/'tests'/script),*map(str,args)],check=True)
def run(mode,ranks):
 remaining=1800-(time.monotonic()-start)
 if remaining<=0:raise RuntimeError('30 minute experiment limit reached')
 stem=f'{mode}-{ranks}';cmd=[a.mpiexec,'-n',str(ranks),str(repo/'tests/testiswstate')]+([] if mode=='state' else ['--'+mode])
 t=time.monotonic()
 with (out/(stem+'.csv')).open('w') as stdout,(out/(stem+'.log')).open('w') as stderr:
  proc=subprocess.run(cmd,stdout=stdout,stderr=stderr,timeout=min(remaining,120))
 log=(out/(stem+'.log')).read_text();m=re.search(r'sum_rank_peak_rss_bytes=(\d+)',log)
 rec=dict(command=cmd,wall_seconds=time.monotonic()-t,returncode=proc.returncode,sum_rank_peak_rss_bytes=int(m[1]) if m else None);records.append(rec)
 (out/'runs.json').write_text(json.dumps(records,indent=2))
 proc.check_returncode()
 assert m and int(m[1])<=2*1024**3,'Memory measurement absent or exceeds budget'
 assert sum(f.stat().st_size for f in out.rglob('*') if f.is_file())<=500*1024**2,'Evidence budget exceeded'
# Pin all relevant sources and config before the first experiment.
source=out/'source';source.mkdir()
for rel in ['api/fastpm/isw.h','libfastpm/isw.c','tests/testiswstate.c','tests/Makefile','Makefile.local']:
 dest=source/rel;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(repo/rel,dest)
for src in (repo/'tests').glob('*isw*.py'):shutil.copy2(src,source/src.name)
(out/'revision.txt').write_text(subprocess.check_output(['git','rev-parse','HEAD'],cwd=repo,text=True))
(out/'tracked.diff').write_text(subprocess.check_output(['git','diff'],cwd=repo,text=True))
(out/'packages.txt').write_text(subprocess.check_output([sys.executable,'-m','pip','freeze'],text=True))
for ranks in (1,2,4):
 run('state',ranks);check('validate-isw-state.py',out/f'state-{ranks}.csv')
for ranks in (1,2,4):
 run('paint',ranks);check('validate-isw-paint.py',out)
for ranks in (1,2,4):
 run('evolve-off',ranks);run('evolve-on',ranks);check('validate-isw-evolve.py',out)
(out/'summary.json').write_text(json.dumps(dict(passed=True,scope='Gate 3a ordinary PM state, CIC and noninterference only',wall_seconds=time.monotonic()-start,peak_sum_rank_rss_bytes=max(r['sum_rank_peak_rss_bytes'] for r in records)),indent=2))
