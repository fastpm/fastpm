"""Frozen independent nonlinear plane run; theory calibration is a prerequisite."""
import argparse,importlib.util,json,shutil
from pathlib import Path
import numpy as np
spec=importlib.util.spec_from_file_location('fixture',Path(__file__).with_name('validate-isw-gevolution.py'));fixture=importlib.util.module_from_spec(spec);spec.loader.exec_module(fixture)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,required=True);p.add_argument('--reference',type=Path,required=True);p.add_argument('--n',type=int,choices=[32,64],required=True);p.add_argument('--step',type=float,choices=[.005,.0025],required=True);a=p.parse_args()
    assert json.loads((a.reference/'linear-batch-metrics.json').read_text())['passed']
    assert json.loads((a.root/'theory-closure.json').read_text())['passed']
    name=f'plane-n{a.n}-t{a.step:g}-r4';out=(a.root/name).resolve()
    fixture.prepare(out,a.n,a.step,epsilon=.5,initial_a=.4,requested_a=.7*np.exp(.02*np.arange(-4,5)))
    for script in ['validate-isw-gevolution.py','validate-isw-gevolution-plane.py','validate-isw-plane-theory.py']:
        shutil.copy2(Path(__file__).with_name(script),out/script)
    fixture.run(out,a.reference.resolve(),4,time_cap=600 if a.n==32 else 900)
