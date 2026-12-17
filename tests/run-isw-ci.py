"""Bounded ISW CI controls; no CAMB, external simulator or archived data needed.

Requires a built checkout, MPI and NumPy/SciPy/Matplotlib. Fresh output only.
The full scientific campaigns remain documented separately.
"""
import argparse
import importlib.util
import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--mpiexec', required=True)
    args = parser.parse_args()
    root = args.output.resolve()
    root.mkdir(parents=True, exist_ok=False)
    repo = Path(__file__).resolve().parents[1]
    spec = importlib.util.spec_from_file_location('bundle', repo/'Examples/isw/bundle.py')
    bundle = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(bundle)
    runs = []

    def run(name, command, timeout=600):
        start = time.monotonic()
        with (root/(name+'.log')).open('w') as log:
            result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT,
                                    cwd=repo, timeout=timeout)
        runs.append(dict(name=name, command=command, returncode=result.returncode,
                         wall_seconds=time.monotonic()-start))
        (root/'runs.json').write_text(json.dumps(runs, indent=2)+'\n')
        result.check_returncode()
        print(name+': PASS', flush=True)

    for script, extra in [('source', ['--meshes', '16', '--ranks', '1', '4']),
                          ('sampler', []), ('rays', [])]:
        run(script, [sys.executable, str(repo/f'tests/validate-isw-{script}.py'),
                     '--output', str(root/script), '--mpiexec', args.mpiexec, *extra])

    # Exact null/signed integrals exercise file encoding, normalization, MPI and
    # publication independently of the manufactured Fourier/ray references.
    directions = np.eye(3)
    values = [0., 2., -2.]
    checks = []
    for index, value in enumerate(values):
        directory = root/f'constant-{index}'
        directory.mkdir()
        sources = []
        for j, a in enumerate([.5, .75, 1.]):
            name = f'source-{j:03d}.bin'
            checksum = bundle.write_array(directory/name, np.full((16,16,16), value))
            sources.append((a, name, checksum))
        bundle.write_manifest(directory, 16, 400., [0,0,0], directions, sources)
        for ranks in [1,4]:
            output = directory/f'map-r{ranks}.csv'
            run(f'constant-{index}-r{ranks}', [args.mpiexec, '-n', str(ranks),
                str(repo/'src/fastpm-isw-raytrace'), str(directory/'manifest.txt'),
                str(output), '4'], timeout=60)
            metadata, rows = bundle.read_map(output)
            error = float(np.max(abs(rows[:,3]-value*np.log(2))))
            limit = 64*np.finfo(float).eps*abs(value)*np.log(2)
            passed = (error <= limit and metadata['mpi_ranks'] == ranks
                      and metadata['Tcmb_applied'] is False)
            checks.append(dict(value=value, ranks=ranks, error=error,
                               limit=limit, passed=bool(passed)))
            (root/'constant-metrics.json').write_text(json.dumps(checks, indent=2)+'\n')
            if not passed:
                raise RuntimeError('Constant-source integral failed; evidence retained')
    run('offline-errors', [sys.executable, str(repo/'tests/validate-isw-offline-errors.py'),
        '--base', str(root/'constant-0'), '--output', str(root/'offline-errors'),
        '--mpiexec', args.mpiexec])
    (root/'summary.json').write_text(json.dumps(dict(passed=True, runs=len(runs),
        signed_null_checks=len(checks), scope='Manufactured source, analytic rays and offline integrity; not a cosmological campaign'), indent=2)+'\n')


if __name__ == '__main__':
    main()
