"""Reproduce the implemented ISW validation stages; does not validate sky maps.

python tests/validate-isw.py --mpiexec /path/to/mpiexec --output /path/to/results
First build FastPM with make. Requires numpy, scipy and matplotlib.
"""
import argparse
import datetime
import importlib.metadata
import json
from pathlib import Path
import subprocess
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--mpiexec", default="mpiexec")
    args = parser.parse_args()
    repo = Path(__file__).resolve().parents[1]
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    provenance = {
        "timestamp_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=repo, text=True).strip(),
        "diff": subprocess.check_output(["git", "diff"], cwd=repo, text=True),
        "packages": {p: importlib.metadata.version(p) for p in ("numpy", "scipy", "matplotlib")},
        "mpiexec": args.mpiexec,
        "validated_scope": "growth coefficients and linear Fourier source; not sky maps or nonlinear ISW/RS",
    }
    (output / "provenance.json").write_text(json.dumps(provenance, indent=2)+"\n")
    subprocess.run([sys.executable, str(repo/"tests/validate-isw-growth.py"),
                    "--output", str(output/"gate1")], check=True)
    mesh = output/"gate2"
    mesh.mkdir(exist_ok=True)
    for ranks in (1, 2, 4):
        with (mesh/f"mesh-{ranks}.csv").open("w") as stdout, (mesh/f"mesh-{ranks}.log").open("w") as stderr:
            subprocess.run([args.mpiexec, "-n", str(ranks), str(repo/"tests/testisw"), "--mesh-table"],
                           stdout=stdout, stderr=stderr, check=True)
    with (mesh/"slice.csv").open("w") as stdout, (mesh/"slice.log").open("w") as stderr:
        subprocess.run([str(repo/"tests/testisw"), "--mesh-slice"], stdout=stdout, stderr=stderr, check=True)
    subprocess.run([sys.executable, str(repo/"tests/plot-isw-mesh.py"), str(mesh)], check=True)
    print("Implemented source tests passed. Nonlinear source, ray integration and cosmological spectra remain unvalidated.")


if __name__ == "__main__":
    main()
