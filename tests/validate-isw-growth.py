"""Compare compiled FastPM helpers with an independent LCDM growth ODE.

Run after building tests/testisw:
  python tests/validate-isw-growth.py --output /tmp/fastpm-isw-validation
Requires numpy, scipy and matplotlib; failures return nonzero and retain plots.
This validates growth coefficients, NOT a physical mesh source or sky map.
"""
import argparse
import io
import json
from pathlib import Path
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp


def reference(a, omega):
    # d^2 D/d ln(a)^2 + [2 + d ln H/d ln a] dD/d ln a = 3 Om(a) D/2.
    def rhs(x, y):
        om = omega / (omega + (1 - omega) * np.exp(3*x))
        return [y[1], 1.5*om*y[0] - (2 - 1.5*om)*y[1]]
    initial = 1e-5
    sol = solve_ivp(rhs, (np.log(initial), 0), [initial, initial],
                    method="DOP853", rtol=2e-12, atol=2e-14, dense_output=True)
    if not sol.success:
        raise RuntimeError(sol.message)
    d, dx = sol.sol(np.log(a)) / sol.y[0, -1]
    return d/a, (dx-d)/a


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--binary", type=Path, default=Path(__file__).resolve().parent / "testisw")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    run = subprocess.run([str(args.binary.resolve()), "--table"],
                         check=True, capture_output=True, text=True)
    (args.output / "growth.csv").write_text(run.stdout)
    data = np.genfromtxt(io.StringIO(run.stdout), delimiter=",", names=True)
    assert data.size == 202 and all(np.all(np.isfinite(data[n])) for n in data.dtype.names)
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), constrained_layout=True)
    metrics = {}
    passed = True
    for omega in (1.0, 0.3):
        rows = data[data["omega_m"] == omega]
        a = rows["a"]
        phi, deriv = reference(a, omega)
        label = f"Omega_m={omega:g}"
        axes[0, 0].plot(a, rows["phi_growth"], label=label + " C")
        axes[0, 0].plot(a, phi, "--", color="black", alpha=.5)
        axes[0, 1].plot(a, rows["dphi_dloga"], label=label + " C")
        axes[0, 1].plot(a, deriv, "--", color="black", alpha=.5)
        axes[1, 0].plot(a, rows["phi_growth"]/phi-1, label=label)
        axes[1, 1].plot(a, rows["dphi_dloga"]-deriv, label=label)
        err = float(np.max(np.abs(rows["phi_growth"]/phi-1)))
        derr = np.abs(rows["dphi_dloga"] - deriv)
        source = -3*omega*deriv/(a*phi)
        source_ok = np.allclose(rows["density_source"], source, rtol=2e-5, atol=2e-8)
        ok = err < 2e-5 and bool(np.all(derr <= 2e-8 + 2e-5*np.abs(deriv))) and source_ok
        if omega == 1:
            ok = ok and np.max(np.abs(rows["dphi_dloga"])) < 2e-11 and np.all(np.abs(rows["density_source"]) < 6e-11/a)
        metrics[label] = dict(phi_max_relative_error=err,
                             derivative_max_absolute_error=float(derr.max()),
                             density_source_max_absolute_error=float(np.max(np.abs(rows["density_source"]-source))),
                             passed=bool(ok))
        passed &= bool(ok)
    titles = ["Potential growth D/a (dashed: independent ODE)",
              "d(D/a)/d ln a (dashed: independent ODE)",
              "D/a relative residual", "Derivative absolute residual"]
    for ax, title in zip(axes.flat, titles):
        ax.set(xlabel="Scale factor a", title=title)
        ax.legend(fontsize=8)
        ax.grid(alpha=.25)
    fig.savefig(args.output / "growth-validation.png", dpi=160)
    plt.close(fig)
    metrics["scope"] = "C growth coefficients only; mesh and sky maps not validated"
    metrics["passed"] = passed
    (args.output / "growth-metrics.json").write_text(json.dumps(metrics, indent=2)+"\n")
    print(json.dumps(metrics, indent=2))
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
