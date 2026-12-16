"""Plot testisw --mesh-table/--mesh-slice outputs and check MPI reproducibility.
Usage: python tests/plot-isw-mesh.py /path/to/gate2
Directory must contain mesh-{1,2,4}.csv and slice.csv from testisw.
"""
import json
from pathlib import Path
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter, FixedLocator, FuncFormatter
import numpy as np

folder = Path(sys.argv[1])
tables = [np.genfromtxt(folder/f"mesh-{r}.csv", delimiter=",", names=True) for r in (1,2,4)]
s = np.genfromtxt(folder/"slice.csv", delimiter=",", names=True)
assert all(t.size == 8 for t in tables) and s.size == 256
assert all(np.all(np.isfinite(t[n])) for t in tables for n in t.dtype.names)
base = tables[0]
mpi_error = max(float(np.max(np.abs(t["max_absolute_error"]-base["max_absolute_error"]))) for t in tables)
error = max(float(t["max_relative_error"].max()) for t in tables)
passed = error < 2e-6 and mpi_error < 1e-12
passed &= all(t["max_absolute_error"][0] == 0 and np.all(t["inplace_error"] == 0) for t in tables)
fig, axes = plt.subplots(2,2,figsize=(10,8),constrained_layout=True)
measured = s["measured"].reshape(16,16)
expected = s["expected"].reshape(16,16)
im = axes[0,0].imshow(measured, origin="lower", cmap="RdBu_r")
axes[0,0].set(title="Measured source: oblique wave, z=0", xlabel="y grid index", ylabel="x grid index")
fig.colorbar(im, ax=axes[0,0], label="2 d(Phi/c²)/d ln a")
im = axes[0,1].imshow(measured-expected, origin="lower", cmap="RdBu_r")
axes[0,1].set(title="Measured minus analytic source", xlabel="y grid index", ylabel="x grid index")
fig.colorbar(im, ax=axes[0,1])
# Three axis modes at equal k independently test orientation invariance.
for r,t in zip((1,2,4),tables):
    axes[1,0].loglog(t["k"][1:], t["max_relative_error"][1:], "o", label=f"{r} MPI ranks", alpha=.7)
axes[1,0].axhline(2e-6,color="black",ls="--",label="Acceptance")
axes[1,0].set(title="Maximum pointwise error / wave amplitude", xlabel="k [h/Mpc]", ylabel="Relative error")
axes[1,0].legend()
axis = base[[1,5,6,7]]
axes[1,1].loglog(axis["k"], axis["expected_amplitude"], "o-", label="Analytic amplitude")
axes[1,1].loglog(axis["k"], axis["expected_amplitude"]+axis["max_absolute_error"], "+", label="Amplitude + max measured error")
axes[1,1].set(title="Physical k⁻² scaling (axis modes)",xlabel="k [h/Mpc]",ylabel="Source amplitude")
axes[1,1].legend()
for ax in axes[1,:]:
    ax.xaxis.set_major_locator(FixedLocator([0.02, 0.04, 0.08, 0.12]))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:g}"))
    ax.xaxis.set_minor_formatter(NullFormatter())
fig.savefig(folder/"mesh-validation.png",dpi=160)
plt.close(fig)
metrics = dict(passed=bool(passed),max_relative_error=error,
               max_rank_difference_in_error=mpi_error,
               scope="Linear Fourier source only; particle momentum and sky maps not validated")
(folder/"mesh-metrics.json").write_text(json.dumps(metrics,indent=2)+"\n")
print(json.dumps(metrics,indent=2))
raise SystemExit(0 if passed else 1)
