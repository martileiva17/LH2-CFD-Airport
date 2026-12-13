"""Campos de P37_base (alpha, T, |U|, p) en el plano r-z de la cuña, a t = 0 y al último tiempo escrito.
Uso: python3 campos_P37_base.py [caso]   (por defecto cvof/cases/P37_base). Lectores: cvof/paper/foamio.py."""
import os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "../../.."))
CVOF = os.path.join(REPO, "OpenFOAM/non_isobaric/multiphase/cvof")
sys.path.insert(0, os.path.join(CVOF, "paper"))
import foamio as F

case = sys.argv[1] if len(sys.argv) > 1 else os.path.join(CVOF, "cases/P37_base")
ts = F.written_times(case, "cryogen", "T", fresh=0)
times = [ts[0], ts[-1]] if len(ts) > 1 else ts
g = F.geometry(case, "cryogen"); C = np.vstack([x["C"] for x in g])
r = np.hypot(C[:, 0], C[:, 1]); z = C[:, 2]
gs = F.geometry(case, "solid"); Cs = np.vstack([x["C"] for x in gs])
rs = np.hypot(Cs[:, 0], Cs[:, 1]); zs = Cs[:, 2]

campos = [("alpha.liquid", "α líquido", "Blues", None),
          ("T", "T [K]", "inferno", None),
          ("U", "|U| [m/s]", "viridis", "log"),
          ("p", "p [kPa]", "coolwarm", None)]
fig, axs = plt.subplots(len(times), len(campos), figsize=(3.2 * len(campos), 7 * len(times)), squeeze=False)
for i, t in enumerate(times):
    for j, (name, lab, cmap, scale) in enumerate(campos):
        ax = axs[i, j]
        v = F.internal_field(case, t, "cryogen", name, g)
        if name == "U": v = np.linalg.norm(v, axis=1) + 1e-6
        if name == "p": v = v / 1e3
        norm = matplotlib.colors.LogNorm(vmin=1e-4, vmax=max(v.max(), 1e-3)) if scale == "log" else None
        sc = ax.scatter(r, z, c=v, s=14, marker="s", cmap=cmap, norm=norm, linewidths=0)
        if name == "T":
            Ts = F.internal_field(case, t, "solid", "T", gs)
            ax.scatter(rs, zs, c=Ts, s=14, marker="s", cmap=cmap, linewidths=0,
                       vmin=min(v.min(), Ts.min()), vmax=max(v.max(), Ts.max()))
        fig.colorbar(sc, ax=ax, shrink=0.8)
        ax.set_title(f"{lab}\nt = {float(t):.4g} s  (max {v.max():.4g})", fontsize=9)
        ax.set_xlabel("r [m]"); ax.set_ylabel("z [m]")
        ax.set_xlim(0, 1.25); ax.set_ylim(0, 14.05)
fig.suptitle(os.path.basename(os.path.normpath(case)) + ": plano r-z de la cuña (fluido; T incluye la pared)")
fig.tight_layout()
out = os.path.join(HERE, "campos_" + os.path.basename(os.path.normpath(case)) + ".png")
fig.savefig(out, dpi=110); print(out, "tiempos:", times)
