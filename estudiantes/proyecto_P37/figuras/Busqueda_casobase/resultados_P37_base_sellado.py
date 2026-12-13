"""Verificación y resultados de P37_base_sellado (tanque Kang 62.5 m³, LF 0.30, sellado).
Uso: python3 resultados_P37_base_sellado.py [caso]   (por defecto cvof/cases/P37_base_sellado)
Lee postProcessing (inventory, probes, wallFluxes) y los tiempos escritos con cvof/paper/foamio.py.
Imprime los chequeos y guarda resultados_P37_base_sellado.png junto a este script."""
import glob, os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
CVOF = os.path.abspath(os.path.join(HERE, "../../../OpenFOAM/non_isobaric/multiphase/cvof"))
sys.path.insert(0, os.path.join(CVOF, "paper"))
import foamio as F

case = sys.argv[1] if len(sys.argv) > 1 else os.path.join(CVOF, "cases/P37_base_sellado")
g = F.geometry(case, "cryogen"); frac = F.wedge_fraction(g)
V = np.concatenate([x["V"] for x in g]); C = np.vstack([x["C"] for x in g])
print(f"caso {case}\n  celdas {len(V)}, fracción de cuña {frac:.6g}, volumen del tanque {V.sum()/frac:.3f} m3")

# 1) masa total (inventory: alphaRhoL + alphaRhoG, en la cuña)
h, d = F.fo_table(case, "cryogen", "inventory", "volFieldValue.dat")
t_m, m = d[:, 0], d[:, 1] + d[:, 2]
drift = (m - m[0]) / m[0]
print(f"  masa: {m[0]/frac:.2f} kg (tanque completo) a t={t_m[0]:g}; deriva máx |dm/m| = {np.abs(drift).max():.2e} "
      f"-> {'PASS' if np.abs(drift).max() < 1e-3 else 'FAIL'} (tol 1e-3)")
H_int = d[:, 3] + d[:, 4]                     # ∫ρh en la cuña [J]

# 2) presión en las sondas (líquido z=2.11 m, vapor z=9.09 m)
base = glob.glob(f"{case}/postProcessing/probes/cryogen/*/p")
tp, pp = [], []
for f in sorted(base, key=lambda x: float(x.split("/")[-2])):
    a = np.loadtxt(f, comments="#"); tp.append(a[:, 0]); pp.append(a[:, 1:])
tp = np.concatenate(tp); pp = np.vstack(pp)
dpdt = np.polyfit(tp[tp > tp.max() / 2], pp[tp > tp.max() / 2, 1], 1)[0]
print(f"  p vapor: {pp[0,1]:.1f} -> {pp[-1,1]:.1f} Pa (Δp {pp[-1,1]-pp[0,1]:+.1f} Pa); dp/dt 2a mitad {dpdt:+.3f} Pa/s "
      f"= {dpdt*3600/1e3:+.2f} kPa/h")

# 3) calor: exterior -> acero, acero -> fluido (wallHeatFlux en el sólido, + = hacia el sólido)
wf = F.wall_fluxes(case)
ext = [k for k in wf if k in ("tankWall", "top", "bottom")]
inner = [k for k in wf if "cryogen" in k]
t_q = wf[ext[0]][0]
Q_ext = sum(np.interp(t_q, *wf[k]) for k in ext) / frac
Q_fl = -sum(np.interp(t_q, *wf[k]) for k in inner) / frac
print("  calor exterior -> acero al final: " + ", ".join(f"{k} {wf[k][1][-1]/frac:.0f} W" for k in ext)
      + f"; total {Q_ext[-1]:.0f} W")
print(f"  calor acero -> fluido al final: {Q_fl[-1]:.1f} W ({100*Q_fl[-1]/Q_ext[-1]:.2f} % del exterior)")

# 4) balance de energía del fluido sellado: ΔU = Δ(∫ρh) − V Δp  vs  ∫Q_fluido dt
Vw = V.sum()
p_mean = np.interp(t_m, tp, pp[:, 1])
dU = (H_int - H_int[0]) - Vw * (p_mean - p_mean[0])
Qint = np.concatenate([[0], np.cumsum(0.5 * (Q_fl[1:] + Q_fl[:-1]) * np.diff(t_q))]) * frac
print(f"  energía fluido: ΔU {dU[-1]/frac:.1f} J  vs  ∫Q dt {np.interp(t_m[-1], t_q, Qint)/frac:.1f} J (tanque completo)")

# 5) velocidad máxima y T por tiempo escrito
ts = F.written_times(case, "cryogen", "T", fresh=0)
umax, tmax = [], []
for t in ts:
    U = F.internal_field(case, t, "cryogen", "U", g); T = F.internal_field(case, t, "cryogen", "T", g)
    umax.append(np.linalg.norm(U, axis=1).max()); tmax.append(T.max())
print("  |u|max por escritura [mm/s]: " + ", ".join(f"{float(t):g}s {1e3*u:.2f}" for t, u in zip(ts, umax)))
print(f"  T fluido máx final {tmax[-1]:.4f} K")

fig, ax = plt.subplots(2, 2, figsize=(10, 7))
ax[0, 0].plot(tp, pp[:, 1] / 1e3, label="vapor, z = 9.09 m"); ax[0, 0].plot(tp, pp[:, 0] / 1e3, label="líquido, z = 2.11 m")
ax[0, 0].set(xlabel="t [s]", ylabel="p [kPa]", title="Presión (sondas)"); ax[0, 0].legend()
ax[0, 1].plot(t_m, drift * 1e6); ax[0, 1].set(xlabel="t [s]", ylabel="(m − m₀)/m₀ × 10⁶", title="Deriva de masa total (tol: 1000 × 10⁻⁶)")
for k in ext: ax[1, 0].plot(*wf[k][0:1], wf[k][1] / frac, label=f"{k} (exterior → acero)")
ax[1, 0].plot(t_q, Q_fl, "k", label="acero → fluido")
ax[1, 0].set(xlabel="t [s]", ylabel="Q [W] (tanque completo)", title="Flujos de calor"); ax[1, 0].legend(fontsize=8)
ax[1, 1].semilogy([float(t) for t in ts], np.maximum(umax, 1e-9) , "o-")
ax[1, 1].set(xlabel="t [s]", ylabel="|u| máx [m/s]", title="Velocidad máxima en el fluido")
name = os.path.basename(os.path.normpath(case))
fig.suptitle(f"{name}: tanque Kang 62.5 m³, LF 0.30, sellado")
fig.tight_layout(); out = os.path.join(HERE, f"resultados_{name}.png"); fig.savefig(out, dpi=110)
print("  figura", out)
