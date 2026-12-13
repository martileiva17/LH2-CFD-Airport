#!/usr/bin/env python3
"""Guarda los resultados de un caso en un formato fijo, para compararlo después con otros casos
(caso sin descarga vs. con descarga vs. otras condiciones del líquido).

Uso:
    python3 guardar_resultados.py <nombre_caso>        # p. ej. P37_base_corregido
    python3 guardar_resultados.py <ruta/al/caso>
Escribe en estudiantes/proyecto_P37/resultados/<nombre_caso>/:
    series.csv        t, p_liq, p_vap [Pa] (sondas), masa total, líquido y vapor [kg, tanque completo],
                      Q exterior->acero y acero->fluido [W, tanque completo]
    perfiles_T.csv    T(z) en r ≈ R/2 para cada tiempo escrito (una columna por tiempo)
    resumen.txt       chequeos (masa, |u| máx, T máx, dp/dt) y datos del caso
    series.png, perfiles_T.png, campos_<t>.png (α, T, |U| al último tiempo)
Para comparar casos: leer los series.csv / perfiles_T.csv de cada carpeta (ver comparar_casos.py).
Lectores: cvof/paper/foamio.py.
"""
import csv, glob, os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
P37 = os.path.dirname(HERE)
CVOF = os.path.abspath(os.path.join(P37, "../../OpenFOAM/non_isobaric/multiphase/cvof"))
sys.path.insert(0, os.path.join(CVOF, "paper"))
import foamio as F
import lectura_reinicio as LR   # registros de corridas continuadas (*_0.dat)

arg = sys.argv[1]
case = arg if os.path.isdir(arg) else os.path.join(CVOF, "cases", arg)
name = os.path.basename(os.path.normpath(case))
out = os.path.join(P37, "resultados", name); os.makedirs(out, exist_ok=True)

g = F.geometry(case, "cryogen"); frac = F.wedge_fraction(g)
C = np.vstack([x["C"] for x in g]); V = np.concatenate([x["V"] for x in g])
r = np.hypot(C[:, 0], C[:, 1]); z = C[:, 2]
R = r.max()

# --- series de tiempo
h, d = LR.fo_table(case, "cryogen", "inventory", "volFieldValue.dat")
t_m, mL, mV = d[:, 0], d[:, 1] / frac, d[:, 2] / frac
pf = sorted(glob.glob(f"{case}/postProcessing/probes/cryogen/*/p"), key=lambda x: float(x.split("/")[-2]))
P = np.vstack([np.loadtxt(f, comments="#") for f in pf])
wf = LR.wall_fluxes(case)
ext = [k for k in wf if k in ("tankWall", "top", "bottom")]; inn = [k for k in wf if "cryogen" in k]
t = t_m
Qe = sum(np.interp(t, *wf[k]) for k in ext) / frac
Qf = -sum(np.interp(t, *wf[k]) for k in inn) / frac
pl, pv = np.interp(t, P[:, 0], P[:, 1]), np.interp(t, P[:, 0], P[:, 2])
evap = d[:, 6] / frac if d.shape[1] > 6 else np.zeros_like(t)     # volIntegrate(mDot): + evapora, - condensa [kg/s]
# salida (si existe la función outletFlux): caudal [kg/s] y masa acumulada que salió [kg], tanque completo
of = glob.glob(f"{case}/postProcessing/cryogen/outletFlux/*/surfaceFieldValue.dat")
if of:
    _, o = LR.fo_table(case, "cryogen", "outletFlux", "surfaceFieldValue.dat")
    to, qo = o[:, 0], o[:, 1] / frac
    cum = np.concatenate([[qo[0] * to[0]], qo[0] * to[0] + np.cumsum(0.5 * (qo[1:] + qo[:-1]) * np.diff(to))])
    m_out, q_out = np.interp(t, to, cum), np.interp(t, to, qo)
else:
    m_out = q_out = np.zeros_like(t)
with open(os.path.join(out, "series.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["t_s", "p_liq_Pa", "p_vap_Pa", "m_total_kg", "m_liq_kg", "m_vap_kg", "Q_ext_acero_W", "Q_acero_fluido_W",
                "evap_neta_kg_s", "caudal_salida_kg_s", "masa_salida_acum_kg"])
    for row in zip(t, pl, pv, mL + mV, mL, mV, Qe, Qf, evap, q_out, m_out):
        w.writerow([f"{x:.8g}" for x in row])

# --- perfiles T(z) en la columna más cercana a r = R/2, y |u| máx por tiempo escrito
ts = F.written_times(case, "cryogen", "T", fresh=0)
col = np.abs(r - np.unique(r)[np.argmin(np.abs(np.unique(r) - R / 2))]) < 1e-6
zc = z[col]; order = np.argsort(zc); zc = zc[order]
prof, umax, tmax = [], [], []
for tt in ts:
    T = F.internal_field(case, tt, "cryogen", "T", g); U = F.internal_field(case, tt, "cryogen", "U", g)
    prof.append(T[col][order]); umax.append(np.linalg.norm(U, axis=1).max()); tmax.append(T.max())
with open(os.path.join(out, "perfiles_T.csv"), "w", newline="") as f:
    w = csv.writer(f); w.writerow(["z_m"] + [f"T_K_t={float(tt):g}s" for tt in ts])
    for i, zz in enumerate(zc):
        w.writerow([f"{zz:.5f}"] + [f"{p[i]:.6f}" for p in prof])

# --- resumen
m = mL + mV
if of:   # balance con salida: m(t) - m(t0) + [m_salida(t) - m_salida(t0)] = 0, relativo a la masa que salió
    res = (m - m[0]) + (m_out - m_out[0]); drift = np.abs(res).max() / max(abs(m_out[-1] - m_out[0]), 1e-30)
else:
    drift = np.abs(m - m[0]).max() / m[0]
half = t > t.max() / 2
dpdt = np.polyfit(t[half], pv[half], 1)[0] if half.sum() > 2 else float("nan")
lines = [f"caso: {case}", f"celdas de fluido: {len(V)}; fracción de cuña {frac:.6g}; volumen {V.sum()/frac:.2f} m3",
         f"tiempos escritos: {ts[0]} .. {ts[-1]} s ({len(ts)})",
         (f"masa: {m[0]:.2f} -> {m[-1]:.2f} kg; salió {m_out[-1]-m_out[0]:.2f} kg; error del balance / masa salida = {drift:.2e} "
          if of else f"masa total: {m[0]:.2f} kg; deriva máx |dm|/m = {drift:.2e} ") + f"-> {'PASS' if drift < 1e-3 else 'FAIL'} (tol 1e-3)",
         f"evaporación neta (+) / condensación (-): {evap[0]*1e3:.4f} -> {evap[-1]*1e3:.4f} g/s",
         f"p vapor: {pv[0]:.1f} -> {pv[-1]:.1f} Pa; dp/dt (2a mitad) {dpdt:+.4g} Pa/s",
         f"Q exterior->acero al final: {Qe[-1]:.0f} W; acero->fluido: {Qf[-1]:.2f} W",
         f"|u| máx por tiempo [m/s]: " + ", ".join(f"{float(a):g}:{b:.2e}" for a, b in zip(ts, umax)),
         f"T máx del fluido al final: {tmax[-1]:.4f} K"]
open(os.path.join(out, "resumen.txt"), "w").write("\n".join(lines) + "\n")
print("\n".join(lines))

# --- figuras
fig, ax = plt.subplots(1, 3, figsize=(14, 4))
ax[0].plot(t, pv / 1e3, label="vapor"); ax[0].plot(t, pl / 1e3, label="líquido")
ax[0].set(xlabel="t [s]", ylabel="p [kPa]", title="Presión (sondas, r = R/2)"); ax[0].legend()
ax[1].plot(t, (m - m[0]) / m[0] * 1e6); ax[1].set(xlabel="t [s]", ylabel="(m − m₀)/m₀ × 10⁶", title="Deriva de masa (tol 1000)")
ax[2].plot(t, Qe / 1e3, label="exterior → acero"); ax[2].plot(t, Qf / 1e3, label="acero → fluido")
ax[2].set(xlabel="t [s]", ylabel="Q [kW] (tanque completo)", title="Calor"); ax[2].legend()
fig.suptitle(name); fig.tight_layout(); fig.savefig(os.path.join(out, "series.png"), dpi=110); plt.close(fig)

fig, ax = plt.subplots(figsize=(5, 6))
for p, tt in list(zip(prof, ts))[:: max(1, len(ts) // 6)] + [(prof[-1], ts[-1])]:
    ax.plot(p, zc, label=f"t = {float(tt):g} s")
ax.set(xlabel="T [K]", ylabel="z [m]", title=f"{name}: T(z) en r ≈ R/2"); ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(out, "perfiles_T.png"), dpi=110); plt.close(fig)

tt = ts[-1]
a = F.internal_field(case, tt, "cryogen", "alpha.liquid", g); T = F.internal_field(case, tt, "cryogen", "T", g)
U = np.linalg.norm(F.internal_field(case, tt, "cryogen", "U", g), axis=1)
fig, ax = plt.subplots(1, 3, figsize=(12, 7))
for axx, v, lab, cm in zip(ax, (a, T, U), ("α líquido", "T [K]", "|U| [m/s]"), ("Blues", "inferno", "viridis")):
    sc = axx.scatter(r, z, c=v, s=22, marker="s", cmap=cm, linewidths=0); fig.colorbar(sc, ax=axx)
    axx.set(xlabel="r [m]", ylabel="z [m]", title=f"{lab}, t = {float(tt):g} s"); axx.set_aspect("equal")
fig.suptitle(name); fig.tight_layout(); fig.savefig(os.path.join(out, f"campos_t{float(tt):g}.png"), dpi=110); plt.close(fig)
print("guardado en", out)
