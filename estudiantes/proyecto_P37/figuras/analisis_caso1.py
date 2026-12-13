#!/usr/bin/env python3
"""Análisis del CASO 1 (P37): tanque de 3508 m³, para-H₂ a 1.2 bar, líquido a 20 K, 0.1 %/día,
SIN descarga frente a CON descarga (2.312 kg/s por el fondo). Opcional: la corrida corta con la salida real de 4".

Uso:  python3 analisis_caso1.py [sin=P37_c1_sin_descarga] [con=P37_c1_descarga] [4in=P37_c1_descarga_4in]
Escribe en estudiantes/proyecto_P37/resultados/caso1/ (figuras y resumen.txt). Cada figura se describe en
el informe (informe_caso1.md). Lectores: cvof/paper/foamio.py; propiedades de referencia: CoolProp (para-H₂).

Figuras:
  1_presion.png            p(t) del vapor (sonda r=R/2, z=24.85 m) y del líquido (z=11.78 m), ambos casos,
                           con el modelo a mano del ullage (adiabático γ=5/3, isentrópico real, isotérmico)
  2_masa.png               masa de líquido y vapor, masa que salió y residuo del balance de masa
  3_perfiles_T.png         T(z) del líquido (completo) y del vapor (zoom) en r ≈ R/2, varios tiempos, ambos casos
  4_campos_fondo.png       T y |U| cerca del fondo (r < 2 m, z < 2 m), último tiempo, ambos casos (+4")
  5_campos_interfase.png   T y |U| cerca de la interfase (z_int ± 1.2 m), último tiempo, ambos casos
  6_evaporacion.png        tasa neta de evaporación (+) / condensación (−) [g/s], ambos casos
"""
import glob, math, os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import CoolProp.CoolProp as CP

HERE = os.path.dirname(os.path.abspath(__file__))
P37 = os.path.dirname(HERE)
CVOF = os.path.abspath(os.path.join(P37, "../../OpenFOAM/non_isobaric/multiphase/cvof"))
sys.path.insert(0, os.path.join(CVOF, "paper"))
import foamio as F
import lectura_reinicio as LR   # registros de corridas continuadas (*_0.dat)

args = sys.argv[1:] + [None] * 3
names = [args[0] or "P37_c1_sin_descarga", args[1] or "P37_c1_descarga", args[2] or "P37_c1_descarga_4in"]
labels = ["sin descarga", "con descarga (puerto r = 198 mm)", 'con descarga, 4" real (r = 51 mm)']
cols = ["tab:blue", "tab:red", "tab:green"]
OUT = os.path.join(P37, "resultados", os.environ.get("CASO1_OUT", "caso1")); os.makedirs(OUT, exist_ok=True)
FL, P0, TL, MDOT = "ParaHydrogen", 1.2e5, 20.0, 2.312
lines = []
def say(s):
    print(s); lines.append(s)


class Case:
    def __init__(s, name):
        s.name = name; s.path = os.path.join(CVOF, "cases", name)
        s.ok = os.path.isdir(s.path) and glob.glob(f"{s.path}/postProcessing/cryogen/inventory/*/volFieldValue.dat")
        if not s.ok:
            return
        s.g = F.geometry(s.path, "cryogen"); s.frac = F.wedge_fraction(s.g)
        C = np.vstack([x["C"] for x in s.g]); s.r, s.z = np.hypot(C[:, 0], C[:, 1]), C[:, 2]
        s.V = np.concatenate([x["V"] for x in s.g])
        _, d = LR.fo_table(s.path, "cryogen", "inventory", "volFieldValue.dat")
        if d.ndim < 2 or len(d) < 3 or not F.written_times(s.path, "cryogen", "T", fresh=0):
            s.ok = False; return                                    # corrida aún sin datos suficientes
        s.t, s.mL, s.mV, s.evap = d[:, 0], d[:, 1] / s.frac, d[:, 2] / s.frac, d[:, 6] / s.frac
        s.H = (d[:, 3] + d[:, 4]) / s.frac
        P = np.vstack([np.loadtxt(f, comments="#") for f in sorted(
            glob.glob(f"{s.path}/postProcessing/probes/cryogen/*/p"), key=lambda x: float(x.split('/')[-2]))])
        s.tp, s.pl, s.pv = P[:, 0], P[:, 1], P[:, 2]
        of = glob.glob(f"{s.path}/postProcessing/cryogen/outletFlux/*/surfaceFieldValue.dat")
        if of:
            _, o = LR.fo_table(s.path, "cryogen", "outletFlux", "surfaceFieldValue.dat")
            q = o[:, 1] / s.frac
            cum = np.concatenate([[q[0] * o[0, 0]], q[0] * o[0, 0] + np.cumsum(0.5 * (q[1:] + q[:-1]) * np.diff(o[:, 0]))])
            s.mout = np.interp(s.t, o[:, 0], cum); s.qout = q
        else:
            s.mout = np.zeros_like(s.t); s.qout = np.zeros(1)
        wf = LR.wall_fluxes(s.path)
        ext = [k for k in wf if k in ("tankWall", "top", "bottom")]; inn = [k for k in wf if "cryogen" in k]
        s.Qe = sum(np.interp(s.t, *wf[k]) for k in ext) / s.frac
        s.Qf = -sum(np.interp(s.t, *wf[k]) for k in inn) / s.frac
        s.times = F.written_times(s.path, "cryogen", "T", fresh=0)
        s.zint = s.z[F.internal_field(s.path, "0", "cryogen", "alpha.liquid", s.g) > 0.5].max()

    def field(s, t, name):
        v = F.internal_field(s.path, t, "cryogen", name, s.g)
        return np.linalg.norm(v, axis=1) if v.ndim == 2 else v


cases = [Case(n) for n in names]
sin, con, c4 = cases
for c, l in zip(cases, labels):
    if c.ok:
        say(f"{c.name} ({l}): t = {c.t[0]:.2f} .. {c.t[-1]:.2f} s, {len(c.times)} tiempos escritos")

# ------------------------------------------------------------------ modelo a mano del ullage (descarga)
rhoL = CP.PropsSI("D", "T", TL, "P", P0, FL); Q = MDOT / rhoL
Vg0 = 0.10 * 3508.0
psat20 = CP.PropsSI("P", "T", TL, "Q", 0, FL)
s0 = CP.PropsSI("S", "P", P0, "Q", 1, FL); rhoV0 = CP.PropsSI("D", "P", P0, "Q", 1, FL); mV0 = rhoV0 * Vg0
def p_hand(t, kind):
    Vg = Vg0 + Q * np.asarray(t, float)
    if kind == "isot":
        return P0 * Vg0 / Vg
    if kind == "adiab":
        return P0 * (Vg0 / Vg) ** (5 / 3)
    return np.array([CP.PropsSI("P", "D", mV0 / v, "S", s0, FL) for v in np.atleast_1d(Vg)])

# ------------------------------------------------------------------ 1. presión
fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
for c, l, k in zip(cases, labels, cols):
    if c.ok:
        ax[0].plot(c.tp, (c.pv - c.pv[0]), color=k, label=l)
        ax[1].plot(c.tp, (c.pl - c.pl[0]), color=k, label=l)
tt = np.linspace(0, max(c.t[-1] for c in cases if c.ok), 200)
for kind, ls, lab in (("adiab", ":", "a mano: adiabático γ = 5/3"), ("isen", "--", "a mano: isentrópico real (CoolProp)"),
                      ("isot", "-.", "a mano: isotérmico")):
    ax[0].plot(tt, p_hand(tt, kind) - P0, "k" + ls, lw=1, label=lab)
ax[0].set(xlabel="t [s]", ylabel="p − p(0) [Pa]", title="Presión del vapor (sonda r = R/2, z = 24.85 m)")
ax[1].set(xlabel="t [s]", ylabel="p − p(0) [Pa]", title="Presión del líquido (sonda r = R/2, z = 11.78 m)")
for a in ax:
    a.legend(fontsize=7); a.grid(alpha=.3)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "1_presion.png"), dpi=110); plt.close(fig)
for c, l in zip(cases, labels):
    if not c.ok:
        continue
    half = c.tp > c.tp[-1] / 2
    dpdt = np.polyfit(c.tp[half], c.pv[half], 1)[0]
    say(f"[p] {l}: p_vap {c.pv[0]:.1f} -> {c.pv[-1]:.1f} Pa (Δp {c.pv[-1]-c.pv[0]:+.1f} Pa en {c.tp[-1]:.0f} s); "
        f"dp/dt (2a mitad) {dpdt:+.4f} Pa/s")
    if c is not sin:
        T_end = c.tp[-1]
        for kind, lab in (("adiab", "adiabático"), ("isen", "isentrópico real"), ("isot", "isotérmico")):
            say(f"      a mano {lab}: Δp({T_end:.0f} s) = {float(p_hand([T_end], kind)[0]) - P0:+.1f} Pa")
        # exponente efectivo y extrapolación al cruce de p_sat(20 K)
        Vg = Vg0 + Q * T_end; ratio = c.pv[-1] / c.pv[0]
        n_eff = math.log(ratio) / math.log(Vg0 / Vg)
        t_star = Vg0 * ((c.pv[0] / psat20) ** (1 / n_eff) - 1) / Q
        say(f"      exponente efectivo n = ln(p/p0)/ln(Vg0/Vg) = {n_eff:.3f}; extrapolado: p = p_sat(20 K) = {psat20:.0f} Pa "
            f"a t* = {t_star:.0f} s ({t_star/60:.1f} min)")

# ------------------------------------------------------------------ 2. masa
fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))
for c, l, k in zip(cases, labels, cols):
    if not c.ok:
        continue
    ax[0].plot(c.t, (c.mL - c.mL[0]) / 1e3, color=k, label=l)
    ax[1].plot(c.t, c.mV - c.mV[0], color=k, label=l)
    res = (c.mL + c.mV - c.mL[0] - c.mV[0]) + (c.mout - c.mout[0])
    ax[2].plot(c.t, res, color=k, label=l)
    ref = abs(c.mout[-1] - c.mout[0]) if c is not sin else (c.mL[0] + c.mV[0])
    say(f"[masa] {l}: líquido {c.mL[0]/1e3:.3f} -> {c.mL[-1]/1e3:.3f} t; vapor {c.mV[0]:.3f} -> {c.mV[-1]:.3f} kg; "
        f"salió {c.mout[-1]-c.mout[0]:.1f} kg (a mano {MDOT*(c.t[-1]-c.t[0]):.1f}); residuo máx {np.abs(res).max():.3g} kg = "
        f"{np.abs(res).max()/ref:.2e} de la {'masa que salió' if c is not sin else 'masa total'} -> "
        f"{'PASS' if np.abs(res).max()/ref < 1e-3 else 'FAIL'}")
ax[0].set(xlabel="t [s]", ylabel="Δm líquido [t]", title="Masa de líquido")
ax[1].set(xlabel="t [s]", ylabel="Δm vapor [kg]", title="Masa de vapor")
ax[2].set(xlabel="t [s]", ylabel="[kg]", title="Residuo: Δm_total + m_salida (debe ser ~0)")
for a in ax:
    a.legend(fontsize=7); a.grid(alpha=.3)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "2_masa.png"), dpi=110); plt.close(fig)

# ------------------------------------------------------------------ 3. perfiles T(z)
fig, ax = plt.subplots(1, 2, figsize=(12, 6.5))
for c, l, k in zip(cases[:2], labels[:2], cols[:2]):
    if not c.ok:
        continue
    R = c.r.max(); ur = np.unique(c.r); rc = ur[np.argmin(np.abs(ur - R / 2))]
    col = np.abs(c.r - rc) < 1e-6; o = np.argsort(c.z[col]); zc = c.z[col][o]
    sel = c.times[:: max(1, len(c.times) // 4)]
    if c.times[-1] not in sel:
        sel = sel + [c.times[-1]]
    for j, t in enumerate(sel):
        T = c.field(t, "T")[col][o]; a = c.field(t, "alpha.liquid")[col][o]
        kw = dict(color=k, alpha=0.3 + 0.7 * j / max(1, len(sel) - 1), lw=1.2)
        ax[0].plot(T[a > 0.5], zc[a > 0.5], **kw, label=f"{l}, t = {float(t):.0f} s" if j in (0, len(sel) - 1) else None)
        ax[1].plot(T, zc, **kw, label=f"{l}, t = {float(t):.0f} s" if j in (0, len(sel) - 1) else None)
    zi = c.zint
ax[0].set(xlabel="T [K]", ylabel="z [m]", title="Líquido: T(z) en r ≈ R/2")
ax[1].set(xlabel="T [K]", ylabel="z [m]", title="Interfase y vapor (zoom): T(z) en r ≈ R/2", ylim=(zi - 1.0, zi + 2.7))
ax[1].axhline(zi, color="gray", ls=":", lw=1)
for a in ax:
    a.legend(fontsize=7); a.grid(alpha=.3)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "3_perfiles_T.png"), dpi=110); plt.close(fig)

# ------------------------------------------------------------------ 4–5. campos cerca del fondo y de la interfase
def campos(fname, box, title):
    cs = [(c, l) for c, l in zip(cases, labels) if c.ok]
    fig, ax = plt.subplots(2, len(cs), figsize=(5 * len(cs), 9), squeeze=False)
    for j, (c, l) in enumerate(cs):
        t = c.times[-1]
        (r0, r1), (z0, z1) = box(c)
        m = (c.r >= r0) & (c.r <= r1) & (c.z >= z0) & (c.z <= z1)
        for i, (name, cm, lab) in enumerate((("T", "inferno", "T [K]"), ("U", "viridis", "|U| [m/s]"))):
            v = c.field(t, name)
            sc = ax[i, j].scatter(c.r[m], c.z[m], c=v[m], s=40, marker="s", cmap=cm, linewidths=0)
            fig.colorbar(sc, ax=ax[i, j])
            if name == "U":
                U = F.internal_field(c.path, t, "cryogen", "U", c.g); sk = max(1, m.sum() // 250)
                idx = np.where(m)[0][::sk]
                ax[i, j].quiver(c.r[idx], c.z[idx], U[idx, 0], U[idx, 2], color="w", width=0.003)
            ax[i, j].set(xlabel="r [m]", ylabel="z [m]", title=f"{lab}\n{l}, t = {float(t):.0f} s")
            ax[i, j].set_aspect("equal")
    fig.suptitle(title); fig.tight_layout(); fig.savefig(os.path.join(OUT, fname), dpi=100); plt.close(fig)
campos("4_campos_fondo.png", lambda c: ((0, 2.0), (0, 2.0)), "Cerca del fondo y la salida (r < 2 m, z < 2 m)")
campos("5_campos_interfase.png", lambda c: ((0, c.r.max()), (c.zint - 1.2, c.zint + 1.2)), "Cerca de la interfase (z_int ± 1.2 m)")
for c, l in zip(cases, labels):
    if c.ok:
        t = c.times[-1]; U = c.field(t, "U"); T = c.field(t, "T")
        bot = (c.z < 1.0) & (c.r < 1.0); near = np.abs(c.z - c.zint) < 0.5
        say(f"[campos] {l}, t = {float(t):.0f} s: |U|máx {U.max()*1e3:.2f} mm/s (fondo r,z<1 m: {U[bot].max()*1e3:.2f}; "
            f"interfase ±0.5 m: {U[near].max()*1e3:.2f}); T {T.min():.4f}–{T.max():.4f} K")

# ------------------------------------------------------------------ 6. evaporación / condensación
fig, ax = plt.subplots(figsize=(7, 4.3))
for c, l, k in zip(cases, labels, cols):
    if c.ok:
        ax.plot(c.t, c.evap * 1e3, color=k, label=l)
        say(f"[evap] {l}: tasa neta {c.evap[0]*1e3:+.3f} -> {c.evap[-1]*1e3:+.3f} g/s "
            f"(media 2a mitad {np.mean(c.evap[c.t > c.t[-1]/2])*1e3:+.3f} g/s; − = condensa); "
            f"Q acero->fluido al final {c.Qf[-1]:.0f} W; Q exterior->acero {c.Qe[-1]:.0f} W")
ax.axhline(0, color="k", lw=.8)
ax.set(xlabel="t [s]", ylabel="evaporación neta [g/s]  (− = condensación)", title="Tasa neta de cambio de fase en la interfase")
ax.legend(fontsize=7); ax.grid(alpha=.3)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "6_evaporacion.png"), dpi=110); plt.close(fig)
need = MDOT / rhoL * CP.PropsSI("D", "P", P0, "Q", 1, FL)
say(f"[ref] para sostener 1.2 bar habría que evaporar ρ_V·Q = {need*1e3:.1f} g/s ({need*443166/1e3:.1f} kW)")

open(os.path.join(OUT, "resumen.txt"), "w").write("\n".join(lines) + "\n")
print("guardado en", OUT)
