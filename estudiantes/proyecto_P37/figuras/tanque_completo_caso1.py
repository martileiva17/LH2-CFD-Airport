#!/usr/bin/env python3
"""CASO 1 (P37): T y |U| en TODO el tanque (líquido y vapor), comparando los casos.

Uso:  python3 tanque_completo_caso1.py
Escribe en estudiantes/proyecto_P37/resultados/caso1/:
  7_tanque_campos.png    mapas r–z del tanque completo. Filas: T (escala común 20.0–20.86 K),
                         ΔT = T(t) − T(0) (escala simétrica-logarítmica, para ver los mK del líquido y
                         las décimas de K del vapor en la misma figura) y |U| (escala logarítmica).
                         Columnas: sin descarga 600 s | con descarga 600 s | con descarga 30 s | 4" real 30 s.
  8_tanque_perfiles.png  perfiles en altura de los mismos casos: T media de cada fila de celdas (ponderada
                         por volumen), ΔT media, |U| máxima de cada fila (la domina la capa límite de la pared
                         o el chorro de la salida) y |U| mediana de cada fila (el seno del fluido).
  resumen_tanque.txt     los números que se citan en el informe.
Lectores: cvof/paper/foamio.py. La malla es un producto r × z (se verifica abajo), así que cada campo se
dibuja como una grilla de celdas con sus tamaños reales (pcolormesh), no como puntos.
"""
import os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, SymLogNorm

HERE = os.path.dirname(os.path.abspath(__file__))
P37 = os.path.dirname(HERE)
CVOF = os.path.abspath(os.path.join(P37, "../../OpenFOAM/non_isobaric/multiphase/cvof"))
sys.path.insert(0, os.path.join(CVOF, "paper"))
import foamio as F

OUT = os.path.join(P37, "resultados", "caso1"); os.makedirs(OUT, exist_ok=True)
# (caso, tiempo [s], etiqueta, color, estilo)
SERIES = [("P37_c1_sin_descarga",    600, "sin descarga, 600 s",              "tab:blue",  "-"),
          ("P37_c1_descarga",        600, "con descarga (r = 198 mm), 600 s", "tab:red",   "-"),
          ("P37_c1_descarga",         30, "con descarga (r = 198 mm), 30 s",  "tab:red",   "--"),
          ("P37_c1_descarga_4in_v2",  30, 'con descarga 4" real, 30 s',       "tab:green", "--")]
T_LO, T_HI = 20.0, 20.86
lines = []
def say(s):
    print(s); lines.append(s)


class Grid:
    """Celdas de la región cryogen ordenadas en una grilla (z, r); NaN donde no hay celda (pared del fondo)."""
    def __init__(s, name):
        s.path = os.path.join(CVOF, "cases", name)
        s.g = F.geometry(s.path, "cryogen")
        C = np.vstack([x["C"] for x in s.g]); V = np.concatenate([x["V"] for x in s.g])
        r, z = np.round(np.hypot(C[:, 0], C[:, 1]), 6), np.round(C[:, 2], 6)
        s.ur, s.uz = np.unique(r), np.unique(z)
        s.ir, s.iz = np.searchsorted(s.ur, r), np.searchsorted(s.uz, z)
        assert len(set(zip(s.iz, s.ir))) == len(r), f"{name}: la malla no es un producto r × z"
        s.re = np.concatenate([[0.0], 0.5 * (s.ur[1:] + s.ur[:-1]), [s.ur[-1] + 0.5 * (s.ur[-1] - s.ur[-2])]])
        s.ze = np.concatenate([[max(0.0, s.uz[0] - 0.5 * (s.uz[1] - s.uz[0]))], 0.5 * (s.uz[1:] + s.uz[:-1]),
                               [s.uz[-1] + 0.5 * (s.uz[-1] - s.uz[-2])]])
        s.Vg = s.grid(V)

    def grid(s, v):
        G = np.full((len(s.uz), len(s.ur)), np.nan); G[s.iz, s.ir] = v; return G

    def field(s, t, name):
        v = F.internal_field(s.path, t, "cryogen", name, s.g)
        return s.grid(np.linalg.norm(v, axis=1) if v.ndim == 2 else v)

    def zint(s, alpha):
        """Altura de la interfase en la columna más cercana a r = R/2: borde superior de la última celda líquida."""
        j = np.argmin(np.abs(s.ur - s.ur[-1] / 2)); liq = np.where(alpha[:, j] > 0.5)[0]
        return s.ze[liq.max() + 1]


grids, data = {}, []
for name, t, lab, col, ls in SERIES:
    g = grids.setdefault(name, Grid(name))
    tw = F.nearest_time(g.path, t)
    T, T0 = g.field(tw, "T"), g.field("0", "T")
    U, a = g.field(tw, "U"), g.field(tw, "alpha.liquid")
    d = dict(g=g, t=float(tw), lab=lab, col=col, ls=ls, T=T, dT=T - T0, U=U, a=a, zi=g.zint(a),
             zi0=g.zint(g.field("0", "alpha.liquid")))
    data.append(d)
    L, Vp = a > 0.5, a <= 0.5
    w = g.Vg
    say(f"{lab} (t = {d['t']:.1f} s, {name}): interfase {d['zi0']:.3f} -> {d['zi']:.3f} m (r = R/2)")
    say(f"    líquido: T {np.nanmin(T[L]):.4f}–{np.nanmax(T[L]):.4f} K, media {np.nansum(T[L]*w[L])/np.nansum(w[L]):.4f} K; "
        f"|U| máx {np.nanmax(U[L])*1e3:.2f} mm/s; mediana {np.nanmedian(U[L])*1e3:.3f} mm/s")
    say(f"    vapor:   T {np.nanmin(T[Vp]):.4f}–{np.nanmax(T[Vp]):.4f} K, media {np.nansum(T[Vp]*w[Vp])/np.nansum(w[Vp]):.4f} K; "
        f"|U| máx {np.nanmax(U[Vp])*1e3:.2f} mm/s; mediana {np.nanmedian(U[Vp])*1e3:.3f} mm/s")

# ------------------------------------------------------------------ 7. mapas del tanque completo
rows = [("T", "T [K]", dict(cmap="inferno", vmin=T_LO, vmax=T_HI)),
        ("dT", "ΔT = T(t) − T(0) [K]", dict(cmap="RdBu_r", norm=SymLogNorm(1e-4, vmin=-1, vmax=1, base=10))),
        ("U", "|U| [m/s]", dict(cmap="viridis", norm=LogNorm(1e-5, 5)))]
fig, ax = plt.subplots(len(rows), len(data), figsize=(3.4 * len(data) + 1.2, 15), sharey=True)
for i, (key, clab, kw) in enumerate(rows):
    for j, d in enumerate(data):
        g, v = d["g"], d[key]
        if key == "U":
            v = np.clip(v, 1e-5, None)
        pm = ax[i, j].pcolormesh(g.re, g.ze, np.ma.masked_invalid(v), shading="flat", **kw)
        ax[i, j].axhline(d["zi"], color="w" if key != "dT" else "k", lw=0.8, ls=":")
        ax[i, j].set(xlim=(0, g.re[-1]), ylim=(0, g.ze[-1]))
        if i == 0:
            ax[i, j].set_title(d["lab"], fontsize=9)
        if i == len(rows) - 1:
            ax[i, j].set_xlabel("r [m]")
        if j == 0:
            ax[i, j].set_ylabel("z [m]")
    fig.colorbar(pm, ax=ax[i, :], label=clab, shrink=0.9, pad=0.01)
fig.suptitle("Tanque completo, líquido y vapor (eje r estirado ×2.5 respecto de z; línea punteada = interfase)",
             fontsize=10)
fig.savefig(os.path.join(OUT, "7_tanque_campos.png"), dpi=100, bbox_inches="tight"); plt.close(fig)

# ------------------------------------------------------------------ 8. perfiles en altura
fig, ax = plt.subplots(1, 4, figsize=(19, 7.5), sharey=True)
for d in data:
    g, w = d["g"], d["g"].Vg
    zc = g.uz
    Tm = np.nansum(d["T"] * w, axis=1) / np.nansum(w, axis=1)
    dTm = np.nansum(d["dT"] * w, axis=1) / np.nansum(w, axis=1)
    Um, Umed = np.nanmax(d["U"], axis=1), np.nanmedian(d["U"], axis=1)
    kw = dict(color=d["col"], ls=d["ls"], lw=1.3, label=d["lab"])
    ax[0].plot(Tm, zc, **kw); ax[1].plot(dTm, zc, **kw); ax[2].plot(Um, zc, **kw); ax[3].plot(Umed, zc, **kw)
    for a in ax:
        a.axhline(d["zi"], color=d["col"], ls=d["ls"], lw=0.6, alpha=0.6)
g0 = data[0]["g"]; T0 = g0.field("0", "T")
ax[0].plot(np.nansum(T0 * g0.Vg, axis=1) / np.nansum(g0.Vg, axis=1), g0.uz, color="gray", lw=2.5, alpha=0.4,
           label="t = 0 (todos)", zorder=0)
ax[0].set(xlabel="T media de la fila [K]", ylabel="z [m]", title="Temperatura")
ax[1].set(xlabel="ΔT media de la fila [K]  (escala simétrica-log)", title="Cambio de T desde t = 0")
ax[1].set_xscale("symlog", linthresh=1e-5); ax[1].axvline(0, color="k", lw=0.6)
ax[1].set_xticks([-1e-1, -1e-3, -1e-5, 0, 1e-5, 1e-3, 1e-1])
ax[2].set(xlabel="|U| máxima de la fila [m/s]", title="Velocidad máxima (pared, chorro)", xscale="log", xlim=(1e-5, 10))
ax[3].set(xlabel="|U| mediana de la fila [m/s]", title="Velocidad típica (seno del fluido)", xscale="log",
          xlim=(1e-5, 1e-1))
ax[3].axvline(2.312 / 71.165 / (np.pi * g0.re[-1] ** 2), color="k", ls=":", lw=1)
ax[3].text(2.312 / 71.165 / (np.pi * g0.re[-1] ** 2) * 1.1, 15, "Q/A = velocidad\nde bajada del nivel", fontsize=8)
ax[0].set_ylim(0, g0.ze[-1])
for a in ax:
    a.grid(alpha=.3, which="both"); a.axhspan(data[0]["zi0"], g0.ze[-1], color="lightblue", alpha=0.15, lw=0)
ax[0].text(T_LO + 0.02, g0.ze[-1] - 1.0, "vapor", fontsize=9); ax[0].text(T_LO + 0.02, 12, "líquido", fontsize=9)
ax[3].legend(fontsize=8, loc="center right")
fig.suptitle("Perfiles en altura de todo el tanque (zona celeste = vapor al inicio; líneas finas = interfase de cada caso)",
             fontsize=10)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "8_tanque_perfiles.png"), dpi=110); plt.close(fig)

open(os.path.join(OUT, "resumen_tanque.txt"), "w").write("\n".join(lines) + "\n")
print("guardado en", OUT)
