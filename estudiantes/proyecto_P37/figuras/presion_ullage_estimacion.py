#!/usr/bin/env python3
"""Figura: presión del ullage durante la descarga del tanque cerrado de 3508 m3 (estimación a mano).

Tres cotas sin evaporación ni calor externo:
  isotérmica      p V = cte
  adiabática      p V^(5/3) = cte   (gas ideal; a 20 K el H2 casi no rota: gamma = 5/3)
  isentrópica     s = cte con propiedades reales de CoolProp (incluye la niebla que se forma al expandir)
Línea horizontal: p_sat(20 K), bajo la cual el líquido de la salida queda sobrecalentado.
Banda: la ventana de 600 s que se simulará con CFD.

Uso:  python3 estudiantes/proyecto_P37/figuras/presion_ullage_estimacion.py
Escribe presion_ullage_estimacion.png en la misma carpeta.
"""
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from CoolProp.CoolProp import PropsSI as P

F = "ParaHydrogen"
V, LF, p0, TL, mdot = 3508.0, 0.90, 1.2e5, 20.0, 2.31
T_WINDOW = 600.0

rhoL = P("D", "T", TL, "P", p0, F)
rhoV0, s0 = P("D", "P", p0, "Q", 1, F), P("S", "P", p0, "Q", 1, F)
Vg0 = (1 - LF) * V
mV = Vg0 * rhoV0
Q = mdot / rhoL
psat = P("P", "T", TL, "Q", 0, F)

t = np.linspace(0, 3600, 361)
Vg = Vg0 + Q * t
p_iso = p0 * Vg0 / Vg
p_adi = p0 * (Vg0 / Vg) ** (5 / 3)
p_real = np.array([P("P", "D", mV / v, "S", s0, F) for v in Vg])

def t_cross(p):
    i = np.argmax(p < psat)
    return np.interp(psat, [p[i], p[i - 1]], [t[i], t[i - 1]])

# Validated default categorical palette, slots 1-3 in fixed order; line style as secondary encoding
C = {"iso": "#257de0", "real": "#f47230", "adi": "#00b894"}
TXT, TXT2, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"

fig, ax = plt.subplots(figsize=(8, 4.8))
ax.axvspan(0, T_WINDOW / 60, color="#f2f2f2", lw=0, zorder=0)
ax.text(T_WINDOW / 120, 0.705, "ventana CFD\n600 s", ha="center", va="bottom", color=TXT2, fontsize=9)
ax.axhline(psat / 1e5, color=TXT2, lw=1, ls=(0, (4, 3)), zorder=1)
ax.text(10.8, psat / 1e5 - 0.006, f"p_sat(20 K) = {psat/1e5:.3f} bar", ha="left", va="top",
        color=TXT2, fontsize=9)
series = [("iso", p_iso, "isotérmica (p V = cte)", "-"),
          ("real", p_real, "isentrópica real (CoolProp)", "--"),
          ("adi", p_adi, "adiabática, γ = 5/3", "-.")]
for key, p, lab, ls in series:
    ax.plot(t / 60, p / 1e5, color=C[key], lw=2, ls=ls, label=lab, zorder=3)
    tc = t_cross(p)
    ax.plot(tc / 60, psat / 1e5, "o", ms=8, color=C[key], mec="white", mew=2, zorder=4)
    ax.annotate(f"{tc/60:.0f} min", (tc / 60, psat / 1e5), xytext=(0, -16), textcoords="offset points",
                ha="center", va="top", color=TXT, fontsize=9)
ax.set_xlim(0, 60); ax.set_ylim(0.7, 1.22)
ax.set_xlabel("tiempo desde el inicio de la descarga [min]", color=TXT)
ax.set_ylabel("presión del ullage [bar]", color=TXT)
ax.set_title("Descarga a 2.31 kg/s del tanque cerrado de 3508 m³: presión sin evaporación ni calor",
             color=TXT, fontsize=11, loc="left")
ax.grid(color=GRID, lw=0.8); ax.set_axisbelow(True)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
for s in ("left", "bottom"):
    ax.spines[s].set_color(TXT2)
ax.tick_params(colors=TXT2)
ax.legend(frameon=False, loc="upper right", labelcolor=TXT)
fig.tight_layout()
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "presion_ullage_estimacion.png")
fig.savefig(out, dpi=150)
print(f"figura {out}")
for key, p, lab, _ in series:
    i600 = np.searchsorted(t, T_WINDOW)
    print(f"  {lab:30s} p(600 s) = {p[i600]/1e5:.4f} bar   cruce de p_sat a {t_cross(p):.0f} s = {t_cross(p)/60:.1f} min")
