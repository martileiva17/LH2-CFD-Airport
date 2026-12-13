#!/usr/bin/env python3
"""Propiedades del H2 con CoolProp (sesiones 2026-12-06 y 2026-12-07).

1. Para-H2 a 882 kPa (estado del caso Kang / P37_base) y a 300 kPa: T_sat, h_fg, rho_L, rho_V.
   Si existe cvof/cases/P37_base, compara con las densidades que usó el convertidor (README del caso).
2. Estado del tanque P37 (20 K, 1.2 bar): T_sat(1.2 bar), p_sat(20 K), subenfriamiento, densidades,
   cp, k, mu, h_fg.
3. gamma del vapor: real (cp/cv del vapor saturado) y de gas ideal (cp0/(cp0-R)). A 20 K el H2 casi
   no rota: gamma de gas ideal ~5/3, no 1.4.

Uso:  python3 estudiantes/proyecto_P37/scripts/check_propiedades_coolprop.py
"""
import os
import re

from CoolProp.CoolProp import PropsSI as P

F = "ParaHydrogen"
REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
P37_BASE = os.path.join(REPO, "OpenFOAM", "non_isobaric", "multiphase", "cvof", "cases", "P37_base")

print("1. Para-H2 saturado")
sat = {}
for p in (882e3, 300e3):
    Ts = P("T", "P", p, "Q", 0, F)
    hfg = P("H", "P", p, "Q", 1, F) - P("H", "P", p, "Q", 0, F)
    rl, rv = P("D", "P", p, "Q", 0, F), P("D", "P", p, "Q", 1, F)
    sat[p] = (rl, rv)
    print(f"   p {p/1e3:4.0f} kPa: T_sat {Ts:.2f} K, h_fg {hfg/1e3:.0f} kJ/kg, rho_L {rl:.1f}, rho_V {rv:.2f} kg/m3")
print("   (LEIVA_P37.md sección 4 dice 279 y 413 kJ/kg: valores de H2 normal, no para)")

readme = os.path.join(P37_BASE, "README.md")
if os.path.exists(readme):
    m = re.search(r"liquid\s+([\d.]+),\s*vapour\s+([\d.]+)", open(readme).read())
    if m:
        rl_c, rv_c = float(m.group(1)), float(m.group(2))
        rl, rv = sat[882e3]
        print(f"   P37_base (convertidor, --vapour pr): rho_L {rl_c} ({100*(rl_c/rl-1):+.1f} % vs CoolProp), "
              f"rho_V {rv_c} ({100*(rv_c/rv-1):+.1f} %; tolerancia PR < 3 %)")

print("2. Estado del tanque P37: 20 K, 1.2 bar")
p0, T0 = 1.2e5, 20.0
Ts = P("T", "P", p0, "Q", 0, F); ps = P("P", "T", T0, "Q", 0, F)
print(f"   T_sat(1.2 bar) {Ts:.3f} K -> líquido subenfriado {Ts - T0:.3f} K;  p_sat(20 K) {ps/1e5:.4f} bar")
print(f"   líquido 20 K: rho {P('D','T',T0,'P',p0,F):.3f} kg/m3, cp {P('C','T',T0,'P',p0,F):.0f} J/kg/K, "
      f"k {P('L','T',T0,'P',p0,F):.4f} W/m/K, mu {P('V','T',T0,'P',p0,F):.3e} Pa s")
print(f"   vapor saturado 1.2 bar: rho {P('D','P',p0,'Q',1,F):.4f} kg/m3, cp {P('C','P',p0,'Q',1,F):.0f}, "
      f"k {P('L','P',p0,'Q',1,F):.4f}, mu {P('V','P',p0,'Q',1,F):.3e}")
print(f"   h_fg(1.2 bar) {(P('H','P',p0,'Q',1,F) - P('H','P',p0,'Q',0,F))/1e3:.1f} kJ/kg")
M = P("M", F); Rs = 8.314462618 / M
rho_ideal = p0 / (Rs * Ts)
print(f"   gas ideal a (1.2 bar, T_sat): rho {rho_ideal:.4f} kg/m3 "
      f"({100*(rho_ideal/P('D','P',p0,'Q',1,F)-1):+.1f} % vs real)")

print("3. gamma del vapor")
cp, cv = P("C", "P", p0, "Q", 1, F), P("O", "P", p0, "Q", 1, F)
cp0 = P("CP0MASS", "T", Ts, "P", 0.5e5, F)      # cp de gas ideal (fuera de la curva de saturación)
print(f"   vapor saturado real a 1.2 bar: cp/cv = {cp:.0f}/{cv:.0f} = {cp/cv:.3f}")
print(f"   gas ideal a {Ts:.2f} K: cp0 {cp0:.0f}, R {Rs:.0f} -> gamma {cp0/(cp0-Rs):.3f} (monoatómico: 1.667)")
