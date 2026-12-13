#!/usr/bin/env python3
"""Pasa un caso de origen (E-E) con la geometría del tanque de 3508 m³ a PARA-H₂ a 1.2 bar (punto 4 de LEIVA_P37.md)
y al calor externo de 0.1 %/día. No toca la geometría ni la malla.

Uso:  python3 propiedades_pH2.py <origen> <destino>       (carpetas dentro de casos/)
      p. ej. python3 propiedades_pH2.py EE_tanque3508_m1 EE_c1

Cambia (y lo imprime como «original -> nuevo»):
  constant/cryogen/thermophysicalProperties.liquid  ρ_L(T), c_p, μ, k del líquido (CoolProp, para-H₂, 1.2 bar)
  constant/cryogen/thermophysicalProperties.gas     c_p, c_v, μ, Pr, ρ, p_ref, T_ref y h_fg (vapor saturado a 1.2 bar)
  constant/cryogen/phaseProperties                  Antoine ajustado a CoolProp entre 0.7 y 1.6 bar
  0.orig/cryogen/p, T.liquid, T.gas                 p0 = 1.2 bar, T0 = T_sat(1.2 bar) (el conversor arranca saturado;
                                                    el líquido se lleva a 20 K después, con estado_inicial_subenfriado.py)
  0.orig/solid/T                                    U_ext de costado, fondo y techo para 0.1 %/día de boil-off
"""
import math, os, re, shutil, sys
import numpy as np
import CoolProp.CoolProp as CP

HERE = os.path.dirname(os.path.abspath(__file__))
src, dst = (os.path.join(HERE, a) for a in sys.argv[1:3])
if os.path.exists(dst):
    sys.exit(f"{dst} ya existe")
shutil.copytree(src, dst)

FL, P0, TL = "ParaHydrogen", 1.2e5, 20.0
TS = CP.PropsSI("T", "P", P0, "Q", 0, FL)
HFG = CP.PropsSI("H", "P", P0, "Q", 1, FL) - CP.PropsSI("H", "P", P0, "Q", 0, FL)
Tm = 0.5 * (TL + TS)                                         # propiedades del líquido a la T media 20.43 K
cpL, muL, kL = (CP.PropsSI(k, "T", Tm, "P", P0, FL) for k in ("C", "V", "L"))
Tf = np.linspace(19.5, TS - 1e-3, 12)                        # ρ_L(T) lineal entre 19.5 K y T_sat
b1, b0 = np.polyfit(Tf, [CP.PropsSI("D", "T", t, "P", P0, FL) for t in Tf], 1)
gv = lambda k: CP.PropsSI(k, "P", P0, "Q", 1, FL)
cpV, cvV, muV, kV, rhoV_real = gv("C"), gv("O"), gv("V"), gv("L"), gv("D")
M = 2.01588; rhoV_id = P0 * M / (8314.462618 * TS)
# Antoine ln p = A + B/(T + C), ajustado a CoolProp en 0.7–1.6 bar (la presión baja durante la descarga)
ps = np.linspace(0.7e5, 1.6e5, 40); Tp = np.array([CP.PropsSI("T", "P", p, "Q", 0, FL) for p in ps])
best = None
for C in np.linspace(-10, 20, 1201):
    X = np.c_[np.ones_like(Tp), 1 / (Tp + C)]; co, *_ = np.linalg.lstsq(X, np.log(ps), rcond=None)
    e = np.max(np.abs(co[1] / (np.log(ps) - co[0]) - C - Tp))
    if best is None or e < best[0]:
        best = (e, co[0], co[1], C)
ERR, A, B, C = best
# calor externo: 0.1 %/día de la masa de líquido inicial, repartido en el área exterior, con ΔT = T_aire - T_L
V, LF, HD, TW = 3508.0, 0.90, 2.0, 0.012
D = (4 * V / (math.pi * HD)) ** (1 / 3); H = HD * D; Ro = D / 2 + TW
mL = LF * V * CP.PropsSI("D", "T", TL, "P", P0, FL)
Q = 0.001 * mL * HFG / 86400
A_ext = 2 * math.pi * Ro * (H + 2 * TW) + 2 * math.pi * Ro ** 2
U = Q / (A_ext * (298.15 - TL))

cambios = []
def edit(rel, pat, new, what, old=None):
    p = os.path.join(dst, rel); s = open(p).read()
    m = re.search(pat, s, re.M)
    if not m:
        sys.exit(f"no encontrado en {rel}: {what}")
    s2 = s[:m.start(1)] + new + s[m.end(1):]
    open(p, "w").write(s2); cambios.append((rel, what, old or m.group(1).strip(), new))

L = "constant/cryogen/thermophysicalProperties.liquid"
edit(L, r"rhoCoeffs<8>\s*\(([^)]*)\)", f"{b0:.6f} {b1:.6f} 0 0 0 0 0 0", "ρ_L(T) = b0 + b1·T [kg/m³]")
edit(L, r"CpCoeffs<8>\s*\(([^)]*)\)", f"{cpL:.3f} 0 0 0 0 0 0 0", "c_p del líquido [J/kg/K]")
edit(L, r"^\s*Tref\s+([-\d.eE+]+);", f"{TS:.6f}", "T_ref del líquido [K] (h_L = 0 a T_sat)")
edit(L, r"muCoeffs<8>\s*\(([^)]*)\)", f"{muL:.6e} 0 0 0 0 0 0 0", "μ del líquido [Pa·s]")
edit(L, r"kappaCoeffs<8>\s*\(([^)]*)\)", f"{kL:.6e} 0 0 0 0 0 0 0", "k del líquido [W/m/K]")
G = "constant/cryogen/thermophysicalProperties.gas"
edit(G, r"^\s*pRef\s+([-\d.eE+]+);", f"{P0:.0f}", "p_ref del vapor [Pa]")
edit(G, r"^\s*rho\s+([-\d.eE+]+);", f"{rhoV_id:.6f}", "ρ_V de referencia, gas ideal a (p0, T_sat) [kg/m³]")
edit(G, r"^\s*Cv\s+([-\d.eE+]+);", f"{cvV:.3f}", "c_v del vapor saturado [J/kg/K]")
edit(G, r"^\s*Cp\s+([-\d.eE+]+);", f"{cpV:.3f}", "c_p del vapor saturado [J/kg/K]")
edit(G, r"^\s*Tref\s+([-\d.eE+]+);", f"{TS:.6f}", "T_ref del vapor [K]")
edit(G, r"^\s*Href\s+([-\d.eE+]+);", f"{HFG:.4f}", "Href del vapor = h_fg a 1.2 bar [J/kg]")
edit(G, r"^\s*mu\s+([-\d.eE+]+);", f"{muV:.6e}", "μ del vapor [Pa·s]")
edit(G, r"^\s*Pr\s+([-\d.eE+]+);", f"{cpV*muV/kV:.6f}", "Pr del vapor")
P = "constant/cryogen/phaseProperties"
edit(P, r"saturationModel\s*\{\s*type Antoine;\s*\n\s*A\s+([-\d.eE+]+);", f"{A:.8f}", "Antoine A")
edit(P, r"saturationModel\s*\{.*?\n\s*B\s+([-\d.eE+]+);".replace(".*?", "[^}]*?"), f"{B:.8f}", "Antoine B")
edit(P, r"saturationModel\s*\{[^}]*?\n\s*C\s+([-\d.eE+]+);", f"{C:.6f}", "Antoine C")
for f, what in (("p", "p0 [Pa]"),):
    edit(f"0.orig/cryogen/{f}", r"^internalField\s+uniform\s+([-\d.eE+]+);", f"{P0:.0f}", what)
for f in ("T.liquid", "T.gas"):
    p = os.path.join(dst, "0.orig/cryogen", f); s = open(p).read()
    old = re.search(r"internalField\s+uniform\s+([-\d.eE+]+);", s).group(1)
    s = s.replace(old, f"{TS:.6f}"); open(p, "w").write(s)
    cambios.append((f"0.orig/cryogen/{f}", "T inicial (campo y bordes) [K]", old, f"{TS:.6f} (= T_sat; líquido a 20 K después)"))
p = os.path.join(dst, "0.orig/solid/T"); s = open(p).read()
olds = re.findall(r"scalar U_ext = ([-\d.eE+]+);", s)
s = re.sub(r"scalar U_ext = [-\d.eE+]+;", f"scalar U_ext = {U:.6f};", s); open(p, "w").write(s)
cambios.append(("0.orig/solid/T", "U_ext costado y techo / fondo [W/m²/K]", " / ".join(olds), f"{U:.6f} en los tres"))

print(f"para-H₂ a {P0/1e5:.1f} bar: T_sat {TS:.4f} K, h_fg {HFG:.0f} J/kg, ρ_L(20 K) {b0+b1*TL:.3f}, ρ_V sat {rhoV_real:.4f} "
      f"(gas ideal {rhoV_id:.4f}, {100*(rhoV_id/rhoV_real-1):+.1f} %)")
print(f"Antoine (0.7–1.6 bar): A {A:.6f}, B {B:.6f}, C {C:.4f}; error máx {ERR*1e3:.2f} mK; "
      f"p_sat(20 K) {math.exp(A+B/(20+C)):.0f} Pa (CoolProp {CP.PropsSI('P','T',20,'Q',0,FL):.0f})")
print(f"calor: m_L {mL/1e3:.1f} t, 0.1 %/día -> Q {Q:.0f} W; área exterior {A_ext:.1f} m²; U_ext {U:.6f} W/m²/K")
print("\n| archivo | dato | original | nuevo |\n|---|---|---|---|")
for c in cambios:
    print(f"| `{c[0]}` | {c[1]} | {c[2]} | {c[3]} |")
open(os.path.join(dst, "LEEME.md"), "a").write(
    f"\nPropiedades pasadas a para-H₂ a 1.2 bar y U_ext de 0.1 %/día con `../propiedades_pH2.py` (desde `{sys.argv[1]}`).\n")
