#!/usr/bin/env python3
"""Estado inicial con LÍQUIDO SUBENFRIADO para un caso VoF ya construido por build_cvof_from_ee.py.

El conversor arranca isotérmico y saturado (T0 = T_sat(p0) en todo el tanque). El proyecto pide el líquido a 20 K
(0.86 K bajo T_sat a 1.2 bar) y el vapor saturado. Este script reescribe SOLO:
  system/cryogen/setExprFieldsDict   T, p_rgh y p por tramos (líquido / vapor)
  system/solid/setExprFieldsDict     T de la pared: 20 K bajo la interfase, T_sat sobre ella
usando el MISMO umbral de altura que α y p_rgh (z_int + 1 µm, trampa 35), y la densidad del líquido a 20 K
(de su ρ_L(T) en thermophysicalProperties.liquid) para la hidrostática de p_rgh.
Corre ANTES de setExprFields (es decir, antes del pre-proceso de run_local.sh).

Uso:  python3 estado_inicial_subenfriado.py <caso> [T_liquido=20.0]
"""
import os, re, sys

case = sys.argv[1]; TL = float(sys.argv[2]) if len(sys.argv) > 2 else 20.0
g = 9.81
readme = open(os.path.join(case, "README.md")).read()
p0 = float(re.search(r"p0 ([\d.eE+]+) Pa", readme).group(1))
TS = float(re.search(r"initial state T0 ([\d.]+) K", readme).group(1))
rhoV = float(re.search(r"vapour ([\d.]+) kg/m3", readme).group(1))
liq = open(os.path.join(case, "constant/cryogen/thermophysicalProperties.liquid")).read()
c = [float(x) for x in re.search(r"rhoCoeffs<8>\s*\(([^)]*)\)", liq).group(1).split()]
rhoL = sum(ci * TL ** i for i, ci in enumerate(c))
sx = os.path.join(case, "system/cryogen/setExprFieldsDict"); s = open(sx).read()
zi = float(re.search(r"pos\(\)\.z\(\) > ([\d.eE+]+)", s).group(1))
prgh_g, prgh_l = p0 + rhoV * g * zi, p0 + rhoL * g * zi
open(sx, "w").write(
    "FoamFile { version 2.0; format ascii; class dictionary; object setExprFieldsDict; }\n"
    f"// estado_inicial_subenfriado.py: líquido a {TL} K (subenfriado), vapor saturado a T_sat(p0) = {TS} K, p0 = {p0} Pa\n"
    f"// en z_int; un solo umbral (z_int + 1 µm) para α, T, p_rgh y p (trampa 35); ρ_L({TL} K) = {rhoL:.6f}, ρ_V = {rhoV}\n"
    "expressions\n(\n"
    f"    T {{ field T; dimensions [0 0 0 1 0 0 0]; expression #{{ pos().z() > {zi} ? {TS} : {TL} #}}; }}\n"
    f"    p_rgh {{ field p_rgh; dimensions [1 -1 -2 0 0 0 0]; expression #{{ pos().z() > {zi} ? {prgh_g:.4f} : {prgh_l:.4f} #}}; }}\n"
    f"    p {{ field p; dimensions [1 -1 -2 0 0 0 0]; expression #{{ pos().z() > {zi} ? {p0} - {rhoV}*{g}*(pos().z() - {zi}) "
    f": {p0} + {rhoL:.6f}*{g}*({zi} - pos().z()) #}}; }}\n);\n")
open(os.path.join(case, "system/solid/setExprFieldsDict"), "w").write(
    "FoamFile { version 2.0; format ascii; class dictionary; object setExprFieldsDict; }\n"
    f"// pared: {TL} K bajo la interfase (en contacto con el líquido), {TS} K sobre ella (vapor)\n"
    f"expressions ( T {{ field T; dimensions [0 0 0 1 0 0 0]; expression #{{ pos().z() > {zi} ? {TS} : {TL} #}}; }} );\n")
print(f"{case}: T líquido {TL} K / vapor {TS} K; ρ_L {rhoL:.4f}, ρ_V {rhoV}; p_rgh {prgh_l:.2f} / {prgh_g:.2f} Pa; z_int {zi}")
