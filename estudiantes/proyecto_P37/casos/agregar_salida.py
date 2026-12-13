#!/usr/bin/env python3
"""Agrega la SALIDA de descarga en el fondo (sobre el eje) a un caso VoF construido por build_cvof_from_ee.py,
siguiendo LEIVA_P37.md §3 (pasos 1–5). Se corre ANTES del pre-proceso (antes de run_local.sh).

Uso:  python3 agregar_salida.py <caso> <R_p [m]> <caudal másico del tanque completo [kg/s]>
      p. ej. python3 agregar_salida.py cases/P37_c1_descarga 0.15 2.312

Qué cambia (cada cambio se imprime con archivo y contenido):
 1. system/topoSetDict: caja botwallCellSet (0 ...) -> (R_p ...): las celdas de la pared del fondo con centro
    en r < R_p pasan a ser fluido, y sus caras exteriores (parche `bottom`) quedan en la región cryogen.
    El radio real de la salida es el borde de la última columna abierta (no R_p): se imprime.
 2. run_local.sh y submit.sh: tras splitMeshRegions, una línea `sed` que cambia el parche `bottom` del fluido de
    `wall` a `patch` (igual que la del venteo, con `bottom` en vez de `top`).
 3. 0.orig/cryogen/*: una entrada `bottom` en cada campo (tabla de LEIVA_P37.md §3, columna «descarga»).
 4. U: flowRateOutletVelocity con el caudal de la CUÑA = caudal del tanque × fracción de cuña.
 5. system/controlDict: función `outletFlux` (surfaceFieldValue, suma de rhoPhi en `bottom`) para el balance de masa.
"""
import math, os, re, sys

case, Rp, mdot = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
rd = lambda f: open(os.path.join(case, f)).read()
def wr(f, s): open(os.path.join(case, f), "w").write(s)

# fracción de cuña desde los vértices de blockMeshDict: ángulo total = 2 atan(y/x)
bm = rd("system/blockMeshDict")
x, y = (float(v) for v in re.search(r"vertices\s*\(\s*\(0 0 0\)\s*\(([-\d.eE+]+) ([-\d.eE+]+) 0\)", bm).groups())
frac = math.atan(y / x) / math.pi
mw = mdot * frac

# radio real del puerto: bordes radiales de la malla (tramos x de simpleGrading)
nr = int(re.search(r"hex\s*\([^)]*\)\s*\(\s*(\d+)\s+1", bm).group(1))
body = bm[bm.index("simpleGrading"):]
xs = re.search(r"\(\s*((?:\(\s*[-\d.eE+]+\s+[-\d.eE+]+\s+[-\d.eE+]+\s*\)[^\n]*\n\s*)+)\)", body).group(1)
edges, r0 = [0.0], 0.0
for fl, fc, R in re.findall(r"\(\s*([-\d.eE+]+)\s+([-\d.eE+]+)\s+([-\d.eE+]+)\s*\)", xs):
    L, n, R = float(fl) * x, round(float(fc) * nr), float(R)
    g = R ** (1 / (n - 1)) if n > 1 and abs(R - 1) > 1e-12 else 1.0
    d0 = L / n if g == 1.0 else L * (g - 1) / (g ** n - 1)
    for k in range(n):
        r0 += d0 * g ** k; edges.append(r0)
centres = [0.5 * (a + b) for a, b in zip(edges[:-1], edges[1:])]
ncol = sum(c < Rp for c in centres); R_real = edges[ncol]
A = math.pi * R_real ** 2
print(f"caso {case}\n  fracción de cuña {frac:.8f}; caudal tanque {mdot} kg/s -> cuña {mw:.6e} kg/s")
print(f"  R_p = {Rp} m abre {ncol} columna(s): radio real de la salida {R_real*1e3:.2f} mm, área {A*1e4:.1f} cm²")

# 1. topoSetDict
ts = rd("system/topoSetDict")
ts2 = re.sub(r"(name\s+botwallCellSet\s*;.*?box\s*\(\s*)([-\d.eE+]+)", rf"\g<1>{Rp:g}", ts, count=1, flags=re.S)
assert ts2 != ts; wr("system/topoSetDict", ts2)
old_box = re.search(r"name\s+botwallCellSet.*?box\s*(\([^)]*\))", ts, re.S).group(1)
print(f"  1. system/topoSetDict: botwallCellSet box {old_box} -> ({Rp:g} ...)")
# 1b. las celdas abiertas (z entre 0 y el espesor del fondo) deben partir LLENAS DE LÍQUIDO: la caja de líquido del
#     conversor empieza en z = espesor del fondo (0.012) y las dejaba como vapor (falla de P37_c1_descarga_4in,
#     8 dic 2026). Solo se baja el borde INFERIOR de la caja; el superior (la interfase, trampa 35) no se toca.
sp = rd("system/cryogen/setFieldsDict")
m = re.search(r"box\s*\(\s*([-\d.eE+]+)\s+([-\d.eE+]+)\s+([-\d.eE+]+)\s*\)", sp)
sp2 = sp[:m.start(3)] + "-1" + sp[m.end(3):]
wr("system/cryogen/setFieldsDict", sp2)
print(f"  1b. system/cryogen/setFieldsDict: z inferior de la caja de líquido {m.group(3)} -> -1 (la celda de la salida parte con líquido)")
# 2. run_local.sh / submit.sh
SED = ("    # salida de descarga (agregar_salida.py): el parche bottom del fluido pasa de wall a patch\n"
       "    sed -i '/^    bottom$/,/^    }$/{s/type            wall;/type            patch;/; "
       "/inGroups        1(wall);/d}' constant/cryogen/polyMesh/boundary\n")
for f in ("run_local.sh", "submit.sh"):
    if os.path.exists(os.path.join(case, f)):
        s = rd(f); s2 = re.sub(r"(\n[ \t]*splitMeshRegions[^\n]*\n)", r"\1" + SED.replace("\\", "\\\\"), s, count=1)
        assert s2 != s; wr(f, s2); print(f"  2. {f}: línea sed tras splitMeshRegions")
# 3–4. condiciones de borde
BC = {
    "U": f"type flowRateOutletVelocity; massFlowRate constant {mw:.8e}; rho rho; value uniform (0 0 0);",
    "alpha.liquid": "type zeroGradient;",
    "T": "type zeroGradient;",
    "p_rgh": "type fixedFluxPressure; value $internalField;",
    "p": "type calculated; value $internalField;",
    "k": "type zeroGradient;",
    "omega": "type zeroGradient;",
    "nut": "type calculated; value uniform 0;",
    "alphat": "type calculated; value uniform 0;",
}
for f in sorted(os.listdir(os.path.join(case, "0.orig/cryogen"))):
    if f not in BC:
        sys.exit(f"campo sin condición de salida definida: {f}")
    p = f"0.orig/cryogen/{f}"; s = rd(p)
    assert "    bottom" not in s
    s2 = re.sub(r"(\n    axis\s*\n)", f"\n    bottom\n    {{\n        {BC[f]}\n    }}\\1", s, count=1)
    assert s2 != s; wr(p, s2); print(f"  3. {p}: bottom {{ {BC[f]} }}")
# 5. función de registro del flujo
cd = rd("system/controlDict")
FO = ("    outletFlux    // agregar_salida.py: caudal másico por la salida (cuña) [kg/s], positivo = sale\n    {\n"
      "        type            surfaceFieldValue;\n        libs            (fieldFunctionObjects);\n"
      "        region          cryogen;\n        writeControl    timeStep;\n        writeInterval   10;\n"
      "        log             false;\n        writeFields     false;\n        regionType      patch;\n"
      "        name            bottom;\n        operation       sum;\n        fields          (rhoPhi);\n    }\n")
cd2 = re.sub(r"(\nfunctions\s*\n\{\s*\n)", r"\1" + FO, cd, count=1)
assert cd2 != cd; wr("system/controlDict", cd2); print("  5. system/controlDict: función outletFlux (sum rhoPhi en bottom)")
rho = 71.165
print(f"  velocidad media en la salida (ρ_L {rho}): {mdot/(rho*A):.3f} m/s")
