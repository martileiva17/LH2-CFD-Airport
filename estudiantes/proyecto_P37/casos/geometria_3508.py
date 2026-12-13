#!/usr/bin/env python3
"""Caso de origen (E-E) con la GEOMETRÍA del tanque de 3508 m³ (P37, Leiva), a partir de Kang LF_95_n3_H2.

Paso 1 de la adaptación: cambia SOLO la geometría y la malla. Todo lo demás (fluido a 882 kPa y 30.537 K,
vapor gas ideal, acero 304, U_ext de Kang, Antoine) queda igual a LF_95_n3_H2.

Uso (desde cualquier carpeta):
    python3 geometria_3508.py            # crea casos/EE_tanque3508 (no sobrescribe si ya existe)
Después:
    cd ~/cryo-foam/OpenFOAM/non_isobaric/multiphase/cvof
    python3 build_cvof_from_ee.py <ruta>/casos/EE_tanque3508 cases/P37_base_corregido --mesh-scale 1 --np 4 --end 30 --write 1

Solo se reescriben tres archivos del caso de origen (son los únicos de donde el conversor lee geometría):
  system/blockMeshDict           vértices (R, H, espesor de pared) + número de celdas y graduación
  system/topoSetDict             cajas de la pared lateral, del fondo y del techo
  system/cryogen/setFieldsDict   altura de la interfase (caja de líquido)
Cada cambio se imprime como «original -> nuevo».
"""
import math, os, re, shutil, sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "../../.."))
SRC = os.path.join(REPO, "OpenFOAM/non_isobaric/multiphase/Kang/tank_h2/LF_95_n3_H2")
import argparse
_ap = argparse.ArgumentParser(description="caso de origen con la geometría del tanque de 3508 m3")
_ap.add_argument("--destino", default="EE_tanque3508", help="carpeta a crear (dentro de casos/)")
_ap.add_argument("--n-pared", type=int, default=2, help="celdas a través de la pared (2: P37_base_corregido; 1: casos con salida)")
_ap.add_argument("--r-puerto", type=float, default=0.0,
                 help="si > 0: primera columna radial (junto al eje) de este radio [m], para una salida exacta (4\" = 0.05113)")
ARGS = _ap.parse_args()
DST = os.path.join(HERE, ARGS.destino)

# ---------------------------------------------------------------- datos del tanque (scripts/estimacion_3508.py)
V, LF, HD = 3508.0, 0.90, 2.0            # volumen interior [m3], llenado, H/D
T_W = 0.012                               # pared de Al 2219 de 12 mm (decisión 2026-12-07); aquí solo el espesor
D = (4 * V / (math.pi * HD)) ** (1 / 3); H = HD * D; R_IN = D / 2
R_OUT = R_IN + T_W
Z_FLOOR, Z_ROOF, Z_TOP = T_W, T_W + H, 2 * T_W + H
Z_INT = Z_FLOOR + LF * H                  # interfase (altura absoluta)
Y_PER_R = 0.00438 / 1.215                 # mismo ángulo de cuña que Kang (0.41°): y = ±x tan(0.2065°)

# ---------------------------------------------------------------- diseño de la malla (celdas de ~200 mm)
DX = 0.20          # celda del núcleo [m]
D_WALLBL = 0.010   # celda junto a la pared lateral y al piso [m]
D_BAND = 0.020     # celda en la banda de la interfase [m]
N_BAND = 15        # número IMPAR de celdas de la banda (el conversor centra una fila en z_int; trampa 35)
N_WALL = ARGS.n_pared  # celdas a través de la pared: fija dz_min -> maxDeltaT = 0.75 sqrt(dz_min/g)


def graded(first, last, n):
    """Longitud de un tramo geométrico de n celdas que va de `first` a `last`; ratio = last/first."""
    if n == 1:
        return first
    g = (last / first) ** (1.0 / (n - 1))
    return first * (g ** n - 1) / (g - 1)


# radial: núcleo uniforme | graduado 200 -> 10 mm hacia la pared | pared (2 celdas)
n_rg = 15; L_rg = graded(DX, D_WALLBL, n_rg)
rad = []
L0 = 0.0
if ARGS.r_puerto > 0:            # columna del puerto + transición geométrica r_puerto -> DX
    n_rt = 8; L_rt = graded(ARGS.r_puerto, DX, n_rt + 1) - ARGS.r_puerto
    rad += [(ARGS.r_puerto, 1, 1.0, f"columna del puerto (r = {ARGS.r_puerto*1e3:.1f} mm)"),
            (L_rt, n_rt, DX / (ARGS.r_puerto * (DX / ARGS.r_puerto) ** (1 / n_rt)), "transición puerto -> núcleo")]
    L0 = ARGS.r_puerto + L_rt
n_rc = round((R_IN - L_rg - L0) / DX); L_rc = R_IN - L_rg - L0
rad += [(L_rc, n_rc, 1.0, "núcleo uniforme (~200 mm)"),
       (L_rg, n_rg, D_WALLBL / DX, "graduado hacia la pared (200 -> 10 mm)"),
       (T_W, N_WALL, 1.0, f"pared lateral ({N_WALL} celda(s) de {T_W/N_WALL*1e3:.0f} mm)")]
# axial: pared fondo | piso 10 -> 200 mm | líquido uniforme | 200 -> 20 mm | banda | 20 -> 200 mm | vapor | pared techo
n_z2 = 20; L_z2 = graded(D_WALLBL, DX, n_z2)
n_z4 = 12; L_z4 = graded(DX, D_BAND, n_z4)
L_band = N_BAND * D_BAND
n_z6 = 16; L_z6 = graded(D_BAND, DX, n_z6)
L_z3 = (Z_INT - L_band / 2 - L_z4) - (Z_FLOOR + L_z2); n_z3 = round(L_z3 / DX)
L_z7 = Z_ROOF - (Z_INT + L_band / 2) - L_z6; n_z7 = max(1, round(L_z7 / DX))
ax = [(T_W, N_WALL, 1.0, f"pared del fondo ({N_WALL} celda(s) de {T_W/N_WALL*1e3:.0f} mm)"),
      (L_z2, n_z2, DX / D_WALLBL, "líquido sobre el piso (10 -> 200 mm)"),
      (L_z3, n_z3, 1.0, "líquido uniforme (~200 mm)"),
      (L_z4, n_z4, D_BAND / DX, "líquido bajo la interfase (200 -> 20 mm)"),
      (L_band, N_BAND, 1.0, f"banda de la interfase ({N_BAND} celdas de 20 mm, centrada en z_int)"),
      (L_z6, n_z6, DX / D_BAND, "vapor sobre la interfase (20 -> 200 mm)"),
      (L_z7, n_z7, 1.0, "vapor uniforme (~200 mm)"),
      (T_W, N_WALL, 1.0, f"pared del techo ({N_WALL} celda(s) de {T_W/N_WALL*1e3:.0f} mm)")]
NR, NZ = sum(s[1] for s in rad), sum(s[1] for s in ax)
assert abs(sum(s[0] for s in rad) - R_OUT) < 1e-9 and abs(sum(s[0] for s in ax) - Z_TOP) < 1e-9
assert min(s[0] for s in ax) > 0 and n_z3 > 0


def seg_block(segs, total, ntot, indent="             "):
    return "\n".join(f"{indent}({s[0]/total:.8f}  {s[1]/ntot:.8f}  {s[2]:.6g}) // {s[3]}: {s[1]} celdas, {s[0]*1e3:.1f} mm"
                     for s in segs)


def sub1(s, pat, repl, what):
    s2, n = re.subn(pat, repl, s, count=1, flags=re.S | re.M)
    if n != 1:
        sys.exit(f"no se encontró: {what}")
    return s2


def main():
    if os.path.exists(DST):
        sys.exit(f"{DST} ya existe: bórralo a mano si quieres regenerarlo (no contiene resultados)")
    os.makedirs(DST)
    for d in ("system", "constant", "0.orig"):
        shutil.copytree(os.path.join(SRC, d), os.path.join(DST, d),
                        ignore=shutil.ignore_patterns("polyMesh", "cellToRegion", "*_orig"))
    cambios = []

    # blockMeshDict: vértices
    bm_p = os.path.join(DST, "system/blockMeshDict"); bm = open(bm_p).read()
    y = R_OUT * Y_PER_R
    verts = (f"vertices\n(\n    (0 0 0)\n    ({R_OUT:.6f} {y:.6f} 0)\n    ({R_OUT:.6f} {y:.6f} {Z_TOP:.6f})\n"
             f"    (0 0 {Z_TOP:.6f})\n    ({R_OUT:.6f} {-y:.6f} 0)\n    ({R_OUT:.6f} {-y:.6f} {Z_TOP:.6f})\n);")
    bm = sub1(bm, r"vertices\s*\(.*?\n\);", verts, "vertices")
    cambios += [("blockMeshDict", "radio exterior (x de los vértices 1, 2, 4, 5)", "1.215 m", f"{R_OUT:.4f} m"),
                ("blockMeshDict", "media cuña en el radio exterior (y)", "±0.00438 m", f"±{y:.5f} m (mismo ángulo, 0.41°)"),
                ("blockMeshDict", "altura total (z de los vértices 2, 3, 5)", "14 m", f"{Z_TOP:.4f} m")]
    # blockMeshDict: número de celdas y graduación
    grading = (f"hex (0 4 1 0 3 5 2 3) ({NR} 1 {NZ}) simpleGrading\n     (\n         // x: radial (eje -> pared)\n"
               f"         (\n{seg_block(rad, R_OUT, NR)}\n         )\n\n         1  // cuña, una celda\n\n"
               f"         // z: axial (fondo -> techo)\n         (\n{seg_block(ax, Z_TOP, NZ)}\n         )\n     )")
    bm = sub1(bm, r"hex\s*\([^)]*\)\s*\(\s*\d+\s+1\s+\d+\s*\)\s*simpleGrading\s*\(.*?\n\s*\)\s*\n\s*\)\s*\n(?=\);)",
              grading + "\n", "bloque hex + simpleGrading")
    open(bm_p, "w").write(bm)
    cambios += [("blockMeshDict", "celdas radiales × axiales", "462 × 850 (×0.25 en el tutorial: 116 × 212)", f"{NR} × {NZ}"),
                ("blockMeshDict", "graduación radial", "4 tramos: núcleo 6 mm, 6 -> 0.6 mm, capa límite 0.25 mm, pared 2.1 mm",
                 "3 tramos: núcleo ~200 mm, 200 -> 10 mm, pared 2 × 6 mm"),
                ("blockMeshDict", "graduación axial", "7 tramos: pared 2.1 mm, capa 0.25 mm, ..., banda de 0.1 mm",
                 "8 tramos: pared 6 mm, 10 -> 200 mm, ~200 mm, 200 -> 20 mm, banda 15 × 20 mm, 20 -> 200 mm, ~200 mm, pared 6 mm")]

    # topoSetDict: cajas de la pared
    ts_p = os.path.join(DST, "system/topoSetDict"); ts = open(ts_p).read()
    def box(name, lo, hi, old):
        nonlocal ts
        ts = sub1(ts, rf"(name\s+{name}\s*;.*?box\s*)\([^)]*\)\s*\([^)]*\)",
                  rf"\g<1>({lo[0]:.6f} {lo[1]:g} {lo[2]:.6f}) ({hi[0]:.6f} {hi[1]:g} {hi[2]:.6f})", name)
        cambios.append(("topoSetDict", f"caja {name}", old,
                        f"({lo[0]:g} {lo[1]:g} {lo[2]:.4f}) ({hi[0]:.4f} {hi[1]:g} {hi[2]:.4f})"))
    box("wallCellSet", (R_IN, -0.05, Z_FLOOR), (R_OUT, 0.05, Z_ROOF), "(1.194 -0.01 0.021) (1.215 0.01 13.979)")
    box("topwallCellSet", (0, -0.05, Z_ROOF), (R_OUT, 0.05, Z_TOP), "(0 -0.01 13.979) (1.215 0.01 14)")
    box("botwallCellSet", (0, -0.05, 0), (R_OUT, 0.05, Z_FLOOR), "(0 -0.01 0) (1.215 0.01 0.021)")
    open(ts_p, "w").write(ts)

    # setFieldsDict: interfase
    sf_p = os.path.join(DST, "system/cryogen/setFieldsDict"); sf = open(sf_p).read()
    sf = sub1(sf, r"box\s*\(0 -2 0\)\s*\(10 10 13\.3\)", f"box (0 -2 0) (20 10 {Z_INT:.6f})", "caja de líquido")
    open(sf_p, "w").write(sf)
    cambios.append(("cryogen/setFieldsDict", "caja de líquido (z máx = interfase)", "(0 -2 0) (10 10 13.3)",
                    f"(0 -2 0) (20 10 {Z_INT:.4f})"))

    open(os.path.join(DST, "LEEME.md"), "w").write(
        "Caso de origen generado por `../geometria_3508.py` a partir de Kang `LF_95_n3_H2`.\n"
        "Solo cambia la geometría (blockMeshDict, topoSetDict, cryogen/setFieldsDict); el resto es copia de LF_95_n3_H2.\n"
        "No se corre directamente: es la entrada de `cvof/build_cvof_from_ee.py`.\n")

    print(f"tanque: V {V} m3, D {D:.4f} m, H {H:.4f} m, R_in {R_IN:.4f} m, pared {T_W*1e3:.0f} mm, "
          f"z_int {Z_INT:.4f} m (LF {LF})")
    print(f"malla: {NR} x {NZ} = {NR*NZ} celdas (fluido ~{(NR-N_WALL)*(NZ-2*N_WALL)}); "
          f"dz_min {T_W/N_WALL*1e3:.1f} mm -> maxDeltaT {min(0.02, 0.75*math.sqrt(T_W/N_WALL/9.81))*1e3:.1f} ms")
    for s, name in ((rad, "radial"), (ax, "axial")):
        print(f"  {name}: " + " | ".join(f"{x[1]}×{x[0]/x[1]*1e3:.0f}mm" for x in s))
    print("\n| archivo | dato | Kang LF_95_n3_H2 | tanque 3508 m³ |\n|---|---|---|---|")
    for c in cambios:
        print(f"| `{c[0]}` | {c[1]} | {c[2]} | {c[3]} |")


if __name__ == "__main__":
    main()
