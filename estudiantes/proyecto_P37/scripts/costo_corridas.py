#!/usr/bin/env python3
"""Estimación del tiempo de reloj de las corridas del tanque P37 de 3508 m3 (sesión 2026-12-07).

Referencia MEDIDA: núcleo-s por celda y paso del tutorial en este computador (se lee del log con
foamio.cpu_hours). Supone que el costo por paso escala con el número de celdas y que dt queda en el
tope de 0.02 s del convertidor (el Courant en la salida se imprime para comprobarlo). Factor ~2 de
incertidumbre: re-medir en la primera corrida corta.

Mallas: celda uniforme dx en el núcleo, más ~8 celdas graduadas junto a cada pared y 3 en el sólido.
La salida de 4" (r = 51 mm) es más chica que una celda: se modela como un parche de radio dx con el
mismo caudal másico.

Uso:  python3 estudiantes/proyecto_P37/scripts/costo_corridas.py [--np 4] [--ventanas 300 600 1800]
"""
import argparse
import glob
import math
import os
import subprocess
import sys

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
CVOF = os.path.join(REPO, "OpenFOAM", "non_isobaric", "multiphase", "cvof")
sys.path.insert(0, os.path.join(CVOF, "paper"))
import foamio as f  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--np", type=int, default=4)
ap.add_argument("--ventanas", type=float, nargs="+", default=[300, 600, 1800])
ap.add_argument("--ref", default=os.path.join(CVOF, "cases", "tutorial"))
a = ap.parse_args()

# referencia medida
coreh, span = f.cpu_hours(a.ref)
logs = sorted(set(glob.glob(f"{a.ref}/log.*Foam*") + glob.glob(f"{a.ref}/log.cht*")))
steps = sum(int(subprocess.run(["grep", "-c", r"^Time = ", L], capture_output=True, text=True).stdout or 0)
            for L in logs)
ncells = sum(len(g["V"]) for g in f.geometry(a.ref, "cryogen")) + sum(len(g["V"]) for g in f.geometry(a.ref, "solid"))
c_cell = coreh * 3600 / steps / ncells
print(f"referencia {a.ref}: {coreh*3600/steps:.2f} núcleo-s por paso con {ncells} celdas "
      f"-> {c_cell:.3e} núcleo-s por celda y paso")

# tanque P37
V, HD, mdot, rhoL = 3508.0, 2.0, 2.31, 71.171
D = (4 * V / (math.pi * HD)) ** (1 / 3); H = HD * D; R = D / 2
Q = mdot / rhoL
dt = 0.02
print(f"tanque: D {D:.2f} m, H {H:.2f} m; Q {Q:.5f} m3/s; dt {dt} s; {a.np} núcleos")
print(f"{'dx':>6} {'celdas':>7} {'u_salida':>9} {'Co':>5} {'reloj/s sim':>12} " +
      " ".join(f"{t:>8.0f} s" for t in a.ventanas))
for dx in (0.2, 0.15, 0.1):
    nc = (R / dx + 8 + 3) * (H / dx + 2 * (8 + 3))
    u = Q / (math.pi * dx**2)
    w = c_cell * nc / dt / a.np                       # s de reloj por s simulado
    print(f"{dx*1e3:4.0f}mm {nc/1e3:6.1f}k {u:7.2f}m/s {u*dt/dx:5.2f} {w:10.1f} s " +
          " ".join(f"{t*w/3600:8.1f} h" for t in a.ventanas))
