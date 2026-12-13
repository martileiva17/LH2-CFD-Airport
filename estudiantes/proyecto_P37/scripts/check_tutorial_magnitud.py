#!/usr/bin/env python3
"""Orden de magnitud del tutorial (sesión 2026-12-06): masa total y costo por paso.

1. Masa: la masa de la cuña (inventory) dividida por la fracción de cuña da la masa del tanque
   completo, y su densidad media debe coincidir con LF*rho_L + (1-LF)*rho_V calculada a mano con las
   propiedades del caso (polinomio del líquido, gas ideal del vapor).
2. Costo: core-h por segundo simulado y núcleo-s por paso, desde el log del solver. Es la referencia
   que usa costo_corridas.py.

Uso:  python3 estudiantes/proyecto_P37/scripts/check_tutorial_magnitud.py [caso]
      (por defecto OpenFOAM/non_isobaric/multiphase/cvof/cases/tutorial)
"""
import glob
import os
import re
import subprocess
import sys

import numpy as np

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
CVOF = os.path.join(REPO, "OpenFOAM", "non_isobaric", "multiphase", "cvof")
sys.path.insert(0, os.path.join(CVOF, "paper"))
import foamio as f  # noqa: E402

case = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(CVOF, "cases", "tutorial")
R_GAS = 8314.462618
print(f"caso {case}")

# --- 1. masa
h, d = f.fo_table(case, "cryogen", "inventory", "volFieldValue.dat")
col = {name: j for j, name in enumerate(h)}
mL = d[:, col["volIntegrate(alphaRhoL)"]]; mG = d[:, col["volIntegrate(alphaRhoG)"]]
Vl = d[:, col["volIntegrate(alpha.liquid)"]]
geo = f.geometry(case, "cryogen")
wf = f.wedge_fraction(geo)
Vw = sum(g["V"].sum() for g in geo)
m_w = mL[-1] + mG[-1]
print(f"  fracción de cuña {wf:.7f}   volumen de la cuña {Vw:.6e} m3 -> tanque {Vw/wf:.2f} m3")
print(f"  masa cuña {m_w:.7f} kg -> tanque {m_w/wf:.1f} kg   rho media CFD {m_w/Vw:.3f} kg/m3")

def read(p):
    return open(p).read()

p0 = float(re.search(r"internalField\s+uniform\s+([-\d.eE+]+)", read(f"{case}/0.orig/cryogen/p")).group(1))
T0 = float(re.search(r"internalField\s+uniform\s+([-\d.eE+]+)", read(f"{case}/0.orig/cryogen/T")).group(1))
liq = read(f"{case}/constant/cryogen/thermophysicalProperties.liquid")
c = [float(x) for x in re.search(r"rhoCoeffs<8>\s*\(([^)]*)\)", liq).group(1).split()]
rhoL = sum(ci * T0**i for i, ci in enumerate(c))
gas = read(f"{case}/constant/cryogen/thermophysicalProperties.gas")
M = float(re.search(r"molWeight\s+([-\d.eE+]+)", gas).group(1))
eos = re.search(r"equationOfState\s+(\w+)", gas).group(1)
rhoV = p0 * M / (R_GAS * T0)
LF = Vl[-1] / Vw
hand = LF * rhoL + (1 - LF) * rhoV
err = (m_w / Vw - hand) / hand
print(f"  a mano: p0 {p0:.0f} Pa, T0 {T0:.3f} K, LF {LF:.4f}, rho_L (polinomio) {rhoL:.3f}, "
      f"rho_V (gas ideal, M {M}) {rhoV:.3f}")
if eos != "perfectGas":
    print(f"  aviso: el vapor del caso usa {eos}; el gas ideal es solo una aproximación")
print(f"  {'PASS' if abs(err) < 0.01 else 'FAIL'}  rho media: CFD {m_w/Vw:.3f} vs mano {hand:.3f} kg/m3 "
      f"({100*err:+.2f} %, tol 1 %)")
drift = (mL + mG - (mL[0] + mG[0])) / (mL[0] + mG[0])
print(f"  info  deriva de masa máxima {np.abs(drift).max():.2e} (mass_check.py: tolerancia 1e-3)")

# --- 2. costo
coreh, span = f.cpu_hours(case)
logs = sorted(set(glob.glob(f"{case}/log.*Foam*") + glob.glob(f"{case}/log.cht*")))
steps = sum(int(subprocess.run(["grep", "-c", r"^Time = ", L], capture_output=True, text=True).stdout or 0)
            for L in logs)
ncells = sum(len(g["V"]) for g in geo) + sum(len(g["V"]) for g in f.geometry(case, "solid"))
print(f"  costo: {coreh:.2f} core-h para {span:.2f} s simulados = {coreh/span:.3f} core-h por s simulado")
print(f"         {steps} pasos, dt medio {span/steps*1e3:.2f} ms, {coreh*3600/steps:.2f} núcleo-s por paso, "
      f"{ncells} celdas (fluido + sólido) -> {coreh*3600/steps/ncells:.3e} núcleo-s por celda y paso")
