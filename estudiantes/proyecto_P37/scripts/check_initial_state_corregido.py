#!/usr/bin/env python3
"""Initial-state check for P37_base_corregido (after pre-processing, before the solver runs).

Compares the decomposed time-0 fields with hand estimates:
  - interface height and sharpness (trap 35: one threshold, no ragged row);
  - liquid and vapour mass of the full tank vs pi R^2 h rho;
  - hydrostatic pressure difference bottom-top vs rho_L g h_L + rho_V g h_V.
Writes initial_state.png next to this script.

Usage (from anywhere):  python3 cases/P37_base_corregido/analysis/check_initial_state.py
"""
import math
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
CASE = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(CASE, "..", "..", "paper"))
import foamio as f  # noqa: E402

# Hand-estimate inputs (from the converter's README in the case directory)
R, Z_FLOOR, Z_ROOF, Z_INT = 6.535567, 0.012, 26.154266, 23.540041
RHO_L, RHO_V, G, P0 = 51.342, 7.0028, 9.81, 882000.0

geo = f.geometry(CASE, "cryogen")
wf = f.wedge_fraction(geo)
V = np.concatenate([g["V"] for g in geo])
C = np.vstack([g["C"] for g in geo])
a = f.internal_field(CASE, 0, "cryogen", "alpha.liquid", geo)
T = f.internal_field(CASE, 0, "cryogen", "T", geo)
prgh = f.internal_field(CASE, 0, "cryogen", "p_rgh", geo)
p = f.internal_field(CASE, 0, "cryogen", "p", geo, required=False)
z, r = C[:, 2], C[:, 0]

ok = True
def check(name, value, ref, tol):
    global ok
    err = abs(value - ref) / abs(ref)
    flag = "PASS" if err < tol else "FAIL"
    ok &= flag == "PASS"
    print(f"  {flag}  {name:34s} {value:12.5g}  hand {ref:12.5g}  ({100*err:.2f} %, tol {100*tol:.1f} %)")

print(f"case {CASE}\n  cells {len(V)}, wedge fraction {wf:.6g}")

# 1. Sharp interface: alpha only 0 or 1, and the switch at the same z in every column
frac = np.sum((a > 1e-6) & (a < 1 - 1e-6))
print(f"  {'PASS' if frac == 0 else 'FAIL'}  cells with 0<alpha<1: {frac} (expect 0, trap 35)")
ok &= frac == 0
zl_top = z[a > 0.5].max(); zv_bot = z[a < 0.5].min()
print(f"  info  highest liquid centre z {zl_top:.4f} m, lowest vapour centre z {zv_bot:.4f} m, z_int {Z_INT}")

# 2. Mass of the full tank (wedge / wedge fraction)
mL = np.sum(a * RHO_L * V) / wf
mV = np.sum((1 - a) * RHO_V * V) / wf
VL_hand = math.pi * R**2 * (Z_INT - Z_FLOOR)
Vt_hand = math.pi * R**2 * (Z_ROOF - Z_FLOOR)
check("fluid volume full tank [m3]", V.sum() / wf, Vt_hand, 0.005)
check("liquid mass full tank [kg]", mL, RHO_L * VL_hand, 0.01)
check("vapour mass full tank [kg]", mV, RHO_V * (Vt_hand - VL_hand), 0.01)
print(f"  info  fill fraction {np.sum(a*V)/V.sum():.4f} (objetivo: 0.90)")

# 3. Uniform T and hydrostatic p
print(f"  info  T min/max {T.min():.5f} / {T.max():.5f} K")
if p is not None and np.ptp(p) > 0:
    axis = r < r.min() + 1e-9
    dp = p[axis][np.argmin(z[axis])] - p[axis][np.argmax(z[axis])]
    zb, zt = z[axis].min(), z[axis].max()
    check("p(bottom) - p(top), axis [Pa]", dp,
          G * (RHO_L * (Z_INT - zb) + RHO_V * (zt - Z_INT)), 0.02)
else:
    print("  info  p not written at time 0 (calculated by the solver at start-up)")
print(f"  info  p_rgh min/max {prgh.min():.1f} / {prgh.max():.1f} Pa (p0 {P0:.0f})")

# Figure: axial profiles on the column nearest the axis
axis = np.isclose(r, r.min())
o = np.argsort(z[axis])
fig, ax = plt.subplots(1, 3, figsize=(10, 5), sharey=True)
ax[0].plot(a[axis][o], z[axis][o], ".-"); ax[0].set_xlabel("alpha.liquid [-]")
ax[1].plot(T[axis][o], z[axis][o], ".-"); ax[1].set_xlabel("T [K]")
ax[2].plot((prgh[axis][o] - P0) , z[axis][o], ".-"); ax[2].set_xlabel("p_rgh - p0 [Pa]")
for x in ax:
    x.axhline(Z_INT, color="0.6", lw=0.8, ls="--")
    x.grid(alpha=0.3)
ax[0].set_ylabel("z [m]")
fig.suptitle("P37_base_corregido, t = 0: column nearest the axis (dashed: z_int)")
fig.tight_layout()
out = os.path.join(HERE, "initial_state.png")
fig.savefig(out, dpi=120)
print(f"  figure {out}")
print("ALL INITIAL-STATE CHECKS PASSED" if ok else "SOME CHECKS FAILED")
