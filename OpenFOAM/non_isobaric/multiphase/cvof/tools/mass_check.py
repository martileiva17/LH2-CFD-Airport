#!/usr/bin/env python3
"""Total-mass conservation of a run (liquid + vapour), the first check after every run.

    python3 mass_check.py <case> [--ee] [--tol 1e-3]

VoF: from postProcessing inventory (volIntegrate alphaRhoL + alphaRhoG), every 0.5 s.
E-E (--ee): from the written fields (alpha*rho per phase), every write.
Pass: |m(t) - m(0)| / m(0) < tol (0.1 % by default, meeting 15-10-2026) at every time.
A vented case loses mass through the vent on purpose: the check is then only meaningful on
the sealed leg (use the time printed after closing the valve).
"""
import argparse, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "paper"))
import foamio as fio

ap = argparse.ArgumentParser(); ap.add_argument("case"); ap.add_argument("--ee", action="store_true")
ap.add_argument("--tol", type=float, default=1e-3); ap.add_argument("--from-time", type=float, default=None)
a = ap.parse_args()
if not a.ee:
    h, d = fio.fo_table(a.case, "cryogen", "inventory", "volFieldValue.dat")
    t, m = d[:, 0], d[:, 1] + d[:, 2]
else:
    geo = fio.geometry(a.case, "cryogen"); frac = fio.wedge_fraction(geo)
    V = np.concatenate([g["V"] for g in geo]); t, m = [], []
    for tn in fio.written_times(a.case, "cryogen", "T.liquid"):
        al = fio.internal_field(a.case, tn, "cryogen", "alpha.liquid", geo)
        rl = fio.internal_field(a.case, tn, "cryogen", "thermo:rho.liquid", geo)
        rg = fio.internal_field(a.case, tn, "cryogen", "thermo:rho.gas", geo)
        t.append(float(tn)); m.append(((al * rl + (1 - al) * rg) * V).sum())
    t, m = np.array(t), np.array(m)
if a.from_time is not None:
    k = t >= a.from_time; t, m = t[k], m[k]
rel = (m - m[0]) / m[0]
i = int(np.argmax(np.abs(rel)))
print(f"{a.case}: {len(t)} samples, t = {t[0]:g} .. {t[-1]:g} s")
print(f"  mass(0) = {m[0]:.8g}  mass(end) = {m[-1]:.8g}  (wedge)")
print(f"  drift at end = {rel[-1]:+.3e}   max |drift| = {abs(rel[i]):.3e} at t = {t[i]:g} s")
ok = np.all(np.abs(rel) < a.tol)
print(f"  {'PASS' if ok else 'FAIL'} (tol {a.tol:g})")
sys.exit(0 if ok else 1)
