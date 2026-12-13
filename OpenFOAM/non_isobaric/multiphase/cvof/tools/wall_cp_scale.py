#!/usr/bin/env python3
"""Initialisation strategy 4.3 (meeting 15-10-2026): scale the wall heat capacity so the wall
reaches its regime quickly, then restore it.

    python3 wall_cp_scale.py <case> <factor>     # e.g. 0.1 (Seo campaign used c_p x 0.1)
    python3 wall_cp_scale.py <case> restore

Edits Cp in constant/solid/thermophysicalProperties (hConst thermo) and keeps the original in
constant/solid/thermophysicalProperties.cp_orig.  Safe on restart: the solid enthalpy is
re-initialised from the written T, so restoring Cp does not create or destroy energy in the
temperature field.  The wall's TRANSIENT is wrong while scaled -- only the end state is used.
Verify that the result does not depend on the factor (meeting doc 4.3): run two factors.
"""
import os, re, shutil, sys

case, arg = sys.argv[1], sys.argv[2]
f = f"{case}/constant/solid/thermophysicalProperties"; bak = f + ".cp_orig"
if arg == "restore":
    assert os.path.exists(bak), "no backup: nothing to restore"
    shutil.move(bak, f); print(f"restored {f}"); sys.exit()
fac = float(arg)
if not os.path.exists(bak):
    shutil.copy(f, bak)
s = open(bak).read()
m = re.search(r"(?m)^(\s*Cp\s+)([-\d.eE+]+)\s*;", s)
assert m, "Cp entry not found (hConst thermo expected)"
cp0 = float(m.group(2))
s = s[:m.start(2)] + f"{cp0 * fac:g}" + s[m.end(2):]
s = s.replace(m.group(0).split(";")[0], m.group(0).split(";")[0])  # no-op, keeps formatting
open(f, "w").write(s.replace(f"{cp0 * fac:g};", f"{cp0 * fac:g};   // SCALED x{fac:g} from {cp0:g}: restore with wall_cp_scale.py restore", 1))
print(f"{f}: Cp {cp0:g} -> {cp0 * fac:g} (backup {bak})")
