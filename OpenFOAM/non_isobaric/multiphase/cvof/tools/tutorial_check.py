#!/usr/bin/env python3
"""Tutorial checks of a finished smoke test (INSTALACION_IIQ3843.md, step 4). Prints PASS/FAIL.

    python3 tutorial_check.py <case>

Checks (reference: LH2 LF 0.95, mesh x0.25, 8 ranks, 10 s, measured 2026-10-19):
  1. the solver reached endTime, with no FOAM FATAL and no nan in the log;
  2. p_rgh never hit maxIter (200);
  3. total mass drift < 1e-5 relative (reference ~5e-8);
  4. max |u| at the first write after 0.5 s < 1e-4 m/s (an isothermal start must be quiescent;
     larger means a defective initial interface, trap 35);
  5. max |u| at the last write < 0.05 m/s (reference ~1e-3 m/s, wall boundary layer; ~0.1-1 m/s
     means an interfacial gravity wave, trap 36);
  6. dt reached maxDeltaT (otherwise something else limits the step);
  plus the cost in core-hours per simulated second (reference ~0.05), for information
  (core-h = ranks x wall hours; wall hours on your computer ~ core-h / ranks).
Light post-processing only (seconds); it runs no OpenFOAM utility.
"""
import os, re, subprocess, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "paper"))
import foamio as fio
import state as st

# the run has finished: no write can be in progress, so drop the 90 s freshness guard
fio.written_times.__defaults__ = ("cryogen", "T", 0.0)

case = os.path.abspath(sys.argv[1])
log = os.path.join(case, "log.chtMultiRegionCompressibleInterFoam")
ok = True


def report(name, passed, detail):
    global ok
    ok &= bool(passed)
    print(f"  {'PASS' if passed else 'FAIL'}  {name:38s} {detail}")


def grep(pat):
    return subprocess.run(["grep", "-E", pat, log], capture_output=True, text=True).stdout


print(f"Tutorial checks: {case}")
cd = open(os.path.join(case, "system", "controlDict")).read()
end = float(re.search(r"(?m)^endTime\s+([\d.eE+-]+);", cd).group(1))
mdt = float(re.search(r"(?m)^maxDeltaT\s+([\d.eE+-]+);", cd).group(1))
times = [float(t) for t in re.findall(r"(?m)^Time = ([\d.eE+-]+)", grep(r"^Time = "))]
fatal = len(grep(r"FOAM FATAL").splitlines())
nan = len(grep(r"(^|[^a-zA-Z])nan([^a-zA-Z]|$)").splitlines())
report("1 reached endTime, no FATAL / nan", times and times[-1] >= end - 1e-6 and fatal == 0 and nan == 0,
       f"t_end {times[-1] if times else 'none'} / {end:g}, FATAL {fatal}, nan {nan}")
its = [int(x) for x in re.findall(r"Solving for p_rgh.*No Iterations (\d+)", grep(r"Solving for p_rgh"))]
report("2 p_rgh below maxIter 200", its and max(its) < 200, f"max iterations {max(its) if its else 'n/a'}")
h, inv = fio.fo_table(case, "cryogen", "inventory", "volFieldValue.dat")
m = inv[:, 1] + inv[:, 2]
drift = float(np.max(np.abs(m - m[0])) / m[0])
report("3 mass conservation", drift < 1e-5, f"max relative drift {drift:.2e} (reference ~5e-8)")
ts = [float(t) for t in fio.written_times(case, fresh=0.0)]
first = min([t for t in ts if t >= 0.5] or [ts[-1]])
for label, t, lim in (("4 max |u| first write (quiescent)", first, 1e-4), ("5 max |u| last write", ts[-1], 0.05)):
    S = st.load(case, "vof", t, "H2")
    sp = np.linalg.norm(S["U"], axis=1); i = int(np.argmax(sp))
    report(label, sp[i] < lim, f"{sp[i]:.2e} m/s at t {S['t']:.2f} s, r {S['r'][i]:.3f} m, z {S['z'][i]:.3f} m")
dts = [float(x) for x in re.findall(r"(?m)^deltaT = ([\d.eE+-]+)", grep(r"^deltaT = "))]
report("6 dt reached maxDeltaT", dts and max(dts) >= 0.99 * mdt, f"max dt {max(dts) if dts else 0:.4g} s, cap {mdt:.4g} s")
ch, span = fio.cpu_hours(case)
print(f"  info  cost                                   {ch:.2f} core-h for {span:.1f} s = "
      f"{ch / span if span else float('nan'):.3f} core-h per simulated s (reference ~0.05)")
print("ALL CHECKS PASSED: the installation works." if ok else "SOME CHECKS FAILED: read INSTALACION_IIQ3843.md, 'Problemas frecuentes'.")
sys.exit(0 if ok else 1)
