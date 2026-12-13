#!/usr/bin/env python3
"""Has the vented (isobaric) leg reached the pseudo-steady state?  Decide when to close the valve.

    python3 gate.py <case> [--win 60] [--rel 0.01]

Energy budget of the whole tank over the trailing window (all terms from function objects,
x 1/wedge fraction):
    Q_ext    external heat into the wall      solid/wallFluxes  (tankWall, bottom, top)
    Q_in     wall -> fluid                    solid/wallFluxes  (solid_to_cryogen, sign flipped)
    dE_w/dt  wall storage                     rho_s c_p,s d/dt volIntegrate(T)  (solidInventory)
    dH_L/dt  liquid enthalpy storage          d/dt volIntegrate(alphaRhoHL)     (inventory)
    dH_V/dt  vapour enthalpy storage          d/dt volIntegrate(alphaRhoHG)
    m_evap   interfacial mass transfer         volIntegrate(mDot)  (gross: + evaporation)

GATE (all must hold; thresholds from the Seo campaign and the meeting of 15-10-2026):
    |Q_in(t) - Q_in(t - win)| / Q_in  < rel (1 %)     wall delivery settled       [meeting 4.5]
    |m(t)    - m(t - win)|    / m     < rel (1 %)     interfacial transfer settled [meeting 4.5]
    |dE_w/dt| / Q_ext                 < 3 %           the wall is the slow element  [Seo gate]
    |dH_L/dt| / Q_ext                 < 5 %           liquid charge settled         [Seo gate]
Prints PASS/FAIL per criterion; exit code 0 only when all pass.
"""
import argparse, os, re, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "paper"))
import foamio as fio


def solid_rho_cp(case):
    s = open(f"{case}/constant/solid/thermophysicalProperties").read()
    rho = float(re.search(r"(?m)^\s*rho\s+([-\d.eE+]+)", s).group(1))
    cp = float(re.search(r"(?m)^\s*Cp\s+([-\d.eE+]+)", s).group(1))
    return rho, cp


def slope(t, y, t1, t2):
    k = (t >= t1) & (t <= t2)
    return np.polyfit(t[k], y[k], 1)[0] if k.sum() >= 3 else np.nan


def at(t, y, tt):
    return float(np.interp(tt, t, y))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("case")
    ap.add_argument("--win", type=float, default=60.0); ap.add_argument("--rel", type=float, default=0.01)
    a = ap.parse_args(); c = a.case
    frac = fio.wedge_fraction(fio.geometry(c, "solid"))
    W = fio.wall_fluxes(c)
    tq = W["tankWall"][0]
    Qext = sum(np.interp(tq, *W[p]) for p in ("tankWall", "bottom", "top") if p in W) / frac
    Qin = -np.interp(tq, *W["solid_to_cryogen"]) / frac
    h, inv = fio.fo_table(c, "cryogen", "inventory", "volFieldValue.dat")
    col = {k: i for i, k in enumerate(h)}
    ti = inv[:, 0]
    HL = inv[:, col["volIntegrate(alphaRhoHL)"]] / frac; HV = inv[:, col["volIntegrate(alphaRhoHG)"]] / frac
    mdot = inv[:, col["volIntegrate(mDot)"]] / frac
    hs, si = fio.fo_table(c, "solid", "solidInventory", "volFieldValue.dat")
    rho, cp = solid_rho_cp(c)
    Ew = rho * cp * si[:, 1] / frac
    t2 = min(tq[-1], ti[-1], si[-1, 0]); t1 = t2 - a.win
    if t1 < max(tq[0], ti[0]):
        sys.exit(f"record too short: {t2:g} s, need a {a.win:g} s window")
    Qe, Qi = at(tq, Qext, t2), at(tq, Qin, t2)
    dEw = slope(si[:, 0], Ew, t1, t2); dHL = slope(ti, HL, t1, t2); dHV = slope(ti, HV, t1, t2)
    m2, m1 = at(ti, mdot, t2), at(ti, mdot, t1)
    rows = [
        ("Q_in change / win", abs(Qi - at(tq, Qin, t1)) / max(abs(Qi), 1e-30), a.rel),
        ("m_evap change / win", abs(m2 - m1) / max(abs(m2), 1e-30), a.rel),
        ("|dE_w/dt| / Q_ext", abs(dEw) / Qe, 0.03),
        ("|dH_L/dt| / Q_ext", abs(dHL) / Qe, 0.05),
    ]
    print(f"{c}: window {t1:g} .. {t2:g} s (wedge fraction {frac:.5f})")
    print(f"  Q_ext {Qe:.4g} W   Q_in {Qi:.4g} W   dE_w/dt {dEw:.4g} W   dH_L/dt {dHL:.4g} W   "
          f"dH_V/dt {dHV:.4g} W   m_evap {m2*1e3:.4g} g/s")
    ok = True
    for name, v, tol in rows:
        p = v < tol; ok &= bool(p)
        print(f"  {'PASS' if p else 'FAIL'}  {name:22s} {100*v:7.3f} %  (< {100*tol:g} %)")
    print("GATE PASSED: close the valve (tools/close_valve.py)" if ok else "gate not passed: keep running vented")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
