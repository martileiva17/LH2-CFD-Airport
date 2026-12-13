#!/usr/bin/env python3
"""LH2 LF 0.95: compressible VoF (this repository's solver) vs the Euler-Euler record, with the energy
budget.  Light post-processing (no OpenFOAM utility).

    python3 compare_lf95_ee.py <vof_case> [<vof_case2> ...] [--ee ../../Kang/tank_h2/LF_95_n3_H2/multiphase_results.csv]
                              [--out figure.png]

Metrics, defined exactly as Antonia's plot_timeseries_comparison.py so the curves are comparable:
  T_wall   solid-region volume mean of T
  T_liquid sum(alpha_l T V) / sum(alpha_l V);   T_vapour likewise with alpha_g
  P        volume mean of p over cells with alpha_g > 0.9
  evap     net interfacial mass-transfer rate, sum(mDot V)  [kg/s, WEDGE]  (sign kept: + evaporation)

Energy budget (full tank, function-object histories every 0.5 s, divided by the wedge fraction):
  Q_ext    heat into the steel from outside (wallFluxes: tankWall + bottom + top)
  Q_in     heat from the steel into the fluid (wallFluxes: solid_to_cryogen, sign flipped)
  dE_w/dt  steel storage, rho_s cp_s d/dt volIntegrate(T)            (solidInventory)
  dH/dt    fluid enthalpy, d/dt volIntegrate(alphaRhoHL + alphaRhoHG) (inventory)
  V_v dp/dt compression work (dpdt on in the vapour)
  wall closure  = (dE_w/dt + Q_in) / Q_ext;   fluid closure = (dH/dt - V_v dp/dt) / Q_in
"""
import argparse, os, re, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "paper"))
import foamio as fio

fio.written_times.__defaults__ = ("cryogen", "T", 30.0)


def metrics(case):
    geo = fio.geometry(case, "cryogen"); gs = fio.geometry(case, "solid")
    Vc = np.concatenate([g["V"] for g in geo]); Vs = np.concatenate([g["V"] for g in gs])
    rows = []
    for tn in fio.written_times(case):
        try:
            F = lambda n, req=True: fio.internal_field(case, tn, "cryogen", n, geo, required=req)
            al, T, p = F("alpha.liquid"), F("T"), F("p")
            md = F("mDot", False)
            Ts = fio.internal_field(case, tn, "solid", "T", gs)
        except (FileNotFoundError, ValueError):
            continue
        ag = 1 - al; wl, wg = al * Vc, ag * Vc; vm = ag > 0.9
        rows.append(dict(t=float(tn), TW=float((Ts * Vs).sum() / Vs.sum()),
                         TL=float((T * wl).sum() / wl.sum()), TV=float((T * wg).sum() / wg.sum()),
                         P=float((p[vm] * Vc[vm]).sum() / Vc[vm].sum()) if vm.any() else np.nan,
                         evap=float((md * Vc).sum()) if md is not None else np.nan))
    return {k: np.array([r[k] for r in rows]) for k in ("t", "TW", "TL", "TV", "P", "evap")} if rows else None


def slope(t, y, t1, t2):
    k = (t >= t1) & (t <= t2)
    return np.polyfit(t[k], y[k], 1)[0] if k.sum() >= 3 else np.nan


def budget(case, windows):
    frac = fio.wedge_fraction(fio.geometry(case, "solid"))
    W = fio.wall_fluxes(case)
    tq = W["tankWall"][0]
    Qext = sum(np.interp(tq, *W[p]) for p in ("tankWall", "bottom", "top") if p in W) / frac
    Qin = -np.interp(tq, *W["solid_to_cryogen"]) / frac
    h, inv = fio.fo_table(case, "cryogen", "inventory", "volFieldValue.dat")
    col = {k: i for i, k in enumerate(h)}
    ti = inv[:, 0]
    Hf = (inv[:, col["volIntegrate(alphaRhoHL)"]] + inv[:, col["volIntegrate(alphaRhoHG)"]]) / frac
    _, si = fio.fo_table(case, "solid", "solidInventory", "volFieldValue.dat")
    s = open(f"{case}/constant/solid/thermophysicalProperties").read()
    rho = float(re.search(r"(?m)^\s*rho\s+([-\d.eE+]+)", s).group(1)); cp = float(re.search(r"(?m)^\s*Cp\s+([-\d.eE+]+)", s).group(1))
    Ew = rho * cp * si[:, 1] / frac
    _, pp = fio.fo_table(case, "cryogen", "probes", "p")
    geo = fio.geometry(case, "cryogen"); Vtank = sum(g["V"].sum() for g in geo) / frac
    Vgas = Vtank - inv[:, col["volIntegrate(alpha.liquid)"]] / frac
    out = []
    for t1, t2 in windows:
        if t2 > min(tq[-1], ti[-1], si[-1, 0]) + 1e-6:
            continue
        k = (tq >= t1) & (tq <= t2)
        qe, qi = Qext[k].mean(), Qin[k].mean()
        dEw = slope(si[:, 0], Ew, t1, t2); dH = slope(ti, Hf, t1, t2)
        dpdt = slope(pp[:, 0], pp[:, -1], t1, t2); vv = np.interp(0.5 * (t1 + t2), ti, Vgas)
        out.append(dict(win=f"{t1:g}-{t2:g}", Qext=qe, Qin=qi, dEw=dEw, dH=dH, pdV=vv * dpdt,
                        wall=(dEw + qi) / qe, fluid=(dH - vv * dpdt) / qi if abs(qi) > 1e-9 else np.nan))
    return out


def ee_series(csv):
    d = np.genfromtxt(csv, delimiter=",", names=True)
    return dict(t=d["Time"], TW=d["T_wall_average"], TL=d["Tl_average"], TV=d["Tv_average"], P=d["P_average"])


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("cases", nargs="+")
    ap.add_argument("--ee", default=os.path.join(HERE, "..", "..", "Kang", "tank_h2", "LF_95_n3_H2", "multiphase_results.csv"))
    ap.add_argument("--out", default="compare_lf95_ee.png")
    ap.add_argument("--win", type=float, default=40.0, help="budget window [s]")
    a = ap.parse_args()
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    E = ee_series(a.ee) if os.path.exists(a.ee) else None
    fig, axs = plt.subplots(2, 3, figsize=(15, 8)); axs = axs.ravel()
    panels = (("T_wall [K]", "TW"), ("T_liquid [K]", "TL"), ("T_vapour [K]", "TV"), ("Pressure [bar]", "P"),
              ("net evaporation [kg/s, wedge]", "evap"))
    for case in a.cases:
        S = metrics(case)
        if S is None:
            print(f"{case}: no complete written times yet"); continue
        lab = os.path.basename(os.path.normpath(case))
        for ax, (tt, k) in zip(axs, panels):
            y = S[k] / 1e5 if k == "P" else S[k]
            ax.plot(S["t"], y, "o-", ms=3, label=f"VoF {lab}")
        print(f"\n{lab}: written 0..{S['t'][-1]:g} s")
        for k in ("TW", "TL", "TV", "P"):
            v = S[k] / 1e5 if k == "P" else S[k]
            print(f"  {k}: {v[0]:.5f} -> {v[-1]:.5f}")
        win = [(w1, w1 + a.win) for w1 in np.arange(0.0, S["t"][-1] + 1e-6 - a.win, a.win)]
        for b in budget(case, win):
            print("  budget {win:>7s} s: Q_ext {q1:7.0f} W  Q_in {q2:7.0f} W  dE_w/dt {e:7.0f} W  dH/dt {h:7.0f} W  "
                  "V dp/dt {pv:6.0f} W | wall closure {wc:5.3f}  fluid closure {fc:5.3f}".format(
                      win=b["win"], q1=b["Qext"], q2=b["Qin"], e=b["dEw"], h=b["dH"], pv=b["pdV"], wc=b["wall"], fc=b["fluid"]))
    if E:
        for ax, (tt, k) in zip(axs[:4], panels[:4]):
            y = E[k] / 1e5 if k == "P" else E[k]
            ax.plot(E["t"], y, "s--", ms=2, color="#d62728", label="Euler-Euler (record)")
        axs[0].axvspan(90, 160, color="#fde8dc", lw=0)
        axs[0].text(92, axs[0].get_ylim()[0], "E-E solid frozen\n(T_wall identical)", fontsize=7, va="bottom")
    for ax, (tt, k) in zip(axs, panels):
        ax.set_title(tt); ax.set_xlabel("time [s]"); ax.grid(alpha=0.3); ax.legend(fontsize=7, frameon=False)
    axs[4].set_yscale("symlog", linthresh=1e-9); axs[5].axis("off")
    fig.suptitle("LF 0.95 LH2 tank: compressible VoF (Peng-Robinson vapour) vs Euler-Euler", y=1.0)
    fig.tight_layout(); fig.savefig(a.out, dpi=150, bbox_inches="tight")
    print(f"\nwrote {a.out}")


if __name__ == "__main__":
    main()
