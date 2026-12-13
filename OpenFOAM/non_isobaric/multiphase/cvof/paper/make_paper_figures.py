#!/usr/bin/env python3
"""Figures of the interface-H2 paper (vector PDF), from the cases registered in cases.json.

    python3 make_paper_figures.py <outdir> [figure ...]      # default: all
    PREVIEW_PNG=1 python3 make_paper_figures.py /tmp/figs fields

Every observable is computed from the WRITTEN FIELDS by state.py with the same code for the
VoF and the Euler-Euler (E-E) case, so the comparison is like-for-like.  A case that is not
available yet is drawn as a grey 'data pending' panel, so the paper always compiles.

Figure set (see interface-H2-paper/reports/FIGURE_PLAN.md for the argument of each):
  schematic        Fig. 1  tanks, regions, interface, protocol (vented -> gate -> sealed)
  aydelott         Fig. 2  validation: p(t) against Aydelott (1967), 2-3 tests, grid band
  pseudo_steady    Fig. 3  approach to the pseudo-steady state (vented leg): eta_w, m_net, h_IL
  pressure         Fig. 4  sealed period: p - p0, VoF vs E-E, three tanks
  profiles_<tank>  Fig. 5  T(z) core column, liquid and vapour, VoF vs E-E, at the profile times
  fields_<tank>    Fig. 6  interface region: T, log speed, contact line, m''(r), VoF vs E-E
  layers           Fig. 7  interfacial thermal layers: theta(z - z_i) and delta_L, delta_V (t)
  h_interface      Fig. 8  h_IL, h_IV (t) and Nu-Ra against simple-model correlations
  wall_heat        Fig. 9  inner-wall heat flux q(z) and eta_w(t), VoF vs E-E
  evaporation      Fig. 10 evaporation, condensation and net rate vs time, VoF vs E-E
  cost             Fig. 11 core-hours per simulated second vs pressure error, per model

Conventions (same as the Seo paper, palette validated there): models are categorical slots
(VoF = slot 1 blue, E-E = slot 2 orange), times are a one-hue blue ramp, experiments are black
markers, every curve also gets a direct label.
"""
import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import foamio as fio      # noqa: E402
import state as st        # noqa: E402

REG = json.load(open(os.path.join(HERE, "cases.json")))
MODELS = ["vof", "ee"]
MCOLOR = {"vof": "#2a78d6", "ee": "#eb6834"}
MLABEL = {"vof": "VoF", "ee": "Euler-Euler"}
MLS = {"vof": "-", "ee": "--"}
RAMP = ["#86b6ef", "#3987e5", "#1c5cab", "#0d366b"]
INK, INK2, GRID, PEND = "#0b0b0b", "#52514e", "#e4e3df", "#9a9893"
TANKS3 = ["H2_LF95", "H2_LF30", "N2_K80"]

plt.rcParams.update({"font.family": "STIXGeneral", "mathtext.fontset": "stix",
                     "font.size": 8, "axes.labelsize": 8, "legend.fontsize": 7,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.edgecolor": INK2,
                     "axes.linewidth": 0.6, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.labelcolor": INK, "axes.grid": True, "grid.color": GRID,
                     "grid.linewidth": 0.5, "lines.linewidth": 1.2, "pdf.fonttype": 42,
                     "savefig.bbox": "tight", "savefig.pad_inches": 0.02})
COL1, COL2 = 3.5, 7.0                                     # in: single and double column


# ----------------------------------------------------------------------------- registry
def case_path(key):
    c = REG["cases"].get(key)
    if not c or str(c["path"]).startswith("TO-FILL"):
        return None
    p = os.path.expanduser(c["path"])
    p = p if os.path.isabs(p) else os.path.normpath(os.path.join(HERE, p))
    return p if os.path.isdir(p) else None


def case_of(tank, model, suffix=""):
    return f"{tank}_{'VoF' if model == 'vof' else 'EE'}{suffix}"


def tank(t):
    return REG["tanks"][t]


def tsat_fn(tk):
    A, B, C = tank(tk)["antoine"]
    return lambda p: B / (np.log(p) - A) - C


def available(key):
    p = case_path(key)
    if p is None:
        return None
    m = REG["cases"][key]["model"]
    try:
        return p if fio.written_times(p, "cryogen", "T" if m == "vof" else "T.liquid") else None
    except Exception:
        return None


# ----------------------------------------------------------------------------- series cache
def series(key):
    """Diagnostics at every written time of a case (incremental JSON cache)."""
    p = available(key)
    if p is None:
        return None
    c = REG["cases"][key]; tk = c["tank"]; m = c["model"]
    os.makedirs(fio.CACHE, exist_ok=True)
    f = os.path.join(fio.CACHE, f"series_{key}.json")
    S = json.load(open(f)) if os.path.exists(f) else {"path": p, "rows": {}}
    if S.get("path") != p:
        S = {"path": p, "rows": {}}
    for tn in fio.written_times(p, "cryogen", "T" if m == "vof" else "T.liquid"):
        if tn in S["rows"]:
            continue
        try:
            X = st.load(p, m, float(tn), tank(tk)["fluid"])
            D = st.diagnostics(X, tsat_fn(tk))
            try:
                W = st.wall_heat(p, float(tn), D["zi"])
                D.update(eta=W["eta"], Q_wet=W["Q_wet"], Q_dry=W["Q_dry"], Q_ext=sum(W["Q_ext"].values()))
            except Exception as e:                      # wallHeatFlux not written at this time
                D.update(eta=np.nan, wall_error=str(e)[:80])
            S["rows"][tn] = {k: (float(v) if isinstance(v, (int, float, np.floating)) else v) for k, v in D.items()}
        except Exception as e:
            print(f"  {key} t={tn}: skipped ({e})", file=sys.stderr)
    json.dump(S, open(f, "w"))
    rows = [S["rows"][k] for k in sorted(S["rows"], key=float)]
    t0 = c.get("t0") or 0.0
    keys = sorted({k for r in rows for k, v in r.items() if not isinstance(v, str)})
    out = {k: np.array([r.get(k, np.nan) for r in rows], dtype=float) for k in keys} if rows else None
    if out:
        out["t"] = out["t"] - t0
    return out


# ----------------------------------------------------------------------------- helpers
def _save(fig, f, exact=False):
    if any("SMOKE" in c.get("note", "") for k, c in REG["cases"].items() if case_path(k)):
        fig.text(0.5, 0.5, "PRELIMINARY: smoke-test data", ha="center", va="center", rotation=20,
                 fontsize=16, color="#d03b3b", alpha=0.25, zorder=100)
    kw = dict(bbox_inches=fig.bbox_inches) if exact else {}
    fig.savefig(f, **kw)
    if os.environ.get("PREVIEW_PNG"):
        fig.savefig(f[:-4] + ".png", dpi=200, **kw)
    plt.close(fig)
    return f


def pending(ax, what="data pending"):
    ax.set_facecolor("#f6f5f2")
    ax.text(0.5, 0.5, what, transform=ax.transAxes, ha="center", va="center",
            fontsize=7, color=PEND, style="italic", wrap=True)
    ax.tick_params(labelbottom=False, labelleft=False); ax.grid(False)


def title(ax, s):
    ax.set_title(s, fontsize=8, color=INK, loc="left")


def model_legend(ax, **kw):
    from matplotlib.lines import Line2D
    h = [Line2D([], [], color=MCOLOR[m], ls=MLS[m], label=MLABEL[m]) for m in MODELS]
    ax.legend(handles=h, frameon=False, **kw)


# ----------------------------------------------------------------------------- Fig. 1
def schematic(outdir):
    """Tank outlines to scale (each panel its own scale), regions and the run protocol."""
    fig = plt.figure(figsize=(COL2, 2.6))
    specs = [("H2_LF95", 0.055), ("H2_LF30", 0.20), ("N2_K80", 0.345)]
    for tk, x0 in specs:
        T = tank(tk); ax = fig.add_axes([x0, 0.14, 0.085, 0.74])
        R, H, w, zf, zi = T["R"], T["H"], T["wall"], T["z_floor"], T["z_int"]
        ax.add_patch(plt.Rectangle((0, zf), R, zi - zf, color="#cfe0f6"))           # liquid
        ax.add_patch(plt.Rectangle((0, zi), R, H + zf - zi, color="#fbe3d2"))       # vapour
        for rect in ((R, 0, w, H + 2 * zf), (0, 0, R + w, zf), (0, H + zf, R + w, zf)):
            ax.add_patch(plt.Rectangle(rect[:2], rect[2], rect[3], color="#8d8b86"))  # wall
        ax.plot([0, R], [zi, zi], color=INK, lw=0.6)
        ax.plot([0, 0], [0, H + 2 * zf], color=INK2, lw=0.6, ls="-.")
        ax.set_xlim(-0.05 * R, 1.45 * (R + w)); ax.set_ylim(-0.02 * H, 1.04 * (H + 2 * zf))
        ax.set_aspect("auto"); ax.grid(False); ax.tick_params(labelsize=6)
        ax.set_xlabel("r / m", fontsize=7); title(ax, T["label"])
        ax.annotate(r"$U_\mathrm{ext}$", xy=(R + w, 0.5 * H), xytext=(R + w + 0.12 * R, 0.5 * H),
                    fontsize=6, arrowprops=dict(arrowstyle="<-", lw=0.6), va="center", ha="left")
        if x0 < 0.1:
            ax.set_ylabel("z / m", fontsize=7)
    # protocol
    ax = fig.add_axes([0.47, 0.18, 0.5, 0.66]); ax.grid(False)
    ax.set_xlim(0, 10); ax.set_ylim(0, 4); ax.axis("off")
    boxes = [(0.2, "vented (isobaric)\nleg: wall and\nliquid reach the\npseudo-steady state", "#e8f0fb"),
             (3.6, "gate: change\n< 1 % in 60 s\n(eta_w, m, h_IL)", "#fff3d6"),
             (6.95, "sealed (non-\nisobaric) period:\nminutes, VoF vs E-E\nfrom the same state", "#fde8dc")]
    for x, s, c in boxes:
        ax.add_patch(plt.Rectangle((x, 0.8), 2.9, 2.6, color=c, ec=INK2, lw=0.6))
        ax.text(x + 1.45, 2.1, s, ha="center", va="center", fontsize=6.5, color=INK)
    for x in (3.12, 6.52):
        ax.annotate("", xy=(x + 0.4, 2.1), xytext=(x, 2.1), arrowprops=dict(arrowstyle="->", lw=0.8))
    ax.text(5, 0.3, "initialisation options: steady wall profile, reduced-model IC, wall "
            r"$\rho c_p$ scaling, coarse$\rightarrow$fine mapping", ha="center", fontsize=6, color=INK2)
    return _save(fig, os.path.join(outdir, "schematic.pdf"), exact=True)


# ----------------------------------------------------------------------------- Fig. 2
def aydelott(outdir):
    tests = REG["aydelott"].get("tests", {})
    n = max(1, len(tests))
    fig, axs = plt.subplots(1, n, figsize=(COL2 if n > 1 else COL1, 2.4), squeeze=False)
    if not tests:
        pending(axs[0, 0], "Aydelott (1967): tests not chosen yet\n(verification/Aydelott_1967/README.md)")
    for ax, (name, T) in zip(axs[0], tests.items()):
        ok = False
        csv = os.path.normpath(os.path.join(HERE, T.get("csv", "")))
        if os.path.exists(csv):
            d = np.genfromtxt(csv, delimiter=",", names=True)
            ax.plot(d["t_s"], d["p_Pa"] / 1e3, "o", ms=2.5, mfc="none", color=INK, label="Aydelott (1967)")
            ok = True
        for lvl, ls in (("coarse", ":"), ("medium", "-"), ("fine", "--")):
            p = T.get("grid", {}).get(lvl)
            p = os.path.normpath(os.path.join(HERE, p)) if p else None
            if p and os.path.isdir(p):
                try:
                    h, a = fio.fo_table(p, "cryogen", "probes", "p")
                    ax.plot(a[:, 0], a[:, -1] / 1e3, ls, color=MCOLOR["vof"], lw=1.0, label=f"VoF ({lvl})")
                    ok = True
                except FileNotFoundError:
                    pass
        if not ok:
            pending(ax)
        ax.set_xlabel("Time / s"); ax.set_ylabel("Pressure / kPa"); title(ax, name)
        ax.legend(frameon=False, fontsize=6)
    fig.tight_layout()
    return _save(fig, os.path.join(outdir, "aydelott.pdf"))


# ----------------------------------------------------------------------------- Fig. 3
def pseudo_steady(outdir, key="H2_LF95_VoF_vent", gate=0.01, window=60.0):
    S = series(key)
    fig, axs = plt.subplots(1, 3, figsize=(COL2, 2.2))
    items = (("eta", r"$\eta_w$", 1.0), ("m_net", r"$\dot m_\mathrm{net}$ / g s$^{-1}$", 1e3),
             ("hIL", r"$h_{IL}$ / W m$^{-2}$ K$^{-1}$", 1.0))
    for ax, (k, lab, f) in zip(axs, items):
        ax.set_xlabel("Time (vented) / s"); ax.set_ylabel(lab)
        if S is None or k not in S:
            pending(ax); continue
        t, y = S["t"], S[k] * f
        ax.plot(t, y, color=MCOLOR["vof"])
        # gate: relative change over the last `window` s
        if len(t) > 2 and t[-1] - t[0] > window:
            y1 = np.interp(t[-1] - window, t, y)
            ch = abs(y[-1] - y1) / max(abs(y[-1]), 1e-30)
            ax.axvspan(t[-1] - window, t[-1], color="#fff3d6", lw=0)
            ax.text(0.97, 0.06, f"change {100*ch:.1f} % / {window:.0f} s", transform=ax.transAxes,
                    ha="right", fontsize=6, color=INK2)
    fig.tight_layout()
    return _save(fig, os.path.join(outdir, "pseudo_steady.pdf"))


# ----------------------------------------------------------------------------- Fig. 4
def pressure(outdir, tanks=TANKS3):
    fig, axs = plt.subplots(1, len(tanks), figsize=(COL2, 2.3), squeeze=False)
    for ax, tk in zip(axs[0], tanks):
        drawn = False
        for m in MODELS:
            S = series(case_of(tk, m))
            if S is None or len(S["t"]) < 2:
                continue
            ax.plot(S["t"], (S["pV"] - S["pV"][0]) / 1e3, MLS[m], color=MCOLOR[m], label=MLABEL[m])
            drawn = True
        if not drawn:
            pending(ax)
        ax.set_xlabel("Time / s"); title(ax, tank(tk)["label"])
    axs[0, 0].set_ylabel(r"$p - p_0$ / kPa"); model_legend(axs[0, 0], loc="upper left")
    fig.tight_layout()
    return _save(fig, os.path.join(outdir, "pressure.pdf"))


# ----------------------------------------------------------------------------- Fig. 5
def profiles(outdir, tk="H2_LF95", times=None, zoom=0.3):
    """Core-column T(z) at the profile times. Left: whole liquid; middle: +-zoom around the
    interface (both phases); right: whole vapour.  VoF solid, E-E dashed, times = ramp."""
    times = times or REG["times"]["profiles"]
    fig, axs = plt.subplots(1, 3, figsize=(COL2, 3.0), gridspec_kw=dict(width_ratios=[1, 1.2, 1]))
    T = tank(tk); drawn = False
    for m in MODELS:
        key = case_of(tk, m); p = available(key)
        if p is None:
            continue
        t0 = REG["cases"][key].get("t0") or 0.0
        for i, tt in enumerate(times):
            try:
                X = st.load(p, m, t0 + tt, T["fluid"])
            except FileNotFoundError:
                continue
            rs, zs, G = st.grid(X); rc = 0.6 * rs.max()
            zi = st.interface_z(rs, zs, G, rc)
            TL = st.column(rs, zs, G, "TL", 0, rc); TV = st.column(rs, zs, G, "TV", 0, rc)
            c = RAMP[min(i, len(RAMP) - 1)]
            lq, vp = zs < zi, zs > zi
            axs[0].plot(TL[lq], zs[lq], MLS[m], color=c, lw=1.0)
            axs[2].plot(TV[vp], zs[vp], MLS[m], color=c, lw=1.0)
            near = np.abs(zs - zi) < zoom
            Tz = np.where(lq, TL, TV)
            axs[1].plot(Tz[near], (zs[near] - zi) * 1e3, MLS[m], color=c, lw=1.0,
                        label=f"{tt:g} s" if m == "vof" else None)
            drawn = True
    if not drawn:
        for ax in axs:
            pending(ax)
    axs[0].set_ylabel("Height / m"); axs[0].set_xlabel("Liquid T / K"); title(axs[0], "(a) liquid")
    axs[1].set_ylabel(r"$z - z_i$ / mm"); axs[1].set_xlabel("T / K"); title(axs[1], "(b) interface region")
    axs[2].set_xlabel("Vapour T / K"); title(axs[2], "(c) vapour")
    if drawn:
        axs[1].axhline(0, color=INK, lw=0.6); axs[1].legend(frameon=False, fontsize=6, loc="lower right")
        model_legend(axs[2], loc="lower right", fontsize=6)
    fig.tight_layout()
    return _save(fig, os.path.join(outdir, f"profiles_{tk}.pdf"))


# ----------------------------------------------------------------------------- Fig. 6
def _uniform(rs, zs, A, nr=160, nz=200, rl=None, zl=None):
    rl = rl or (rs.min(), rs.max()); zl = zl or (zs.min(), zs.max())
    ru = np.linspace(max(rl[0], rs.min()), min(rl[1], rs.max()), nr)
    zu = np.linspace(max(zl[0], zs.min()), min(zl[1], zs.max()), nz)
    B = np.array([np.interp(ru, rs, row) for row in np.nan_to_num(A)])
    return ru, zu, np.array([np.interp(zu, zs, col) for col in B.T]).T


def fields(outdir, tk="H2_LF95", t=None, half=None, zoom_r=None, zoom_z=None):
    """Interface region of one tank at one time, a row per model (VoF top, E-E bottom):
    (a) T, liquid and vapour on separate single-hue scales, with streamlines;
    (b) speed |u| on a log scale with streamlines (one shared colour bar);
    (c) contact-line region: speed with isotherms;
    (d) interfacial mass flux m''(r), both models on one axis (symlog).
    The tall LH2 tank is shown as a window of +-half around the interface over the full radius
    (the whole tank is 12x taller than wide and would leave the interface one pixel thick)."""
    from matplotlib.colors import LinearSegmentedColormap, LogNorm
    T = tank(tk)
    t = REG["times"]["fields"] if t is None else t
    R = T["R"]; half = half or min(0.4 * R, 0.5 * T["H"])
    zoom_r = zoom_r or 0.06 * R; zoom_z = zoom_z or (-0.04 * R, 0.02 * R)
    cmL = LinearSegmentedColormap.from_list("liq", ["#eaf2fc", "#86b6ef", "#1c5cab", "#0d366b"])
    cmV = LinearSegmentedColormap.from_list("vap", ["#fdf0e6", "#f5b78f", "#eb6834", "#8a2f0b"])
    cmU = LinearSegmentedColormap.from_list("spd", ["#f2faf6", "#9fdcbf", "#1baf7a", "#0b5d3f", "#06301f"])
    fig = plt.figure(figsize=(17 / 2.54, 14 / 2.54))
    rows = {"vof": 0.56, "ee": 0.09}; H_ = 0.36
    axD = fig.add_axes([0.865, 0.09, 0.125, 0.83])
    axD.axhline(0, color=INK2, lw=0.6)
    loaded = {}
    for m in MODELS:
        key = case_of(tk, m); p = available(key)
        y0 = rows[m]
        axA = fig.add_axes([0.085, y0, 0.175, H_]); axB = fig.add_axes([0.37, y0, 0.175, H_])
        axC = fig.add_axes([0.66, y0, 0.105, H_])
        for ax, s in ((axA, "(a) temperature"), (axB, "(b) speed"), (axC, "(c) contact line")):
            title(ax, s)
        fig.text(0.004, y0 + H_ / 2, MLABEL[m], rotation=90, va="center", fontsize=8, color=MCOLOR[m], weight="bold")
        if p is None:
            for ax in (axA, axB, axC):
                pending(ax, f"{MLABEL[m]}: data pending")
            continue
        t0 = REG["cases"][key].get("t0") or 0.0
        X = st.load(p, m, t0 + t, T["fluid"])
        t_shown = X["t"] - t0
        rs, zs, G = st.grid(X)
        zi = st.interface_z(rs, zs, G, 0.6 * rs.max())
        Rm, Zm = rs, (zs - zi) * 1e3                                  # m and mm from the interface
        liq = G["alpha"] >= 0.5
        TL = np.where(liq, G["TL"], np.nan); TV = np.where(~liq, G["TV"], np.nan)
        SP = np.hypot(G["Ur"], G["Uz"]) * 1e3
        nU = LogNorm(vmin=1e-2, vmax=max(1.0, np.nanpercentile(SP, 99.9)))
        win = np.abs(Zm) <= half * 1e3
        def streams(ax, rl, zl, colour, lw, dens):
            for phase in (liq, ~liq):
                ru, zu, Ru = _uniform(Rm, Zm, np.where(phase, G["Ur"], 0.0), rl=rl, zl=zl)
                _, _, Rz = _uniform(Rm, Zm, np.where(phase, G["Uz"], 0.0), rl=rl, zl=zl)
                _, _, M = _uniform(Rm, Zm, phase.astype(float), rl=rl, zl=zl)
                # axes are (m, mm): u_z in mm/s so the streamlines follow the drawn geometry
                ax.streamplot(ru, zu, np.where(M > 0.5, Ru, np.nan), np.where(M > 0.5, Rz * 1e3, np.nan),
                              density=dens, color=colour, linewidth=lw, arrowsize=0.45)
        full = ((0, Rm.max()), (-half * 1e3, half * 1e3))
        zoomw = ((Rm.max() - zoom_r, Rm.max()), (zoom_z[0] * 1e3, zoom_z[1] * 1e3))
        mL = axA.pcolormesh(Rm, Zm[win], TL[win], cmap=cmL, shading="nearest", rasterized=True)
        mV = axA.pcolormesh(Rm, Zm[win], TV[win], cmap=cmV, shading="nearest", rasterized=True)
        try:
            streams(axA, *full, INK2, 0.3, 1.0)
        except Exception:
            pass
        for ax, (rl, zl), dens in ((axB, full, 1.0), (axC, zoomw, 1.4)):
            mU = ax.pcolormesh(Rm, Zm, np.clip(SP, 1e-2, None), cmap=cmU, norm=nU, shading="nearest", rasterized=True)
            try:
                streams(ax, rl, zl, INK, 0.35, dens)
            except Exception:
                pass
        if np.isfinite(TL).sum() > 4:
            axC.contour(Rm, Zm, TL, levels=8, colors="white", linewidths=0.5)
        if np.isfinite(TV).sum() > 4:
            axC.contour(Rm, Zm, TV, levels=6, colors="white", linewidths=0.5, linestyles="--")
        for ax, (rl, zl) in ((axA, full), (axB, full), (axC, zoomw)):
            ax.axhline(0, color=INK, lw=0.6); ax.set_xlim(*rl); ax.set_ylim(*zl); ax.set_xlabel("Radius / m")
        axB.add_patch(plt.Rectangle((zoomw[0][0], zoomw[1][0]), zoom_r, zoomw[1][1] - zoomw[1][0],
                                    fill=False, ec=INK, lw=0.6, ls="--"))
        axA.set_ylabel(r"$z - z_i$ / mm"); axB.tick_params(labelleft=False)
        ca1 = fig.add_axes([0.265, y0, 0.007, 0.16]); ca2 = fig.add_axes([0.265, y0 + 0.20, 0.007, 0.16])
        caU = fig.add_axes([0.55, y0, 0.007, H_])
        for mm, ca, lab in ((mL, ca1, "Liquid T / K"), (mV, ca2, "Vapour T / K"),
                            (mU, caU, r"$|\mathbf{u}|$ / mm s$^{-1}$")):
            cb = fig.colorbar(mm, cax=ca); cb.set_label(lab, fontsize=6); cb.ax.tick_params(labelsize=5.5)
            if ca is not caU:                     # absolute K, no offset text (it collides with titles)
                from matplotlib.ticker import FormatStrFormatter, MaxNLocator
                cb.locator = MaxNLocator(3); cb.formatter = FormatStrFormatter("%.4f"); cb.update_ticks()
        r, md = st.interfacial_flux(X)
        loaded.setdefault("mdmax", 0.0); loaded["mdmax"] = max(loaded["mdmax"], np.nanmax(np.abs(md)) * 1e6)
        axD.plot(r, md * 1e6, MLS[m], color=MCOLOR[m], lw=1.1, label=MLABEL[m])
        loaded[m] = True
    if not [k for k in loaded if k in MODELS]:
        pending(axD)
    else:
        axD.set_yscale("symlog", linthresh=max(1e-3, 0.05 * loaded["mdmax"]))
        axD.legend(frameon=False, fontsize=6, loc="upper left")
    axD.set_xlabel("Radius / m"); axD.set_ylabel(r"$\dot m''$ / mg m$^{-2}$ s$^{-1}$", labelpad=1)
    axD.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    axD.tick_params(axis="y", labelsize=6)
    title(axD, "(d) interface")
    shown = locals().get("t_shown", t)
    fig.text(0.075, 0.975, f"{T['label']}, t = {shown:.4g} s" + ("" if abs(shown - t) < 1 else f" (requested {t:g} s: latest written)"),
             fontsize=8, color=INK)
    return _save(fig, os.path.join(outdir, f"fields_{tk}.pdf"), exact=True)


# ----------------------------------------------------------------------------- Fig. 7
def layers(outdir, tanks=TANKS3):
    fig, axs = plt.subplots(1, 2, figsize=(COL2, 2.4))
    drawn = False
    for tk, mk in zip(tanks, ("o", "s", "^")):
        for m in MODELS:
            S = series(case_of(tk, m))
            if S is None:
                continue
            axs[0].plot(S["t"], S["dL"] * 1e3, MLS[m], marker=mk, ms=2.5, color=MCOLOR[m], lw=1.0)
            axs[1].plot(S["t"], S["dV"] * 1e3, MLS[m], marker=mk, ms=2.5, color=MCOLOR[m], lw=1.0)
            drawn = True
    if not drawn:
        for ax in axs:
            pending(ax)
    for ax, s in zip(axs, (r"(a) liquid layer $\delta_L$", r"(b) vapour layer $\delta_V$")):
        ax.set_xlabel("Time / s"); ax.set_ylabel("Thickness / mm"); title(ax, s)
    if drawn:
        model_legend(axs[0], loc="upper left", fontsize=6)
    fig.tight_layout()
    return _save(fig, os.path.join(outdir, "layers.pdf"))


# ----------------------------------------------------------------------------- Fig. 8
def h_interface(outdir, tanks=TANKS3):
    """h_IL, h_IV vs time, and Nu-Ra of the liquid layer under the interface against the
    correlations used by simple models (horizontal-plate natural convection; reference lines
    only -- the choice of correlation is the authors' and must be confirmed)."""
    fig, axs = plt.subplots(1, 3, figsize=(COL2, 2.3))
    drawn = False
    for tk, mk in zip(tanks, ("o", "s", "^")):
        for m in MODELS:
            S = series(case_of(tk, m))
            if S is None:
                continue
            axs[0].plot(S["t"], S["hIL"], MLS[m], marker=mk, ms=2.5, color=MCOLOR[m], lw=1.0)
            axs[1].plot(S["t"], S["hIV"], MLS[m], marker=mk, ms=2.5, color=MCOLOR[m], lw=1.0)
            drawn = True
    if not drawn:
        for ax in axs[:2]:
            pending(ax)
    pending(axs[2], "Nu-Ra: needs the production runs\n(computed from h_IL, delta_L and\nthe fluid properties)")
    for ax, s, y in ((axs[0], "(a) liquid side", r"$h_{IL}$ / W m$^{-2}$ K$^{-1}$"),
                     (axs[1], "(b) vapour side", r"$h_{IV}$ / W m$^{-2}$ K$^{-1}$")):
        ax.set_xlabel("Time / s"); ax.set_ylabel(y); title(ax, s)
    title(axs[2], "(c) Nu-Ra")
    if drawn:
        model_legend(axs[0], loc="upper right", fontsize=6)
    fig.tight_layout()
    return _save(fig, os.path.join(outdir, "h_interface.pdf"))


# ----------------------------------------------------------------------------- Fig. 9
def wall_heat(outdir, tk="H2_LF95", t=None, dz_bin=None):
    T = tank(tk); t = REG["times"]["fields"] if t is None else t
    fig, axs = plt.subplots(1, 2, figsize=(COL2, 2.6), gridspec_kw=dict(width_ratios=[1.3, 1]))
    drawn = False
    for m in MODELS:
        key = case_of(tk, m); p = available(key)
        if p is None:
            continue
        t0 = REG["cases"][key].get("t0") or 0.0
        X = st.load(p, m, t0 + t, T["fluid"]); rs, zs, G = st.grid(X)
        zi = st.interface_z(rs, zs, G, 0.6 * rs.max())
        try:
            W = st.wall_heat(p, t0 + t, zi)
        except Exception as e:
            print(f"  wall_heat {key}: {e}", file=sys.stderr); continue
        z, q, A = W["z"], W["q"], W["A"]
        b = dz_bin or (T["H"] / 400.0)
        edges = np.arange(z.min(), z.max() + b, b)
        k = np.digitize(z, edges)
        zc = np.array([z[k == i].mean() for i in np.unique(k)])
        qc = np.array([(q * A)[k == i].sum() / A[k == i].sum() for i in np.unique(k)])
        axs[0].plot(qc, zc - zi, MLS[m], color=MCOLOR[m], label=MLABEL[m])
        S = series(key)
        if S is not None:
            axs[1].plot(S["t"], S["eta"], MLS[m], color=MCOLOR[m])
        drawn = True
    if not drawn:
        for ax in axs:
            pending(ax)
    axs[0].axhline(0, color=INK, lw=0.6); axs[0].set_xscale("symlog", linthresh=1.0)
    axs[0].set_xlabel(r"Inner-wall heat flux $q_w$ / W m$^{-2}$"); axs[0].set_ylabel(r"$z - z_i$ / m")
    title(axs[0], "(a) inner wall"); axs[1].set_xlabel("Time / s"); axs[1].set_ylabel(r"$\eta_w$")
    title(axs[1], "(b) wall heat partition")
    if drawn:
        model_legend(axs[0], loc="upper right", fontsize=6)
    fig.tight_layout()
    return _save(fig, os.path.join(outdir, f"wall_heat_{tk}.pdf"))


# ----------------------------------------------------------------------------- Fig. 10
def evaporation(outdir, tanks=TANKS3):
    fig, axs = plt.subplots(1, len(tanks), figsize=(COL2, 2.3), squeeze=False)
    for ax, tk in zip(axs[0], tanks):
        drawn = False
        for m in MODELS:
            S = series(case_of(tk, m))
            if S is None or "m_net" not in S:
                continue
            ax.plot(S["t"], S["m_net"] * 1e3, MLS[m], color=MCOLOR[m], label=f"{MLABEL[m]} net")
            ax.plot(S["t"], S["m_evap"] * 1e3, MLS[m], color=MCOLOR[m], lw=0.6, alpha=0.6)
            ax.plot(S["t"], -S["m_cond"] * 1e3, MLS[m], color=MCOLOR[m], lw=0.6, alpha=0.6)
            drawn = True
        if not drawn:
            pending(ax)
        ax.axhline(0, color=INK2, lw=0.5); ax.set_xlabel("Time / s"); title(ax, tank(tk)["label"])
    axs[0, 0].set_ylabel(r"Mass transfer rate / g s$^{-1}$"); model_legend(axs[0, 0], loc="upper left", fontsize=6)
    fig.tight_layout()
    return _save(fig, os.path.join(outdir, "evaporation.pdf"))


# ----------------------------------------------------------------------------- Fig. 11
def cost(outdir, tanks=TANKS3):
    fig, ax = plt.subplots(figsize=(COL1, 2.4))
    drawn = False
    for tk, mk in zip(tanks, ("o", "s", "^")):
        for m in MODELS:
            p = available(case_of(tk, m))
            if p is None:
                continue
            ch, span = fio.cpu_hours(p)
            if span > 0:
                ax.plot(span, ch / span, mk, color=MCOLOR[m], ms=4)
                drawn = True
    if not drawn:
        pending(ax)
    ax.set_xlabel("Simulated time / s"); ax.set_ylabel(r"Core-hours per simulated second")
    ax.set_yscale("log"); model_legend(ax, fontsize=6)
    fig.tight_layout()
    return _save(fig, os.path.join(outdir, "cost.pdf"))


ALL = {"schematic": schematic, "aydelott": aydelott, "pseudo_steady": pseudo_steady,
       "pressure": pressure, "profiles": lambda o: [profiles(o, tk) for tk in TANKS3],
       "fields": lambda o: [fields(o, tk) for tk in TANKS3], "layers": layers,
       "h_interface": h_interface, "wall_heat": lambda o: [wall_heat(o, tk) for tk in TANKS3],
       "evaporation": evaporation, "cost": cost}


def main(outdir, which):
    os.makedirs(outdir, exist_ok=True)
    out = []
    for k in which or ALL:
        try:
            r = ALL[k](outdir)
            out += r if isinstance(r, list) else [r]
            print(f"{k}: ok")
        except Exception as e:
            import traceback; traceback.print_exc()
            print(f"{k}: FAILED ({e})", file=sys.stderr)
    return out


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
