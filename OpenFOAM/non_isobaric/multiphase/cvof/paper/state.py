#!/usr/bin/env python3
"""One written time of a VoF or Euler-Euler case -> the same set of arrays and diagnostics.

Why: the paper compares the two multiphase models on identical observables.  Taking every
observable from the WRITTEN FIELDS with the same code (instead of each solver's own function
objects, which differ) makes the comparison like-for-like by construction.

    from state import load, diagnostics
    S = load(case, "vof", t)        # or "ee"
    D = diagnostics(S)

Common state S (cell arrays over the fluid region, concatenated over ranks):
    C (N,3), V (N,), r, z, alpha (liquid volume fraction), T (mixture/phase-weighted),
    TL, TV (phase temperatures; equal to T for VoF), U (mixture velocity), rho, mdot
    (kg/m3/s, + = evaporation), kL, kV (effective conductivities incl. turbulence), p,
    frac (wedge fraction), t (float), model, case.

Field-name conventions
    VoF  (chtMultiRegionCompressibleInterFoam): T, U, alpha.liquid, rho, p, mDot, alphat
    E-E  (chtMultiRegionTwoPhaseEulerFoam): T.liquid, T.gas, U.liquid, U.gas, alpha.liquid,
         thermo:rho.liquid/gas, p, alphat.liquid/gas, interfacial mass transfer iDmdt* (sign
         chosen so that + = evaporation; see EE_DMDT_SIGN).
"""
import glob
import os

import numpy as np

import foamio as fio

# Physical constants of the fluids used in the thesis (molecular conductivity, cp), for the
# effective conductivity k + cp*alphat.  Overridden per case by cases.json ("fluid").
FLUIDS = {
    "H2": dict(kL=9.2359e-2, kV=1.8417e-6 * 40200.4187 / 1.7351, cpL=32406.144, cpV=40200.4187),
    "N2": dict(kL=0.145, kV=7.1737e-3, cpL=2040.959, cpV=1123.117),
}
EE_DMDT_SIGN = -1.0   # iDmdt in thermalPhaseChange is + for condensation onto the liquid (check!)


def _ee_dmdt(case, t, geo):
    root = fio.procs(case)[0]
    cands = sorted(glob.glob(f"{root}/{t}/cryogen/iDmdt*")) + sorted(glob.glob(f"{root}/{t}/cryogen/dmdt*"))
    if not cands:
        return None, None
    name = os.path.basename(cands[0])
    return EE_DMDT_SIGN * fio.internal_field(case, t, "cryogen", name, geo), name


def load(case, model, t, fluid="H2"):
    geo = fio.geometry(case, "cryogen")
    tn = fio.nearest_time(case, t, "cryogen", "T" if model == "vof" else "T.liquid")
    F = lambda n, req=True: fio.internal_field(case, tn, "cryogen", n, geo, required=req)
    S = dict(case=case, model=model, t=float(tn), tname=tn, geo=geo,
             C=np.vstack([g["C"] for g in geo]), V=np.concatenate([g["V"] for g in geo]),
             frac=fio.wedge_fraction(geo))
    fl = FLUIDS[fluid]
    S["alpha"] = F("alpha.liquid")
    S["p"] = F("p")
    if model == "vof":
        S["T"] = F("T"); S["TL"] = S["TV"] = S["T"]
        S["U"] = F("U")
        S["rho"] = F("rho", False)
        S["mdot"] = F("mDot", False)
        at = F("alphat", False); at = np.zeros_like(S["T"]) if at is None else at
        S["kL"] = fl["kL"] + fl["cpL"] * at; S["kV"] = fl["kV"] + fl["cpV"] * at
    elif model == "ee":
        a = S["alpha"]
        S["TL"] = F("T.liquid"); S["TV"] = F("T.gas")
        S["T"] = a * S["TL"] + (1 - a) * S["TV"]
        UL, UG = F("U.liquid"), F("U.gas")
        rl, rg = F("thermo:rho.liquid", False), F("thermo:rho.gas", False)
        if rl is not None and rg is not None:
            S["rho"] = a * rl + (1 - a) * rg
            w = (a * rl)[:, None]; wg = ((1 - a) * rg)[:, None]
            S["U"] = (w * UL + wg * UG) / np.maximum(w + wg, 1e-30)      # mass-weighted
        else:
            S["rho"] = None
            S["U"] = a[:, None] * UL + (1 - a)[:, None] * UG
        S["mdot"], S["mdot_name"] = _ee_dmdt(case, tn, geo)
        atl, atg = F("alphat.liquid", False), F("alphat.gas", False)
        S["kL"] = fl["kL"] + fl["cpL"] * (0 if atl is None else atl)
        S["kV"] = fl["kV"] + fl["cpV"] * (0 if atg is None else atg)
    else:
        raise ValueError(model)
    S["r"] = np.hypot(S["C"][:, 0], S["C"][:, 1]); S["z"] = S["C"][:, 2]
    return S


# ----------------------------------------------------------------------------- structured view
def grid(S, keys=("T", "TL", "TV", "alpha", "mdot", "kL", "kV"), gap=None):
    """Structured (rs, zs, {key: (nz, nr)}) from the cell centres of a 2-D wedge.  Centres are
    clustered by gaps (a fixed rounding stripes graded meshes)."""
    r, z = S["r"], S["z"]
    def cluster(v):
        o = np.argsort(v); sv = v[o]; d = np.diff(sv)
        g = gap or max(1e-6, 0.25 * np.min(d[d > 1e-6]))
        lab = np.concatenate([[0], np.cumsum(d > g)])
        idx = np.empty_like(lab); idx[o] = lab
        return np.array([sv[lab == k].mean() for k in range(lab[-1] + 1)]), idx
    rs, ir = cluster(r); zs, iz = cluster(z)
    G = {}
    for k in keys:
        if S.get(k) is None:
            continue
        a = np.full((len(zs), len(rs)), np.nan); a[iz, ir] = S[k]; G[k] = a
    for k, j in (("Ur", 0), ("Uz", 2)):
        a = np.full((len(zs), len(rs)), np.nan); a[iz, ir] = S["U"][:, j]; G[k] = a
    Vg = np.full((len(zs), len(rs)), np.nan); Vg[iz, ir] = S["V"]; G["V"] = Vg
    return rs, zs, G


# ----------------------------------------------------------------------------- diagnostics
def interface_z(rs, zs, G, r_max=None):
    """Area-weighted mean height of the alpha = 0.5 crossing over the columns r < r_max."""
    zi = []
    for j in range(len(rs)):
        if r_max and rs[j] > r_max:
            continue
        a = G["alpha"][:, j]
        k = np.where((a[:-1] >= 0.5) & (a[1:] < 0.5))[0]
        if len(k):
            k = k[-1]; f = (a[k] - 0.5) / (a[k] - a[k + 1])
            zi.append((rs[j], zs[k] + f * (zs[k + 1] - zs[k])))
    zi = np.array(zi)
    return float(np.average(zi[:, 1], weights=np.maximum(zi[:, 0], 1e-6))) if len(zi) else float("nan")


def column(rs, zs, G, key, r_lo, r_hi):
    """Volume-weighted radial mean of G[key] over r_lo <= r <= r_hi, per height."""
    m = (rs >= r_lo) & (rs <= r_hi)
    w = np.nan_to_num(G["V"][:, m]); a = np.nan_to_num(G[key][:, m])
    return (a * w).sum(axis=1) / np.maximum(w.sum(axis=1), 1e-300)


def layer_thickness(z, T, zi, Tb, Ts, side, theta=0.05):
    """Depth from the interface at which (T - Tb)/(Ts - Tb) falls to theta (thermal layer).
    side = -1 below (liquid), +1 above (vapour).  nan when the layer is not formed."""
    if not np.isfinite(Ts - Tb) or abs(Ts - Tb) < 1e-6:
        return float("nan")
    th = (T - Tb) / (Ts - Tb)
    sel = (z < zi) if side < 0 else (z > zi)
    zz, tt = z[sel], th[sel]
    o = np.argsort(np.abs(zz - zi)); zz, tt = zz[o], tt[o]
    k = np.where(tt < theta)[0]
    return float(abs(zz[k[0]] - zi)) if len(k) else float("nan")


def diagnostics(S, Tsat=None, r_core=None, band=3):
    """Bulk and interfacial quantities of one state.
    Tsat: callable p -> T_s (Antoine of the case); if None, the interface-cell mean T is used.
    r_core: radius of the 'core' column (default: inner 60 % of the radius, away from the wall
    boundary layer), over which interface profiles are averaged.
    band: cells either side of the alpha=0.5 crossing excluded from the gradient fit.

    Returns dict: t, zi, pV, TLb, TVb, Ts, m_evap, m_cond, m_net [kg/s, full tank], qIL, qIV
    [W/m2, + = towards the interface... see below], hIL, hIV [W/m2/K], dL, dV [m], mass [kg]."""
    rs, zs, G = grid(S)
    R = rs.max()
    r_core = r_core or 0.6 * R
    zi = interface_z(rs, zs, G, r_core)
    a, V, frac = S["alpha"], S["V"], S["frac"]
    liq = a >= 0.5
    D = dict(t=S["t"], zi=zi, frac=frac)
    D["pV"] = float(np.average(S["p"][~liq], weights=V[~liq])) if (~liq).any() else float("nan")
    if S.get("rho") is not None:
        wl = a * S["rho"] * V; wv = (1 - a) * S["rho"] * V
        D["mass"] = float((S["rho"] * V).sum() / frac)
    else:
        wl, wv = a * V, (1 - a) * V
        D["mass"] = float("nan")
    D["TLb"] = float((S["TL"] * wl).sum() / wl.sum()); D["TVb"] = float((S["TV"] * wv).sum() / wv.sum())
    D["Ts"] = float(Tsat(D["pV"])) if Tsat else float("nan")
    if S.get("mdot") is not None:
        md = S["mdot"] * V / frac
        D["m_evap"] = float(md[md > 0].sum()); D["m_cond"] = float(-md[md < 0].sum())
        D["m_net"] = D["m_evap"] - D["m_cond"]
    # interface profiles over the core: conductive flux from the interface into each phase
    TL = column(rs, zs, G, "TL", 0, r_core); TV = column(rs, zs, G, "TV", 0, r_core)
    kL = column(rs, zs, G, "kL", 0, r_core); kV = column(rs, zs, G, "kV", 0, r_core)
    Ts = D["Ts"] if np.isfinite(D["Ts"]) else float(np.interp(zi, zs, column(rs, zs, G, "T", 0, r_core)))
    D["Ts"] = Ts
    kz = int(np.searchsorted(zs, zi))
    lo = slice(max(0, kz - band - 3), max(1, kz - band)); hi = slice(kz + band, kz + band + 3)
    def grad(sl, T):
        zz, tt = zs[sl], T[sl]
        return np.polyfit(zz, tt, 1)[0] if len(zz) >= 2 else np.nan
    gL, gV = grad(lo, TL), grad(hi, TV)
    # q_IL: heat conducted from the interface DOWN into the liquid (+ when the liquid is heated
    # from above, dT/dz > 0); q_IV: heat conducted from the vapour DOWN to the interface (+ when
    # the vapour is warmer above, dT/dz > 0).  h = q / |driving difference|.
    D["qIL"] = float(np.nanmean(kL[lo]) * gL); D["qIV"] = float(np.nanmean(kV[hi]) * gV)
    D["hIL"] = D["qIL"] / (Ts - D["TLb"]) if abs(Ts - D["TLb"]) > 1e-4 else float("nan")
    D["hIV"] = D["qIV"] / (D["TVb"] - Ts) if abs(D["TVb"] - Ts) > 1e-4 else float("nan")
    D["dL"] = layer_thickness(zs, TL, zi, D["TLb"], Ts, -1)
    D["dV"] = layer_thickness(zs, TV, zi, D["TVb"], Ts, +1)
    return D


def interfacial_flux(S):
    """Radial distribution of the interfacial mass flux m''(r) [kg/m2/s], + = evaporation."""
    rs, zs, G = grid(S)
    if "mdot" not in G:
        return rs, np.full_like(rs, np.nan)
    dz = np.gradient(zs)
    return rs, np.nansum(G["mdot"] * dz[:, None], axis=0)


def wall_heat(case, t, zi, side_patch="solid_to_cryogen", ext=("tankWall", "top", "bottom")):
    """Heat through the inner wall face, binned in z, and the dry/wet partition.
    Returns dict(z, q [W/m2, + into the fluid], Q_wet, Q_dry [W, full tank], Q_ext {patch: W}, eta)
    eta = 1 - Q_dry,inner / Q_ext,dry : the share of the dry-wall external heat that does NOT
    enter the vapour through the dry inner wall (it is conducted down to the wetted wall)."""
    geo = fio.geometry(case, "solid")
    frac = fio.wedge_fraction(geo)
    tn = fio.nearest_time(case, t, "solid", "T")
    q, C, Sf = fio.patch_field(case, tn, "solid", "wallHeatFlux", side_patch, geo)
    A = np.linalg.norm(Sf, axis=1)
    q = -q                                   # wallHeatFlux on the solid side: + into the solid
    side = np.abs(Sf[:, 2]) < 0.5 * A        # vertical faces
    out = dict(z=C[side, 2], q=q[side], A=A[side])
    out["Q_wet"] = float((q * A)[C[:, 2] < zi].sum() / frac)
    out["Q_dry"] = float((q * A)[C[:, 2] >= zi].sum() / frac)
    Qe = {}; Qe_dry = 0.0
    for p in ext:
        try:
            qe, Ce, Se = fio.patch_field(case, tn, "solid", "wallHeatFlux", p, geo)
        except (ValueError, FileNotFoundError):
            continue
        Ae = np.linalg.norm(Se, axis=1)
        Qe[p] = float((qe * Ae).sum() / frac)
        Qe_dry += float((qe * Ae)[Ce[:, 2] >= zi].sum() / frac)
    out["Q_ext"] = Qe; out["Q_ext_dry"] = Qe_dry
    out["eta"] = 1.0 - out["Q_dry"] / Qe_dry if Qe_dry > 0 else float("nan")
    return out
