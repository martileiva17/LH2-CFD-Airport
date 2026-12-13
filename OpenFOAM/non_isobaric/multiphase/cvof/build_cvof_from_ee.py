#!/usr/bin/env python3
"""Build a compressible-VoF + conjugate-wall case (chtMultiRegionCompressibleInterFoam)
from an existing Euler-Euler case of this repository (chtMultiRegionTwoPhaseEulerFoam).

    python3 build_cvof_from_ee.py <EE_case> <new_case> [--mesh-scale 1.0] [--vent 0]
                                  [--np 8] [--end 600] [--write 10] [--hours 48]

Writes run_local.sh (own computer: pre-processing, then mpirun -np N, or serial if N = 1) and
submit.sh (the same run as a batch-queue job script; --hours is its wall limit).

Why: the thesis compares Euler-Euler (E-E) and VoF on the SAME tank, mesh, wall, fluid
properties, saturation curve, external heat transfer and initial state. This script takes
all of those from the E-E case and everything numerical from the validated VoF set-up
(Seo & Jeong LN2 production model, cvof/template/), so the only difference left is the
multiphase model.

Taken from the E-E case (read only):
  * system/blockMeshDict, system/topoSetDict            geometry, mesh, fluid/solid split
  * constant/cryogen/thermophysicalProperties.{liquid,gas}   fluid properties
  * constant/cryogen/phaseProperties: saturationModel   (Antoine A, B, C)
  * constant/solid/thermophysicalProperties             wall properties
  * 0.orig/solid/T: the codedMixed blocks               U_ext per patch, T_air
  * 0.orig/cryogen/p and T.liquid internalField         initial pressure and temperature
  * system/cryogen/setFieldsDict boxToCell              interface height
Taken from cvof/template/ (validated numerics, see cvof/README.md):
  * fvSchemes, fvSolution (p_rgh absolute tolerance 1e-11, relTol 0, maxIter 200, 4 correctors,
    1 non-orthogonal corrector), phase-change closure (Cint 1, source spread 3),
    kOmegaSST + buoyancy damping, function objects (inventory, wall fluxes, probes, profile).

Options:
  --mesh-scale f  multiply the E-E cell counts by f (keeps every grading ratio); 1.0 = same mesh.
                  The E-E LH2 mesh has ~390k cells: use 0.25 for affordable VoF runs and 1.0 only
                  for the like-for-like check.
  --vent R        0 (default) = sealed from t = 0, exactly as the E-E case.
                  R > 0 = open a vent of radius R [m] in the roof (vented, isobaric leg, to reach
                  the pseudo-steady state before closing it with tools/close_valve.py).
"""
import argparse, math, os, re, shutil, sys

HERE = os.path.dirname(os.path.abspath(__file__))
TEMPLATE = os.path.join(HERE, "template")
R_GAS = 8314.462618  # J/kmol/K


# ----------------------------------------------------------------------------- helpers
def read(p):
    return open(p).read()


def write(p, s):
    os.makedirs(os.path.dirname(p), exist_ok=True)
    open(p, "w").write(s)


def sub1(s, pat, repl, flags=re.M, what=""):
    s2, n = re.subn(pat, repl, s, count=1, flags=flags)
    if n != 1:
        sys.exit(f"pattern not found ({what or pat})")
    return s2


def num(s, key):
    m = re.search(rf"(?m)^\s*{key}\s+([-\d.eE+]+)\s*;", s)
    return float(m.group(1)) if m else None


def strip_comments(s):
    s = re.sub(r"/\*.*?\*/", "", s, flags=re.S)
    return re.sub(r"//[^\n]*", "", s)


def min_dz(bm, nz):
    """Smallest axial cell [m] of the scaled mesh, over every segment of the z multi-grading
    ((len_frac cell_frac ratio) triplets after the wedge '1'; graded segments included), or H/nz."""
    zs = [float(m.group(3)) for m in re.finditer(r"\(\s*([-\d.eE+]+)\s+([-\d.eE+]+)\s+([-\d.eE+]+)\s*\)",
                                                strip_comments(bm[bm.index("vertices"):bm.index("blocks")]))]
    H = max(zs) - min(zs)
    body = strip_comments(bm[bm.index("simpleGrading") + len("simpleGrading"):])
    parts = re.split(r"\)\s*\)\s*1\s*\(", body, maxsplit=1)
    if len(parts) == 2:
        trip = re.findall(r"\(\s*([-\d.eE+]+)\s+([-\d.eE+]+)\s+([-\d.eE+]+)\s*\)", parts[1])
        dz = []
        for fl, fc, r in trip:                       # smallest cell of each segment, graded or not
            L, n, R = float(fl) * H, max(1, round(float(fc) * nz)), float(r)
            if abs(R - 1) < 1e-9 or n == 1:
                dz.append(L / n)
            else:
                g = R ** (1.0 / (n - 1))             # cell-to-cell growth; R = last/first
                first = L * (g - 1) / (g ** n - 1)
                dz.append(min(first, first * R))
        if dz:
            return min(dz)
    return H / nz


# ----------------------------------------------------------------------------- Peng-Robinson vapour
COOLPROP_NAME = {2: "Hydrogen", 28: "Nitrogen", 16: "Methane", 32: "Oxygen"}


def pr_constants(M):
    """Tc, Pc, Vc [m3/kmol], omega, ideal-gas cp function for the fluid of molar mass M (CoolProp)."""
    import CoolProp.CoolProp as CP
    fl = COOLPROP_NAME[int(round(M))]
    Tc, Pc, w = CP.PropsSI("Tcrit", fl), CP.PropsSI("pcrit", fl), CP.PropsSI("acentric", fl)
    Vc = M / CP.PropsSI("rhocrit", fl)
    cp0 = lambda p, T: CP.PropsSI("CP0MASS", "T", T, "P", p, fl)
    return fl, Tc, Pc, Vc, w, cp0


def pr_Z_H(p, T, M, Tc, Pc, w):
    """Compressibility and departure enthalpy [J/kg] exactly as OpenFOAM's PengRobinsonGas."""
    import numpy as np
    RR = R_GAS; Rs = RR / M
    Tr = T / Tc
    a = 0.45724 * (RR * Tc) ** 2 / Pc; b = 0.07780 * RR * Tc / Pc
    k = 0.37464 + 1.54226 * w - 0.26992 * w * w
    alpha = (1 + k * (1 - Tr ** 0.5)) ** 2
    A = a * alpha * p / (RR * T) ** 2; B = b * p / (RR * T)
    roots = np.roots([1, B - 1, A - 2 * B - 3 * B * B, -A * B + B * B + B ** 3])
    Z = max(r.real for r in roots if abs(r.imag) < 1e-10)
    Bh = 0.07780 * (p / Pc) / Tr
    H = Rs * Tc * (Tr * (Z - 1) - 2.078 * (1 + k) * alpha ** 0.5 * np.log((Z + 2.414 * Bh) / (Z - 0.414 * Bh)))
    return Z, H


def pr_gas_dict(ee_gas, T0, p0):
    """Rewrite the E-E vapour dict to polynomial/hPolynomial/PengRobinsonGas.  Keeps the E-E transport
    (mu, kappa = cp mu / Pr) and the E-E LATENT HEAT at (p0, T0): Href is shifted by minus the PR
    departure enthalpy, so h_gas(p0,T0) - h_liq(T0) is unchanged.  Ideal-gas cp from CoolProp (PR adds
    the departure; the real cp would count it twice)."""
    s = strip_comments(ee_gas)
    M = num(s, "molWeight")
    fl, Tc, Pc, Vc, w, cp0f = pr_constants(M)
    cp_ee, mu = num(s, "Cp"), num(s, "mu")
    Pr = num(s, "Pr"); Href = num(s, "Href")
    kappa = cp_ee * mu / Pr if Pr else num(s, "kappa")
    Z, H = pr_Z_H(p0, T0, M, Tc, Pc, w)
    cp0 = cp0f(p0, T0)
    rho = p0 * M / (Z * R_GAS * T0)
    txt = f"""FoamFile {{ version 2.0; format ascii; class dictionary; object thermophysicalProperties.gas; }}
// Vapour: Peng-Robinson ({fl}: Tc {Tc:.4f} K, Pc {Pc:.6g} Pa, Vc {Vc:.6g} m3/kmol, omega {w:.4f}; CoolProp).
// Generated by build_cvof_from_ee.py --vapour pr from the E-E perfect-gas file:
//   transport kept (mu {mu:g}, kappa = cp mu/Pr = {kappa:.5g});
//   cp = IDEAL-GAS cp {cp0:.1f} J/kg/K (CoolProp CP0MASS), PR adds the departure;
//   Href = {Href:.1f} (E-E) - H_dep(p0,T0) ({H:.1f}) so the latent heat at (p0, T0) equals the E-E one.
//   At (p0, T0): Z {Z:.4f}, rho {rho:.4f} kg/m3 (perfect gas {p0*M/(R_GAS*T0):.4f}).
thermoType
{{
    type            heRhoThermo;
    mixture         pureMixture;
    transport       polynomial;
    thermo          hPolynomial;
    equationOfState PengRobinsonGas;
    specie          specie;
    energy          sensibleEnthalpy;
}}

dpdt yes;   // compression work in the vapour only (see cvof/README.md)

mixture
{{
    specie          {{ molWeight {M}; }}
    equationOfState {{ Tc {Tc:.6g}; Pc {Pc:.8g}; Vc {Vc:.6g}; omega {w:.6g}; }}
    thermodynamics
    {{
        Hf              0;
        Sf              0;
        CpCoeffs<8>     ({cp0:.4f} 0 0 0 0 0 0 0);
        Tref            {T0};
        Href            {Href - H:.4f};
    }}
    transport
    {{
        muCoeffs<8>     ({mu:g} 0 0 0 0 0 0 0);
        kappaCoeffs<8>  ({kappa:.6g} 0 0 0 0 0 0 0);
    }}
}}
"""
    return txt, rho


# ----------------------------------------------------------------------------- E-E parsing
def ee_inputs(ee):
    out = {}
    # interface height: boxToCell that sets alpha.liquid 1
    sfd = strip_comments(read(f"{ee}/system/cryogen/setFieldsDict"))
    m = re.search(r"box\s*\(\s*([-\d.eE+]+)\s+([-\d.eE+]+)\s+([-\d.eE+]+)\s*\)\s*"
                  r"\(\s*([-\d.eE+]+)\s+([-\d.eE+]+)\s+([-\d.eE+]+)\s*\)", sfd)
    out["z_int"] = float(m.group(6))
    # tank dimensions from the topoSet boxes
    tsd = strip_comments(read(f"{ee}/system/topoSetDict"))
    boxes = {}
    for b in re.finditer(r"name\s+(\w+)\s*;.*?box\s*\(([^)]*)\)\s*\(([^)]*)\)", tsd, re.S):
        lo = [float(x) for x in b.group(2).split()]; hi = [float(x) for x in b.group(3).split()]
        boxes.setdefault(b.group(1), (lo, hi))
    lo, hi = boxes["wallCellSet"]
    out["r_in"], out["r_out"], out["z_floor"], out["z_roof"] = lo[0], hi[0], lo[2], hi[2]
    out["H"] = boxes["topwallCellSet"][1][2]
    out["topwall_key"] = "topwallCellSet"
    # initial state
    out["p0"] = float(re.search(r"internalField\s+uniform\s+([-\d.eE+]+)", read(f"{ee}/0.orig/cryogen/p")).group(1))
    out["T0"] = float(re.search(r"internalField\s+uniform\s+([-\d.eE+]+)", read(f"{ee}/0.orig/cryogen/T.liquid")).group(1))
    # saturation curve
    pp = strip_comments(read(f"{ee}/constant/cryogen/phaseProperties"))
    m = re.search(r"saturationModel\s*\{([^}]*)\}", pp)
    blk = m.group(1)
    out["antoine"] = tuple(num(blk, k) for k in ("A", "B", "C"))
    if None in out["antoine"]:
        sys.exit("E-E saturationModel is not Antoine: set it by hand in constant/cryogen/phaseChangeProperties")
    # external heat transfer, per patch
    T = read(f"{ee}/0.orig/solid/T")
    keys = [(m.start(), m.group(1).strip('"')) for m in re.finditer(r'(?m)^\s*("?[\w|()]+"?)\s*\n\s*\{', T)]
    U = {}
    out["T_air"] = 298.15
    for m in re.finditer(r"scalar\s+U_ext\s*=\s*([-\d.eE+]+)", T):
        key = [k for pos, k in keys if pos < m.start()][-1]
        for name in key.strip("()").split("|"):
            U[name] = float(m.group(1))
    ta = re.search(r"scalar\s+T_air\s*=\s*([-\d.eE+]+)", T)
    if ta:
        out["T_air"] = float(ta.group(1))
    out["U"] = U
    # liquid density at T0 and vapour density at (p0, T0), for the hydrostatic initial p_rgh
    liq = strip_comments(read(f"{ee}/constant/cryogen/thermophysicalProperties.liquid"))
    m = re.search(r"rhoCoeffs<8>\s*\(([^)]*)\)", liq)
    if m:
        c = [float(x) for x in m.group(1).split()]
        out["rhoL"] = sum(ci * out["T0"] ** i for i, ci in enumerate(c))
    else:
        out["rhoL"] = num(liq, "rho")
    gas = strip_comments(read(f"{ee}/constant/cryogen/thermophysicalProperties.gas"))
    M = num(gas, "molWeight")
    out["rhoG"] = out["p0"] * M / (R_GAS * out["T0"])
    return out


# ----------------------------------------------------------------------------- vent BCs
VENT_OPEN = {
    "p_rgh": "    top\n    {{\n        type            prghPressure;\n        p               uniform {p0};\n        value           uniform {p0};\n    }}",
    "p": "    top\n    {{\n        type            calculated;\n        value           uniform {p0};\n    }}",
    "U": "    top\n    {{\n        type            pressureInletOutletVelocity;\n        value           uniform (0 0 0);\n    }}",
    "T": "    top\n    {{\n        type            inletOutlet;\n        inletValue      uniform {T0};\n        value           uniform {T0};\n    }}",
    "alpha.liquid": "    top\n    {{\n        type            inletOutlet;\n        inletValue      uniform 0;\n        value           uniform 0;\n    }}",
    "k": "    top\n    {{\n        type            inletOutlet;\n        inletValue      uniform 1e-8;\n        value           uniform 1e-8;\n    }}",
    "omega": "    top\n    {{\n        type            inletOutlet;\n        inletValue      uniform 1;\n        value           uniform 1;\n    }}",
    "nut": "    top\n    {{\n        type            calculated;\n        value           uniform 0;\n    }}",
    "alphat": "    top\n    {{\n        type            calculated;\n        value           uniform 0;\n    }}",
}
def set_patch(s, name, block):
    """Replace the boundaryField entry of patch `name` (multi-line or one-line form), or add it."""
    multi = rf"(?ms)^    {name}\s*\n    \{{.*?^    \}}[ \t]*\n?"
    one = rf"(?m)^    {name}\s*\{{[^\n]*\}}[ \t]*\n?"
    s = re.sub(multi, "", s, count=1)
    s = re.sub(one, "", s, count=1)
    i = s.index("boundaryField"); depth = 0
    for j in range(s.index("{", i), len(s)):
        depth += {"{": 1, "}": -1}.get(s[j], 0)
        if depth == 0:
            break
    return s[:j] + block + "\n" + s[j:]


def drop_patch(s, name):
    s = re.sub(rf"(?ms)^    {name}\s*\n    \{{.*?^    \}}[ \t]*\n?", "", s, count=1)
    return re.sub(rf"(?m)^    {name}\s*\{{[^\n]*\}}[ \t]*\n?", "", s, count=1)


T_LIKE = re.compile(r"(uniform\s+)(?:[6-9]\d|1[0-2]\d|[2-5]\d)(?:\.\d+)?(?=\s*;)")


# ----------------------------------------------------------------------------- build
def build(a):
    ee, dst = os.path.abspath(a.ee), os.path.abspath(a.new)
    if os.path.exists(dst):
        sys.exit(f"{dst} exists")
    E = ee_inputs(ee)
    shutil.copytree(TEMPLATE, dst)
    # geometry
    for f in ("blockMeshDict", "topoSetDict"):
        shutil.copy(f"{ee}/system/{f}", f"{dst}/system/{f}")
    bm = read(f"{dst}/system/blockMeshDict")
    m = re.search(r"hex\s*\(([^)]*)\)\s*\(\s*(\d+)\s+1\s+(\d+)\s*\)", bm)
    nr, nz = int(m.group(2)), int(m.group(3))
    nr2, nz2 = max(8, round(nr * a.mesh_scale)), max(16, round(nz * a.mesh_scale))
    bm = bm[:m.start(2)] + str(nr2) + bm[m.end(2):m.start(3)] + str(nz2) + bm[m.end(3):]
    write(f"{dst}/system/blockMeshDict", bm)
    if a.vent > 0:
        ts = read(f"{dst}/system/topoSetDict")
        ts = sub1(ts, r"(name\s+topwallCellSet\s*;.*?box\s*\(\s*)([-\d.eE+]+)", rf"\g<1>{a.vent:g}",
                  flags=re.S, what="topwallCellSet box")
        write(f"{dst}/system/topoSetDict", ts)
    # fluid and wall properties, saturation curve
    for ph in ("liquid", "gas"):
        s = read(f"{ee}/constant/cryogen/thermophysicalProperties.{ph}")
        if ph == "gas" and a.vapour == "pr":
            s, E["rhoG"] = pr_gas_dict(s, E["T0"], E["p0"])
            write(f"{dst}/constant/cryogen/thermophysicalProperties.{ph}", s)
            continue
        s = re.sub(r"(?m)^dpdt\s+\w+\s*;", "", s)
        s = sub1(s, r"(?m)^mixture\s*$", f"dpdt {'no' if ph == 'liquid' else 'yes'};   // compression work in the vapour only (see cvof/README.md)\n\nmixture", what="mixture")
        write(f"{dst}/constant/cryogen/thermophysicalProperties.{ph}", s)
    shutil.copy(f"{ee}/constant/solid/thermophysicalProperties", f"{dst}/constant/solid/thermophysicalProperties")
    A, B, C = E["antoine"]
    pc = read(f"{dst}/constant/cryogen/phaseChangeProperties")
    pc = sub1(pc, r"(?ms)^// Antoine, natural-log base.*?^saturationModel\s*\n\{.*?^\}\n",
              f"saturationModel\n{{\n    type        Antoine;      // from the E-E case (same saturation curve)\n"
              f"    A           {A};\n    B           {B};\n    C           {C};\n}}\n", what="saturationModel")
    write(f"{dst}/constant/cryogen/phaseChangeProperties", pc)
    # initial and boundary conditions
    T0, p0, zi, zf = E["T0"], E["p0"], E["z_int"], E["z_floor"]
    # The E-E meshes centre an interface band on z_int.  Scaled to an ODD number of band cells,
    # one cell row is centred exactly on z_int and round-off then splits that row between the
    # phases, each cell with its own p_rgh level: a ragged interface that drove 0.2 m/s parasitic
    # velocities in an isothermal tank (smoke test 2026-10-15).  Set both alpha and p_rgh with
    # the same threshold 1 um above z_int, so a row centred on z_int is uniformly liquid.
    zi = zi + 1e-6
    g = 9.81
    prgh_g, prgh_l = p0 + E["rhoG"] * g * zi, p0 + E["rhoL"] * g * zi
    sfd = (f"FoamFile {{ version 2.0; format ascii; class dictionary; object setFieldsDict; }}\n"
           f"defaultFieldValues ( volScalarFieldValue alpha.liquid 0 );\n"
           f"regions ( boxToCell {{ box (0 -10 {zf}) (100 10 {zi}); "
           f"fieldValues ( volScalarFieldValue alpha.liquid 1 ); }} );\n")
    write(f"{dst}/system/cryogen/setFieldsDict", sfd)
    sex = (f"FoamFile {{ version 2.0; format ascii; class dictionary; object setExprFieldsDict; }}\n"
           f"// isothermal saturated start at the E-E state; p_rgh piecewise constant (hRef 0)\n"
           f"expressions\n(\n"
           f"    T {{ field T; dimensions [0 0 0 1 0 0 0]; expression #{{ {T0} #}}; }}\n"
           f"    p_rgh {{ field p_rgh; dimensions [1 -1 -2 0 0 0 0]; "
           f"expression #{{ pos().z() > {zi} ? {prgh_g:.4f} : {prgh_l:.4f} #}}; }}\n"
           f"    p {{ field p; dimensions [1 -1 -2 0 0 0 0]; "
           f"expression #{{ pos().z() > {zi} ? {p0} - {E['rhoG']:.6f}*{g}*(pos().z() - {zi}) "
           f": {p0} + {E['rhoL']:.6f}*{g}*({zi} - pos().z()) #}}; }}\n);\n")
    write(f"{dst}/system/cryogen/setExprFieldsDict", sex)
    write(f"{dst}/system/solid/setExprFieldsDict",
          f"FoamFile {{ version 2.0; format ascii; class dictionary; object setExprFieldsDict; }}\n"
          f"expressions ( T {{ field T; dimensions [0 0 0 1 0 0 0]; expression #{{ {T0} #}}; }} );\n")
    # fields: internal values from the E-E state; vent patch only when vented
    for f in os.listdir(f"{dst}/0.orig/cryogen"):
        p = f"{dst}/0.orig/cryogen/{f}"; s = read(p)
        if f in ("T", "p", "p_rgh"):
            s = re.sub(r"(?m)^(internalField\s+uniform\s+)[-\d.eE+]+;",
                       rf"\g<1>{T0 if f == 'T' else p0};", s)
        if f == "T":
            s = T_LIKE.sub(rf"\g<1>{T0}", s)
        s = set_patch(s, "top", VENT_OPEN[f].format(p0=p0, T0=T0)) if (a.vent > 0 and f in VENT_OPEN) \
            else drop_patch(s, "top")
        s = set_patch(s, "axis", "    axis\n    {\n        type            empty;\n    }")
        write(p, s)
    for f in os.listdir(f"{dst}/0.orig/solid"):
        p = f"{dst}/0.orig/solid/{f}"; s = read(p)
        if f == "T":
            s = re.sub(r"(?m)^(internalField\s+uniform\s+)[-\d.eE+]+;", rf"\g<1>{T0};", s)
            for patch, tag in (("tankWall", "side"), ("bottom", "bottom"), ("top", "roof")):
                s = re.sub(rf"(scalar U_ext = )[-\d.eE+]+;(\s*// {tag})",
                           rf"\g<1>{E['U'].get(patch, 0.0):.6f};\g<2>", s)
            s = re.sub(r"scalar T_air = [-\d.eE+]+;", f"scalar T_air = {E['T_air']};", s)
        s = set_patch(s, "axis", "    axis\n    {\n        type            empty;\n    }")
        write(p, s)
    # control: times, probes, profile line, vent function objects only when vented
    cd = read(f"{dst}/system/controlDict")
    cd = sub1(cd, r"(?m)^endTime\s+\S+;", f"endTime         {a.end};")
    cd = sub1(cd, r"(?m)^writeInterval\s+\S+;", f"writeInterval   {a.write};")
    cd = sub1(cd, r"(?m)^deltaT\s+\S+;", "deltaT          1e-05;")
    # Gravity-wave limit at the interface (trap 36): the explicit buoyancy term goes unstable when
    # dt > ~sqrt(dz/g) across the interface cells -- 20 ms on 0.4 mm cells grew a 0.8 m/s
    # parasitic wave at 3.8 s, 5 ms was clean (cvof/cases/CL1_dt005, 2026-10-19).  Cap at
    # 0.75 sqrt(dz_min/g) unless --max-dt is given.
    dzm = min_dz(bm, nz2)
    mdt = a.max_dt or (min(0.02, 0.75 * (dzm / 9.81) ** 0.5) if dzm else 0.005)
    cd = sub1(cd, r"(?m)^maxDeltaT\s+\S+;", f"maxDeltaT       {mdt:.4g};   // 0.75 sqrt(dz_min/g), dz_min {dzm if dzm else 0:.3g} m (trap 36)")
    rp = 0.5 * E["r_in"]
    cd = re.sub(r"probeLocations\s*\([^;]*\);",
                f"probeLocations  ( ( {rp:.5f} 0 {0.5*(zf+zi):.5f} ) ( {rp:.5f} 0 {0.5*(zi+E['z_roof']):.5f} ) );", cd)
    cd = re.sub(r"start\s+\([^)]*\);", f"start       ({rp:.5f} 0 {zf + 1e-3:.5f});", cd, count=1)
    cd = re.sub(r"end\s+\([^)]*\);", f"end         ({rp:.5f} 0 {E['z_roof'] - 1e-3:.5f});", cd, count=1)
    cd = re.sub(r"(nPoints\s+)\d+;", r"\g<1>1400;", cd)
    # interface zoom (+-0.3 m, 1 mm spacing) on the probe radius and 5 mm from the wet wall:
    # the thermal boundary layers under and over the interface, h_IL and h_IV come from these
    zoom = "".join(f"""
            {nm}
            {{
                type        uniform;
                axis        z;
                start       ({r:.5f} 0 {max(zf + 1e-3, zi - 0.3):.5f});
                end         ({r:.5f} 0 {min(E['z_roof'] - 1e-3, zi + 0.3):.5f});
                nPoints     601;
            }}""" for nm, r in (("interface", rp), ("interfaceWall", E["r_in"] - 0.005)))
    cd = sub1(cd, r"(?ms)(^\s*axial\s*\n\s*\{.*?\})", lambda m: m.group(1) + zoom, what="axial set")
    cd = cd.replace("""    // The campaign's central deficit is stated as a share of Q_ext residing in
    // the 16-29 mm layer below the interface (Seo ~100 %, models 27-33 %).
    // Point probes cannot measure that; this samples T(z) so the layer's heat
    // content can be integrated directly, and T_V(z) so the roof hypothesis
    // can be checked against the Julia profile.
""", """    // axial: whole tank, 10 mm spacing.  interface / interfaceWall: +-0.3 m around the
    // initial interface at 1 mm spacing, on the axis-side probe radius and 5 mm from the
    // wet wall -- thermal boundary-layer thickness, T_L/T_V gradients, h_IL and h_IV.
""")
    if a.vent <= 0:
        for fo in ("ventFlux", "ventEnthalpy"):
            cd = re.sub(rf"(?ms)^    {fo}\s*\n    \{{.*?^    \}}\n", "", cd)
    write(f"{dst}/system/controlDict", cd)
    for d in ("system/decomposeParDict", "system/cryogen/decomposeParDict", "system/solid/decomposeParDict"):
        s = read(f"{dst}/{d}")
        s = re.sub(r"numberOfSubdomains\s+\d+;", f"numberOfSubdomains {a.np};", s)
        s = re.sub(r"n\s*\(\s*\d+\s+\d+\s+\d+\s*\)", f"n (1 1 {a.np})", s)
        write(f"{dst}/{d}", s)
    # job scripts: submit.sh (batch queue) and run_local.sh (own computer), same pre-processing
    retype = ("    # the vent inherits 'wall' from blockMesh; retype it as a patch (outlet)\n"
              "    sed -i '/^    top$/,/^    }$/{s/type            wall;/type            patch;/; "
              "/inGroups        1(wall);/d}' constant/cryogen/polyMesh/boundary\n") if a.vent > 0 else ""
    prep = f"""    blockMesh                                  > log.blockMesh 2>&1
    topoSet                                    > log.topoSet   2>&1
    splitMeshRegions -cellZonesOnly -overwrite > log.split     2>&1
{retype}    rm -rf 0 && mkdir 0 && cp -r 0.orig/cryogen 0/cryogen && cp -r 0.orig/solid 0/solid
    setFields     -region cryogen > log.setFields             2>&1
    setExprFields -region cryogen > log.setExprFields.cryogen 2>&1
    setExprFields -region solid   > log.setExprFields.solid   2>&1
"""
    decomp = "    decomposePar -allRegions -force > log.decomposePar 2>&1\n"
    write(f"{dst}/submit.sh", f"""#!/bin/bash
#SBATCH -J {os.path.basename(dst)}
#SBATCH -p main
#SBATCH -n {a.np}
#SBATCH --nodes=1
#SBATCH --ntasks-per-node={a.np}
#SBATCH --mem-per-cpu=1024
#SBATCH -t {a.hours}:00:00
#SBATCH -o slurm-%j.out
# EDIT for your account if needed: partition, modules, solver path.
set +u
ml purge && ml gcc/14.2.0-nlhpc && ml openmpi/5.0.7-zen4-u
source /home/modules/spack/opt/spack/linux-zen4/openfoam-2506-qagbgkgglnyce42gx4hjcpwouh7q276p/etc/bashrc   # cluster module openfoam/2506-mpi-zen4-q (same build as Felipe's)
SOLVER=$FOAM_USER_APPBIN/chtMultiRegionCompressibleInterFoam
cd "$SLURM_SUBMIT_DIR"
if [ ! -d processor0 ]; then
{prep}{decomp}fi
mpirun -np {a.np} $SOLVER -parallel >> log.chtMultiRegionCompressibleInterFoam 2>&1
""")
    # local run: relies on the OpenFOAM v2506 environment already sourced in the user's shell
    par = a.np > 1
    write(f"{dst}/run_local.sh", f"""#!/bin/bash
# Local run on your own computer ({a.np} {'MPI ranks' if par else 'process, serial'}). Before running it:
#   source /usr/lib/openfoam/openfoam2506/etc/bashrc     # OpenFOAM v2506 (or your install's etc/bashrc)
#   and compile the solver once with wmake (INSTALACION_IIQ3843.md).
# Long runs in the background:  nohup ./run_local.sh > log.run 2>&1 &
# Stops at the first failing step: read the newest log.* file.
set -e
cd "$(dirname "$0")"
command -v blockMesh > /dev/null || {{ echo "OpenFOAM is not loaded: source the v2506 etc/bashrc first" >&2; exit 1; }}
SOLVER=$FOAM_USER_APPBIN/chtMultiRegionCompressibleInterFoam
[ -x "$SOLVER" ] || {{ echo "solver not found: $SOLVER (compile it with wmake)" >&2; exit 1; }}
if [ ! -d {'processor0' if par else 'constant/cryogen/polyMesh'} ]; then
{prep}{decomp if par else ''}fi
{f'mpirun -np {a.np} $SOLVER -parallel' if par else '$SOLVER'} >> log.chtMultiRegionCompressibleInterFoam 2>&1
""")
    os.chmod(f"{dst}/run_local.sh", 0o755)
    os.chmod(f"{dst}/submit.sh", 0o755)
    open(f"{dst}/{os.path.basename(dst)}.foam", "w").close()
    write(f"{dst}/README.md", f"""# {os.path.basename(dst)} — compressible VoF + conjugate wall, built from `{os.path.relpath(ee, os.path.dirname(dst))}`

Built by `cvof/build_cvof_from_ee.py` (mesh scale {a.mesh_scale}, vent {a.vent} m, {a.np} ranks).
Same as the E-E case: geometry/mesh ({nr} x {nz} -> {nr2} x {nz2} cells), fluid and wall properties, Antoine
saturation (A {A}, B {B}, C {C}), U_ext {E['U']} (T_air {E['T_air']} K), initial state T0 {T0} K,
p0 {p0} Pa, interface at z = {zi} m (inner floor {zf}, roof {E['z_roof']}).
Different by design: the multiphase model (VoF, mesh-derived interfacial closure) and the numerics of
cvof/template (see cvof/README.md). Initial densities used for p_rgh: liquid {E['rhoL']:.3f}, vapour {E['rhoG']:.4f} kg/m3.

Run on your own computer: `./run_local.sh` (OpenFOAM v2506 environment sourced first; for long runs
`nohup ./run_local.sh > log.run 2>&1 &`). `submit.sh` is the same run as a batch-queue job script.
Check after the first minutes: no FOAM FATAL; p_rgh iterations << 200; total mass
(postProcessing/cryogen/inventory: alphaRhoL + alphaRhoG) constant to < 0.1 % (`python3 ../../tools/mass_check.py .`).
""")
    print(f"built {dst}\n  mesh {nr}x{nz} -> {nr2}x{nz2}; z_int {E['z_int']} (set at {zi:.7f}); T0 {T0}; p0 {p0}; U {E['U']}; "
          f"rhoL {E['rhoL']:.3f} rhoG {E['rhoG']:.4f}; vent {a.vent}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("ee"); ap.add_argument("new")
    ap.add_argument("--mesh-scale", type=float, default=1.0)
    ap.add_argument("--vent", type=float, default=0.0)
    ap.add_argument("--np", type=int, default=8)
    ap.add_argument("--end", type=float, default=600)
    ap.add_argument("--write", type=float, default=10)
    ap.add_argument("--hours", type=int, default=48)
    ap.add_argument("--max-dt", type=float, default=None, help="override the gravity-wave dt cap [s]")
    ap.add_argument("--vapour", choices=("asis", "pr"), default="asis",
                    help="asis: the E-E vapour file; pr: Peng-Robinson vapour with the E-E transport and latent heat")
    build(ap.parse_args())
