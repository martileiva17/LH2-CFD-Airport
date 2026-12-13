#!/usr/bin/env python3
"""Read-only OpenFOAM I/O for the paper figures: mesh geometry, internal and patch fields,
function-object output and solver logs.  Works on decomposed (processor*) and reconstructed
cases, for any region.  Nothing is ever written inside a case: mesh geometry is cached under
cvof/paper/cache/ (keyed by case path and polyMesh mtime).

No dependency beyond numpy.  Every reader raises (never zero-fills) when a required file is
missing, because a silently zero field once produced a -43 W storage term (Seo campaign).
"""
import glob
import hashlib
import os
import re
import time as _time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "cache")
FRESH = 90.0          # s: a time directory younger than this may still be being written


# ----------------------------------------------------------------------------- low level
def _body(path):
    """Text of an OpenFOAM list file after the FoamFile header (ASCII only)."""
    s = open(path).read()
    i = s.find("FoamFile")
    if i >= 0:
        s = s[s.index("}", i) + 1:]
    return re.sub(r"//[^\n]*", "", s)


def _list_block(s):
    """Return (n, text inside the outermost parentheses) of the first counted list in s."""
    m = re.search(r"(\d+)\s*\(", s)
    if not m:
        raise ValueError("no counted list")
    n = int(m.group(1)); i = m.end(); depth = 1; j = i
    while depth:
        c = s[j]
        depth += (c == "(") - (c == ")")
        j += 1
    return n, s[i:j - 1]


def _labels(path):
    n, blk = _list_block(_body(path))
    a = np.array(blk.split(), dtype=np.int64)
    assert len(a) == n, path
    return a


def _points(path):
    n, blk = _list_block(_body(path))
    a = np.array(re.sub(r"[()]", " ", blk).split(), dtype=float).reshape(-1, 3)
    assert len(a) == n, path
    return a


def _faces(path):
    """Faces as a list of int arrays (compact 'n(a b c d)' format)."""
    n, blk = _list_block(_body(path))
    out = [np.array(f.split(), dtype=np.int64) for f in re.findall(r"\d+\s*\(([\d\s]+)\)", blk)]
    assert len(out) == n, path
    return out


def boundary(mesh_dir):
    """{patch: (type, nFaces, startFace)} from polyMesh/boundary."""
    s = _body(f"{mesh_dir}/boundary")
    out = {}
    for m in re.finditer(r"(\w+)\s*\{([^}]*)\}", s):
        d = m.group(2)
        g = lambda k: re.search(rf"{k}\s+(\S+);", d).group(1)
        out[m.group(1)] = (g("type"), int(g("nFaces")), int(g("startFace")))
    return out


# ----------------------------------------------------------------------------- case layout
def procs(case):
    """Processor directories, or [case] for a reconstructed case."""
    p = sorted(glob.glob(f"{case}/processor[0-9]*"), key=lambda x: int(x.rsplit("processor", 1)[1]))
    return p or [case]


def mesh_dir(root, region):
    return f"{root}/constant/{region}/polyMesh" if region else f"{root}/constant/polyMesh"


def written_times(case, region="cryogen", probe="T", fresh=FRESH):
    """Time names complete on every rank (newest last), skipping one still being written.
    `probe` is a field that must exist (VoF: T; Euler-Euler: T.liquid)."""
    sets = []
    for p in procs(case):
        s = set()
        for d in glob.glob(f"{p}/[0-9]*"):
            b = os.path.basename(d)
            try:
                float(b)
            except ValueError:
                continue
            if os.path.exists(f"{d}/{region}/{probe}"):
                s.add(b)
        sets.append(s)
    common = set.intersection(*sets) if sets else set()
    now = _time.time()
    ok = [b for b in common
          if min(now - os.path.getmtime(f"{p}/{b}/{region}/{probe}") for p in procs(case)) > fresh]
    return sorted(ok, key=float)


def nearest_time(case, t, region="cryogen", probe="T"):
    ts = written_times(case, region, probe)
    if not ts:
        raise FileNotFoundError(f"{case}: no written times with {region}/{probe}")
    return min(ts, key=lambda x: abs(float(x) - t))


# ----------------------------------------------------------------------------- geometry
def _geometry_one(root, region):
    md = mesh_dir(root, region)
    pts = _points(f"{md}/points"); fcs = _faces(f"{md}/faces")
    own = _labels(f"{md}/owner"); nei = _labels(f"{md}/neighbour")
    nf = len(fcs); nc = int(own.max()) + 1
    Sf = np.zeros((nf, 3)); Cf = np.zeros((nf, 3))
    for k in sorted({len(f) for f in fcs}):                 # vectorised per face size
        idx = np.array([i for i, f in enumerate(fcs) if len(f) == k])
        P = pts[np.stack([fcs[i] for i in idx])]            # (m, k, 3)
        c0 = P.mean(axis=1)
        a = np.zeros((len(idx), 3)); ca = np.zeros((len(idx), 3)); A = np.zeros(len(idx))
        for i in range(k):                                  # triangle fan about the face centre
            tri = np.cross(P[:, i] - c0, P[:, (i + 1) % k] - c0) * 0.5
            at = np.linalg.norm(tri, axis=1)
            a += tri; ca += at[:, None] * (c0 + P[:, i] + P[:, (i + 1) % k]) / 3.0; A += at
        Sf[idx] = a
        Cf[idx] = np.where(A[:, None] > 0, ca / np.maximum(A, 1e-300)[:, None], c0)
    # OpenFOAM's cell centre: estimate c0 (face-centre mean), split the cell into face pyramids
    # with apex c0, volume-weight the pyramid centroids (0.75 Cf + 0.25 c0).  A face-area-weighted
    # mean is NOT enough: on graded wedge cells it shifts r with the row's aspect ratio and the
    # columns of a structured mesh stop lining up.
    nn = len(nei)
    cnt = np.bincount(own, minlength=nc) + np.bincount(nei, minlength=nc)
    c0 = np.zeros((nc, 3))
    for j in range(3):
        c0[:, j] = (np.bincount(own, Cf[:, j], nc) + np.bincount(nei, Cf[:nn, j], nc)) / cnt
    vo = np.einsum("ij,ij->i", Sf, Cf - c0[own]) / 3.0                      # owner pyramids (> 0)
    vn = -np.einsum("ij,ij->i", Sf[:nn], Cf[:nn] - c0[nei]) / 3.0           # neighbour pyramids
    V = np.bincount(own, vo, nc) + np.bincount(nei, vn, nc)
    num = np.zeros((nc, 3))
    for j in range(3):
        num[:, j] = (np.bincount(own, vo * (0.75 * Cf[:, j] + 0.25 * c0[own, j]), nc)
                     + np.bincount(nei, vn * (0.75 * Cf[:nn, j] + 0.25 * c0[nei, j]), nc))
    den = V
    return dict(V=np.abs(V), C=num / den[:, None], Sf=Sf, Cf=Cf, boundary=boundary(md))


def geometry(case, region="cryogen"):
    """Per-rank geometry list [dict(V, C, Sf, Cf, boundary)], cached."""
    out = []
    os.makedirs(CACHE, exist_ok=True)
    for root in procs(case):
        md = mesh_dir(root, region)
        key = hashlib.md5(f"{os.path.abspath(md)}:{os.path.getmtime(md + '/faces')}".encode()).hexdigest()
        f = f"{CACHE}/{key}.npz"
        if os.path.exists(f):
            z = np.load(f, allow_pickle=True)
            g = {k: z[k] for k in ("V", "C", "Sf", "Cf")}; g["boundary"] = z["boundary"].item()
        else:
            g = _geometry_one(root, region)
            np.savez(f, V=g["V"], C=g["C"], Sf=g["Sf"], Cf=g["Cf"], boundary=np.array(g["boundary"], dtype=object))
        out.append(g)
    return out


# ----------------------------------------------------------------------------- fields
def _parse_values(blk, n):
    m = re.search(r"nonuniform\s+List<(scalar|vector)>\s*(\d+)\s*\(", blk)
    if m:
        cnt = int(m.group(2)); body = blk[m.end():]
        if m.group(1) == "scalar":
            a = np.array(body[:body.index(")")].split()[:cnt], dtype=float) if cnt else np.zeros(0)
            return a
        a = np.array(re.sub(r"[()]", " ", body).split()[:3 * cnt], dtype=float).reshape(-1, 3)
        return a
    m = re.search(r"nonuniform\s+List<(scalar|vector)>\s*0\s*\(\s*\)", blk)
    if m:
        return np.zeros((0, 3)) if m.group(1) == "vector" else np.zeros(0)
    m = re.search(r"uniform\s+\(([-\d.eE+ ]+)\)", blk)
    if m:
        return np.tile(np.array(m.group(1).split(), dtype=float), (n, 1))
    m = re.search(r"uniform\s+([-\d.eE+]+)", blk)
    if m:
        return np.full(n, float(m.group(1)))
    return None


def internal_field(case, t, region, name, geo=None, required=True):
    """Concatenated internal field over ranks: (N,) or (N, 3).  None if missing and not required."""
    geo = geo or geometry(case, region)
    parts = []
    for root, g in zip(procs(case), geo):
        fp = f"{root}/{t}/{region}/{name}"
        if not os.path.exists(fp):
            if required:
                raise FileNotFoundError(fp)
            return None
        s = open(fp).read()
        i = s.index("internalField")
        a = _parse_values(s[i:s.find("boundaryField", i)], len(g["V"]))
        if a is None or len(a) != len(g["V"]):
            raise ValueError(f"{fp}: could not parse internalField")
        parts.append(a)
    return np.concatenate(parts) if parts[0].ndim == 1 else np.vstack(parts)


def patch_field(case, t, region, name, patch, geo=None):
    """(values, face centres, face area vectors) of one patch, concatenated over ranks.
    Uses the patch 'value' entry; for calculated/coupled patches this is what the solver wrote."""
    geo = geo or geometry(case, region)
    V, C, S = [], [], []
    for root, g in zip(procs(case), geo):
        if patch not in g["boundary"]:
            continue
        _, nf, start = g["boundary"][patch]
        if nf == 0:
            continue
        s = open(f"{root}/{t}/{region}/{name}").read()
        m = re.search(rf"\n\s*{patch}\s*\n\s*\{{", s)
        if not m:
            raise ValueError(f"{name}: no entry for patch {patch}")
        j = m.end(); depth = 1
        while depth:
            depth += (s[j] == "{") - (s[j] == "}"); j += 1
        blk = s[m.end():j]
        k = blk.find("value")
        a = _parse_values(blk[k:], nf) if k >= 0 else None
        if a is None or len(a) != nf:
            raise ValueError(f"{name}/{patch}: no usable 'value' entry")
        V.append(a); C.append(g["Cf"][start:start + nf]); S.append(g["Sf"][start:start + nf])
    if not V:
        return np.zeros(0), np.zeros((0, 3)), np.zeros((0, 3))
    return np.concatenate(V), np.vstack(C), np.vstack(S)


def wedge_fraction(geo, front="front", back="back"):
    """Fraction of the full revolution the wedge represents, from the front/back patch normals."""
    n = {}
    for nm in (front, back):
        acc = np.zeros(3)
        for g in geo:
            if nm in g["boundary"]:
                _, nf, st = g["boundary"][nm]
                acc += g["Sf"][st:st + nf].sum(axis=0)
        n[nm] = acc / np.linalg.norm(acc)
    theta = np.pi - np.arccos(np.clip(np.dot(n[front], n[back]), -1.0, 1.0))
    return float(theta / (2.0 * np.pi))


# ----------------------------------------------------------------------------- function objects
def _fo_base(case, region, fo, fname="*"):
    """postProcessing/<region>/<fo> (most FOs) or postProcessing/<fo>/<region> (probes, sets)."""
    for b in (f"{case}/postProcessing/{region}/{fo}", f"{case}/postProcessing/{fo}/{region}",
              f"{case}/postProcessing/{fo}"):
        if glob.glob(f"{b}/*/{fname}"):
            return b
    return f"{case}/postProcessing/{region}/{fo}"


def fo_table(case, region, fo, fname, cols=None):
    """Concatenate postProcessing/<region>/<fo>/<start>/<fname> over restarts (later wins).
    Returns (header list, array).  Header from the last '#' line with column names."""
    base = _fo_base(case, region, fo, fname)
    starts = sorted(glob.glob(f"{base}/*/{fname}"), key=lambda p: float(p.split("/")[-2]))
    if not starts:
        raise FileNotFoundError(f"{base}/*/{fname}")
    head, rows = None, []
    for p in starts:
        h = None; data = []
        for line in open(p):
            if line.startswith("#"):
                tok = line[1:].split()
                if tok and tok[0].lower() == "time":
                    h = tok
                continue
            v = re.sub(r"[()]", " ", line).split()
            if v:
                try:
                    data.append([float(x) for x in v])
                except ValueError:
                    pass
        if data:
            w = min(len(r) for r in data)
            a = np.array([r[:w] for r in data])
            if rows:
                rows = [r for r in rows if r[0] < a[0, 0]]
            rows.extend(a.tolist()); head = h or head
    a = np.array(rows)
    return head, a


def sets_csv(case, region, fo, t, name):
    """A sampled line written by a `sets` function object: dict column -> array."""
    base = _fo_base(case, region, fo, f"{name}*")
    ts = sorted(glob.glob(f"{base}/*/"), key=lambda p: abs(float(p.rstrip('/').split('/')[-1]) - t))
    if not ts:
        raise FileNotFoundError(base)
    d = ts[0]
    fs = glob.glob(f"{d}/{name}*.csv") + glob.glob(f"{d}/{name}*.xy")
    out = {}
    for f in fs:
        raw = open(f).read().splitlines()
        hdr = raw[0].lstrip("#").replace(",", " ").split()
        a = np.array([[float(x) for x in r.replace(",", " ").split()] for r in raw[1:] if r.strip()])
        for j, h in enumerate(hdr):
            out[h] = a[:, j]
    out["_time"] = float(d.rstrip("/").split("/")[-1])
    return out


# ----------------------------------------------------------------------------- logs
def cpu_hours(case):
    """(core-hours, simulated seconds) over every solver log of the case, restarts included.
    Each run inside a log starts with an 'Exec   :' banner; ClockTime is its wall time, and
    core-hours = ranks x wall time."""
    import subprocess
    tot, span = 0.0, 0.0
    for f in sorted(set(glob.glob(f"{case}/log.*Foam*") + glob.glob(f"{case}/log.cht*"))):
        # logs reach 10+ GB: let grep keep only the lines needed
        s = subprocess.run(["grep", "-E", r"^(Exec +:|nProcs +:|Time = |ExecutionTime = )", f],
                           capture_output=True, text=True).stdout
        for run in re.split(r"\n(?=Exec\s+:)", s):
            ct = re.findall(r"ClockTime = ([\d.eE+]+) s", run)
            if not ct:
                continue
            m = re.search(r"nProcs\s*:\s*(\d+)", run)
            tot += (int(m.group(1)) if m else 1) * float(ct[-1]) / 3600.0
            tt = re.findall(r"(?m)^Time = ([\d.eE+-]+)", run)
            if len(tt) > 1:
                span += float(tt[-1]) - float(tt[0])
    return tot, span


def wall_fluxes(case, region="solid", fo="wallFluxes"):
    """wallHeatFlux.dat -> {patch: (t, Q_wedge [W])}, restarts concatenated (later wins).
    Sign as written by OpenFOAM on the solid side: + = into the solid."""
    base = _fo_base(case, region, fo, "wallHeatFlux.dat")
    out = {}
    for p in sorted(glob.glob(f"{base}/*/wallHeatFlux.dat"), key=lambda x: float(x.split("/")[-2])):
        rows = {}
        for line in open(p):
            if line.startswith("#"):
                continue
            v = line.split()
            if len(v) >= 5:
                rows.setdefault(v[1], []).append((float(v[0]), float(v[4])))
        for k, r in rows.items():
            a = np.array(r)
            if k in out:
                old = out[k]; keep = old[0] < a[0, 0]
                out[k] = (np.concatenate([old[0][keep], a[:, 0]]), np.concatenate([old[1][keep], a[:, 1]]))
            else:
                out[k] = (a[:, 0], a[:, 1])
    return out
