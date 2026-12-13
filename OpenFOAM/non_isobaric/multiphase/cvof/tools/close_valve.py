#!/usr/bin/env python3
"""Close the vent of a vented (isobaric) case at its latest written time: the start of the
sealed (non-isobaric) period.  The mesh is NOT touched: only the boundary conditions of the
vent patch `top` change, from an outlet at constant pressure to an impermeable wall, so the
vented and sealed legs are on a bit-identical mesh.

    python3 close_valve.py <case> <new_endTime>

Rewrites the `top` entry of every cryogen field of the latest time in every processor
directory, sets startFrom latestTime and the new endTime.  Run it only after tools/gate.py
says the vented leg has reached the pseudo-steady state, and record the seal time.
(Generalised from the Seo campaign, Seo/final/iso2d/close_valve.py.)
"""
import glob, os, re, sys

# uniform placeholders, never $internalField (decomposed fields are nonuniform lists and the
# macro aborts the restart); p/p_rgh are recomputed, the others are not used by the solver.
SHUT = {
    "p_rgh":        "    top\n    {\n        type            fixedFluxPressure;\n        value           uniform 1e5;\n    }",
    "p":            "    top\n    {\n        type            calculated;\n        value           uniform 1e5;\n    }",
    "U":            "    top\n    {\n        type            noSlip;\n    }",
    "T":            "    top\n    {\n        type            zeroGradient;\n    }",
    "alpha.liquid": "    top\n    {\n        type            zeroGradient;\n    }",
    # the vent is typed `patch` (not wall) so wallDist ignores it; wall functions are
    # refused on non-wall patches, hence zeroGradient
    "k":            "    top\n    {\n        type            zeroGradient;\n    }",
    "omega":        "    top\n    {\n        type            zeroGradient;\n    }",
    "nut":          "    top\n    {\n        type            calculated;\n        value           uniform 0;\n    }",
    "alphat":       "    top\n    {\n        type            calculated;\n        value           uniform 0;\n    }",
}


def latest(d):
    ts = []
    for e in os.listdir(d):
        try:
            ts.append((float(e), e))
        except ValueError:
            pass
    return max(ts)[1]


def main():
    case, end = os.path.abspath(sys.argv[1]), sys.argv[2]
    procs = sorted(glob.glob(f"{case}/processor*"))
    assert procs, f"{case} is not decomposed"
    t = latest(procs[0])
    n = 0
    for p in procs:
        for f, entry in SHUT.items():
            fp = f"{p}/{t}/cryogen/{f}"
            if not os.path.exists(fp):
                continue
            s = open(fp).read()
            s2, k = re.subn(r"(?ms)^    top\s*\n?\s*\{.*?^    \}", entry, s, count=1)
            if not k:
                s2, k = re.subn(r"(?m)^    top \{[^}]*\}", entry, s, count=1)
            if k:
                open(fp, "w").write(s2); n += 1
            else:
                print(f"  WARNING: no 'top' entry in {fp}")
    c = f"{case}/system/controlDict"; s = open(c).read()
    s = re.sub(r"(?m)^startFrom\s+\S+;", "startFrom       latestTime;", s, count=1)
    s = re.sub(r"(?m)^endTime\s+\S+;", f"endTime         {end};", s, count=1)
    open(c, "w").write(s)
    print(f"{case}: valve closed at t = {t} ({n} field files, {len(procs)} ranks); endTime {end}")
    print(f"  record the seal time {t} in the case README, then rerun it: cd {case} && ./run_local.sh")


if __name__ == "__main__":
    main()
