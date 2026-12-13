#!/usr/bin/env python3
"""Write every generated asset of the interface-H2 paper into its repository.

    python3 make_paper_assets.py --repo ~/interface-H2-paper [--push] [--only fig1 fig2 ...]

  figures/*.pdf        make_paper_figures.py (all, or --only)
  numbers.tex          one macro per simulated number; missing -> \\TBD{...}
  tables/*.tex         cases, metrics, conservation
  reports/numbers.md   the same numbers as a readable table (source case, time)

Never touches main.tex, sections/ or reports/sections/ (authors and Claude-on-request only).
With --push: git pull --rebase, add the generated paths, commit, push (retries once).
"""
import argparse
import datetime
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import make_paper_figures as mf   # noqa: E402
import foamio as fio              # noqa: E402

TANKS = mf.TANKS3
TAG = {"H2_LF95": "HtwoLFninetyfive", "H2_LF30": "HtwoLFthirty", "N2_K80": "NtwoKangLFeighty"}
MTAG = {"vof": "VoF", "ee": "EE"}


def macro(name, value, fmt="{:.3g}", what=None):
    if value is None or (isinstance(value, float) and not np.isfinite(value)):
        return f"\\newcommand{{\\{name}}}{{\\TBD{{{what or name}}}}}"
    return f"\\newcommand{{\\{name}}}{{{fmt.format(value) if not isinstance(value, str) else value}}}"


def at(S, k, t):
    if S is None or k not in S or len(S["t"]) == 0 or t > S["t"][-1] + 1e-6:
        return None
    return float(np.interp(t, S["t"], S[k]))


def numbers():
    """(tex lines, markdown rows)."""
    tex, md = [], []
    probe_t = [60.0, 300.0, 600.0]
    for tk in TANKS:
        for m in mf.MODELS:
            key = mf.case_of(tk, m); S = mf.series(key); base = f"{MTAG[m]}{TAG[tk]}"
            for t in probe_t:
                tt = f"{int(t)}"
                tt_w = {"60": "Sixty", "300": "ThreeHundred", "600": "SixHundred"}[tt]
                dp = None if at(S, "pV", t) is None else (at(S, "pV", t) - S["pV"][0]) / 1e3
                for k, v, f, unit in (("Dp", dp, "{:.3g}", "kPa"),
                                      ("hIL", at(S, "hIL", t), "{:.3g}", "W/m2/K"),
                                      ("hIV", at(S, "hIV", t), "{:.3g}", "W/m2/K"),
                                      ("dL", None if at(S, "dL", t) is None else 1e3 * at(S, "dL", t), "{:.3g}", "mm"),
                                      ("mnet", None if at(S, "m_net", t) is None else 1e3 * at(S, "m_net", t), "{:.3g}", "g/s"),
                                      ("eta", at(S, "eta", t), "{:.3f}", "-")):
                    name = f"{k}{base}{tt_w}"
                    tex.append(macro(name, v, f, f"{k} {m} {tk} {tt} s"))
                    md.append((name, "TBD" if v is None else f.format(v), unit, key, f"{tt} s"))
            p = mf.available(key)
            if p:
                ch, span = fio.cpu_hours(p)
                v = ch / span if span > 0 else None
            else:
                v = None
            tex.append(macro(f"Cost{base}", v, "{:.3g}", f"core-h/s {m} {tk}"))
            md.append((f"Cost{base}", "TBD" if v is None else f"{v:.3g}", "core-h per simulated s", key, "all"))
    return tex, md


def table_cases():
    rows = []
    for tk in TANKS + ["AYD"]:
        T = mf.tank(tk)
        rows.append(f"{T['label']} & {T['fluid']} & {T['R']} & {T['H']} & {T['wall']} & {T['z_int']} \\\\")
    return ("\\begin{tabular}{llrrrr}\n\\toprule\nTank & Fluid & $R$ / m & $H$ / m & wall / m & "
            "$z_i$ / m \\\\\n\\midrule\n" + "\n".join(rows).replace("_", "\\_").replace("TO-FILL", "\\TBD{}")
            + "\n\\bottomrule\n\\end{tabular}\n")


def table_conservation():
    rows = []
    for tk in TANKS:
        for m in mf.MODELS:
            key = mf.case_of(tk, m); S = mf.series(key)
            if S is None or not np.isfinite(S["mass"]).any():
                rows.append(f"{mf.tank(tk)['label']} & {mf.MLABEL[m]} & \\TBD{{}} & \\TBD{{}} \\\\"); continue
            mm = S["mass"][np.isfinite(S["mass"])]
            rows.append(f"{mf.tank(tk)['label']} & {mf.MLABEL[m]} & {S['t'][-1]:.0f} & "
                        f"{100*np.max(np.abs(mm - mm[0]))/mm[0]:.2e} \\\\")
    return ("\\begin{tabular}{llrr}\n\\toprule\nTank & Model & $t_\\mathrm{end}$ / s & max mass drift / \\% \\\\\n"
            "\\midrule\n" + "\n".join(rows) + "\n\\bottomrule\n\\end{tabular}\n")


def git(repo, *a, check=True):
    return subprocess.run(["git", "-C", repo, *a], capture_output=True, text=True, check=check)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", default=os.path.expanduser(mf.REG.get("paper_repo", "~/interface-H2-paper")))
    ap.add_argument("--push", action="store_true"); ap.add_argument("--only", nargs="*")
    a = ap.parse_args(); repo = os.path.expanduser(a.repo)
    if a.push:
        git(repo, "pull", "--rebase", "--quiet", check=False)
    figs = mf.main(os.path.join(repo, "figures"), a.only or [])
    now = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
    tex, md = numbers()
    open(os.path.join(repo, "numbers.tex"), "w").write(
        f"% GENERATED by cryo-foam (Kang_multiphase) .../cvof/paper/make_paper_assets.py on {now}. Do not edit: rerun the script.\n"
        "\\providecommand{\\TBD}[1]{\\textcolor{red}{[TBD: #1]}}\n" + "\n".join(tex) + "\n")
    os.makedirs(os.path.join(repo, "tables"), exist_ok=True)
    open(os.path.join(repo, "tables", "cases.tex"), "w").write(table_cases())
    open(os.path.join(repo, "tables", "conservation.tex"), "w").write(table_conservation())
    with open(os.path.join(repo, "reports", "numbers.md"), "w") as f:
        f.write(f"# Generated numbers ({now})\n\nGENERATED by make_paper_assets.py: do not edit. "
                "Macro names as in numbers.tex.\n\n| macro | value | unit | case | time |\n|---|---|---|---|---|\n")
        f.writelines(f"| `\\{n}` | {v} | {u} | {c} | {t} |\n" for n, v, u, c, t in md)
    print(f"wrote {len(figs)} figures, {len(tex)} macros, 2 tables into {repo}")
    if a.push:
        git(repo, "add", "figures", "numbers.tex", "tables", "reports/numbers.md")
        if git(repo, "diff", "--cached", "--quiet", check=False).returncode:
            git(repo, "commit", "-q", "-m", f"assets: regenerated from the campaign ({now})")
            for _ in range(2):
                if git(repo, "push", "-q", check=False).returncode == 0:
                    print("pushed"); break
                git(repo, "pull", "--rebase", "--quiet", check=False)
        else:
            print("no change")


if __name__ == "__main__":
    main()
