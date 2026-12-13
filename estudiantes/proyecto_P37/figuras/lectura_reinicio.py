"""Lectura de los registros de postProcessing cuando una corrida se CONTINUÓ (startFrom latestTime).

Al continuar, OpenFOAM v2506 no siempre crea una carpeta <t_reinicio>/: si el archivo ya existe en 0/, escribe la serie
en `<nombre>_0.dat` y deja el `<nombre>.dat` original corto (caso P37_c1_descarga_4in_v2: prueba de 0.5 s y luego
continuación a 30 s). Estas funciones eligen, para cada registro, la variante que llega más lejos en el tiempo y luego
usan los lectores del curso (`foamio`), sin modificarlos ni tocar los archivos del caso.
"""
import glob, os
import numpy as np
import foamio as F


def _ultimo_t(p):
    t = None
    for line in open(p):
        if line.strip() and not line.startswith("#"):
            t = line.split()[0]
    try:
        return float(t)
    except (TypeError, ValueError):
        return -1.0


def mejor_nombre(case, region, fo, fname):
    """fname o su variante _N que llega más lejos (último tiempo; empate -> más filas)."""
    stem, ext = os.path.splitext(fname)
    cands = {}
    for base in (f"{case}/postProcessing/{region}/{fo}", f"{case}/postProcessing/{fo}/{region}"):
        for p in glob.glob(f"{base}/*/{stem}*{ext}"):
            n = os.path.basename(p)
            if n == fname or (n.startswith(stem + "_") and n[len(stem) + 1:-len(ext)].isdigit()):
                cands.setdefault(n, []).append(p)
    if not cands:
        return fname
    return max(cands, key=lambda n: (max(_ultimo_t(p) for p in cands[n]), sum(1 for p in cands[n] for _ in open(p))))


def fo_table(case, region, fo, fname):
    return F.fo_table(case, region, fo, mejor_nombre(case, region, fo, fname))


def wall_fluxes(case, region="solid", fo="wallFluxes"):
    n = mejor_nombre(case, region, fo, "wallHeatFlux.dat")
    if n == "wallHeatFlux.dat":
        return F.wall_fluxes(case, region, fo)
    out = {}
    for p in glob.glob(f"{case}/postProcessing/{region}/{fo}/*/{n}") + glob.glob(f"{case}/postProcessing/{fo}/{region}/*/{n}"):
        rows = {}
        for line in open(p):
            if line.startswith("#"):
                continue
            v = line.split()
            if len(v) >= 5:
                rows.setdefault(v[1], []).append((float(v[0]), float(v[4])))
        for k, r in rows.items():
            a = np.array(sorted(r))
            out[k] = (a[:, 0], a[:, 1])
    return out
