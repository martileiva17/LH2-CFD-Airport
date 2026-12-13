#!/usr/bin/env python3
"""Superpone casos ya guardados con guardar_resultados.py.

Uso:
    python3 comparar_casos.py P37_base_corregido P37_descarga_01 [...]
Lee estudiantes/proyecto_P37/resultados/<caso>/series.csv y perfiles_T.csv y escribe
resultados/comparacion_<caso1>_vs_<caso2>....png junto con este script.
"""
import csv, os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(os.path.dirname(HERE), "resultados")


def load(path):
    with open(path) as f:
        rows = list(csv.reader(f))
    head, data = rows[0], np.array(rows[1:], dtype=float)
    return head, data


casos = sys.argv[1:]
fig, ax = plt.subplots(1, 3, figsize=(15, 4.5))
for c in casos:
    h, s = load(os.path.join(RES, c, "series.csv"))
    ax[0].plot(s[:, 0], s[:, 2] / 1e3, label=c)
    ax[1].plot(s[:, 0], s[:, 4] / 1e3, label=c)
    hp, pr = load(os.path.join(RES, c, "perfiles_T.csv"))
    ax[2].plot(pr[:, -1], pr[:, 0], label=f"{c} ({hp[-1].split('=')[1]})")
ax[0].set(xlabel="t [s]", ylabel="p vapor [kPa]", title="Presión del vapor")
ax[1].set(xlabel="t [s]", ylabel="masa de líquido [t]", title="Líquido en el tanque")
ax[2].set(xlabel="T [K]", ylabel="z [m]", title="T(z) en r ≈ R/2, último tiempo")
for a in ax:
    a.legend(fontsize=8)
fig.tight_layout()
out = os.path.join(RES, "comparacion_" + "_vs_".join(casos) + ".png")
fig.savefig(out, dpi=110); print(out)
