"""Figuras do T7: diferenças C2 − C1 e tempo de propagação SPEI → SSMI (C2), Paraná.

Entrada: data/processed/t7_resumo_pr.nc. Saída: outputs/figuras/t7_*.png
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
from matplotlib.colors import BoundaryNorm, LinearSegmentedColormap, ListedColormap

RAIZ = Path(__file__).resolve().parents[1]
res = xr.open_dataset(RAIZ / "data" / "processed" / "t7_resumo_pr.nc")
ext = (float(res.lon.min()) - 0.005, float(res.lon.max()) + 0.005, float(res.lat.min()) - 0.005, float(res.lat.max()) + 0.005)
DIV = LinearSegmentedColormap.from_list("div", ["#b42b2c", "#ec4647", "#efefef", "#338ced", "#1757ac"])
DIV.set_bad("white")
CINZA = "#555555"


def painel(ax, arr, cmap, titulo, rotulo, vmin=None, vmax=None, norm=None, ticks=None):
    im = ax.imshow(arr, cmap=cmap, vmin=vmin, vmax=vmax, norm=norm, extent=ext, interpolation="nearest")
    cb = plt.colorbar(im, ax=ax, shrink=0.75, ticks=ticks, extend="both" if norm is None else "neither")
    cb.set_label(rotulo, fontsize=7)
    cb.ax.tick_params(labelsize=6)
    cb.outline.set_visible(False)
    painel.cb = cb
    v = arr[np.isfinite(arr)]
    ax.set_title(titulo, fontsize=8, loc="left")
    ax.text(0.01, 0.02, f"média {v.mean():+.2f}; p5/p95 {np.percentile(v, 5):+.2f}/{np.percentile(v, 95):+.2f}",
            transform=ax.transAxes, fontsize=6, color=CINZA)
    ax.tick_params(colors=CINZA, labelsize=6)
    for s in ax.spines.values():
        s.set_visible(False)


# 1. Diferenças C2 − C1
fig, axs = plt.subplots(2, 2, figsize=(9, 6.2), dpi=200)
d = [("dDEF_C2_C1", "ΔDEF anual (1991–2020)", "mm/ano", 40),
     ("dEXC_C2_C1", "ΔEXC anual (1991–2020)", "mm/ano", 40),
     ("dfreq_C2_C1", "Δ frequência de eventos SSMI < −1 (1961–2025)", "eventos/ano", 0.1),
     ("ddur_C2_C1", "Δ duração média dos eventos SSMI < −1", "meses", 1.0)]
for ax, (v, tit, rot, lim) in zip(axs.flat, d):
    painel(ax, res[v].values, DIV, tit, rot, -lim, lim)
fig.suptitle("Diferenças C2 (CAD do solo) − C1 (CAD 100 mm), Paraná, grade 0,01°", x=0.02, ha="left", fontsize=10)
fig.tight_layout()
fig.savefig(RAIZ / "outputs" / "figuras" / "t7_diferencas_C2_C1.png")

# 2. Tempo de propagação (escala do SPEI com maior correlação com o SSMI de C2)
azul = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]
limites = [0.5, 1.5, 2.5, 3.5, 4.5, 6.5, 9.5, 12.5]
fig, axs = plt.subplots(1, 2, figsize=(9, 3.4), dpi=200)
painel(axs[0], res["propagacao_k_C2"].values, ListedColormap(azul), "Escala do SPEI mais correlacionada com o SSMI (C2)",
       "meses", norm=BoundaryNorm(limites, len(azul)), ticks=[1, 2, 3, 4, 5.5, 8, 11])
painel.cb.set_ticklabels(["1", "2", "3", "4", "5–6", "7–9", "10–12"])
seq = LinearSegmentedColormap.from_list("seq", ["#cce3fd", "#338ced", "#0e3d7e"])
painel(axs[1], res["propagacao_r_C2"].values, seq, "Correlação nessa escala", "r de Pearson", 0.5, 1.0)
fig.suptitle("Propagação da seca meteorológica (SPEI) para o solo (SSMI, C2), 1961–2025", x=0.02, ha="left", fontsize=10)
fig.tight_layout()
fig.savefig(RAIZ / "outputs" / "figuras" / "t7_propagacao_C2.png")
print("figuras salvas")
