"""Figuras do piloto (PR) e do Sul (PR, SC, RS), num estilo só.

Uso: python scripts/figuras.py [nome ...]   (sem nomes: todas). Saída: outputs/figuras/<nome>.png
Mapas por UF: entradas, climatologia, seca, c3c2, c2c1, propagacao (UF=PR|SC|RS, padrão PR).
Só PR: t2b, p08, sensibilidade, validacao. Sul: sul, ciclo, area_seca.

Cores (paleta de referência da skill dataviz): sequencial azul para água (P, ETR, EXC, CAD);
sequencial laranja para secura (ETo, DEF, eventos); divergente vermelho–cinza–azul com
vermelho = mais déficit / menos água; cenários C1, C2, C3 = azul, laranja, água-marinha.
"""
import os
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr
from matplotlib.colors import BoundaryNorm, LinearSegmentedColormap, ListedColormap, LogNorm

from bhc_solo import dados
from bhc_solo.grade import Bilinear

RAIZ = Path(__file__).resolve().parents[1]
PROC = RAIZ / "data" / "processed"
SAIDA = RAIZ / "outputs" / "figuras"
UF = os.environ.get("UF", "PR").lower()
UFS = ("pr", "sc", "rs")
NOME_UF = {"pr": "Paraná", "sc": "Santa Catarina", "rs": "Rio Grande do Sul"}
CAL = slice("1991", "2020")

TEXTO, TEXTO2, GRADE = "#191919", "#666666", "#e5e5e5"
AZUL = LinearSegmentedColormap.from_list("azul", ["#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"])
LARANJA = LinearSegmentedColormap.from_list("laranja", ["#fde3d3", "#f9b48c", "#f47230", "#c4521a", "#7a300c"])
DIV = LinearSegmentedColormap.from_list("div", ["#b42b2c", "#ec4647", "#efefef", "#338ced", "#1757ac"])  # − vermelho
DIV_R = DIV.reversed()  # + vermelho (ΔDEF: mais déficit em vermelho)
for c in (AZUL, LARANJA, DIV, DIV_R):
    c.set_bad((0, 0, 0, 0))  # transparente: no mosaico do Sul uma UF não cobre a vizinha
COR_CEN = {"C1": "#257de0", "C2": "#f47230", "C3": "#00b894"}
ROTULO_CEN = {"C1": "C1 (CAD 100 mm)", "C2": "C2 (CAD do solo, 0–100 cm)", "C3": "C3 (CAD até a rocha)"}

plt.rcParams.update({"font.size": 7, "axes.titlesize": 8, "axes.titlelocation": "left", "axes.edgecolor": GRADE,
                     "axes.labelcolor": TEXTO2, "xtick.color": TEXTO2, "ytick.color": TEXTO2,
                     "text.color": TEXTO, "figure.dpi": 200, "savefig.dpi": 200, "savefig.bbox": "tight"})


# ---------------------------------------------------------------- utilidades
def abrir(nome):
    return xr.open_dataset(dados.caminho(nome))


_DENTRO = {}


def dentro_uf(ds):
    """Máscara (lat, lon) do interior da UF na grade de ds (frac_valida finita no cad_<uf>_1km), ou None."""
    for u in UFS:
        if u not in _DENTRO:
            c = abrir(f"cad_{u}_1km.nc")
            _DENTRO[u] = (c.lat.values, c.lon.values, np.isfinite(c.frac_valida.values))
        la, lo, m = _DENTRO[u]
        if la.shape == ds.lat.shape and lo.shape == ds.lon.shape and np.allclose(la, ds.lat.values):
            return m
    return None


def preencher(ds, arr):
    """SÓ PARA A FIGURA: pixels sem dado dentro da UF (área urbana, água; ~0,7 % do PR) recebem o valor do
    pixel válido mais próximo, para o mapa não ter buracos. Os dados e as estatísticas não mudam."""
    from scipy.ndimage import distance_transform_edt
    dentro = dentro_uf(ds)
    vazio = ~np.isfinite(arr)
    if dentro is None or not (vazio & dentro).any() or vazio.all():
        return arr, dentro
    _, (iy, ix) = distance_transform_edt(vazio, return_indices=True)
    preencher.usado = True
    return np.where(vazio & dentro, arr[iy, ix], arr), dentro


preencher.usado = False
NOTA = "Área urbana e corpos d'água não têm CAD (sem dado); no mapa recebem a cor do pixel vizinho."


def salvar(fig, nome):
    if preencher.usado:
        fig.text(0.02, -0.01, NOTA, fontsize=6, color=TEXTO2, ha="left", va="top")
        preencher.usado = False
    arq = SAIDA / f"{nome}.png"
    fig.savefig(arq)
    plt.close(fig)
    print(arq.relative_to(RAIZ))


def extensao(ds):
    d = float(abs(ds.lat[1] - ds.lat[0])) / 2
    return (float(ds.lon.min()) - d, float(ds.lon.max()) + d, float(ds.lat.min()) - d, float(ds.lat.max()) + d)


def norte_para_cima(ds, arr):
    return arr[::-1] if ds.lat.values[0] < ds.lat.values[-1] else arr


def mapa(ax, ds, arr, cmap, titulo, rotulo, vmin=None, vmax=None, norm=None, ticks=None, extend="neither",
         estat=True, barra=True):
    """Um painel de mapa: raster a 0,01° sem suavização, contorno da UF, barra de cores e resumo."""
    arr = np.asarray(arr, float)
    vis, dentro = preencher(ds, arr)
    im = ax.imshow(norte_para_cima(ds, vis), cmap=cmap, vmin=vmin, vmax=vmax, norm=norm, extent=extensao(ds),
                   interpolation="nearest")
    contorno(ax, ds, dentro if dentro is not None else np.isfinite(arr))
    ax.set_aspect(1 / np.cos(np.deg2rad(float(ds.lat.mean()))))
    ax.set_title(titulo)
    ax.tick_params(labelsize=6, length=2)
    for s in ax.spines.values():
        s.set_visible(False)
    if barra:
        cb = plt.colorbar(im, ax=ax, shrink=0.8, ticks=ticks, extend=extend, pad=0.02)
        cb.set_label(rotulo, fontsize=6.5)
        cb.ax.tick_params(labelsize=6, length=2)
        cb.outline.set_visible(False)
        mapa.cb = cb
    if estat:
        v = arr[np.isfinite(arr)]
        ax.text(0.01, 0.01, f"média {fmt(v.mean())}; p5–p95 {fmt(np.percentile(v, 5))} a {fmt(np.percentile(v, 95))}",
                transform=ax.transAxes, fontsize=5.5, color=TEXTO2)
    return im


def fmt(x):
    return f"{x:.0f}" if abs(x) >= 20 else f"{x:.2g}" if abs(x) < 1 else f"{x:.1f}"


def contorno(ax, ds, ok):
    ax.contour(ds.lon.values, ds.lat.values, ok.astype(float), levels=[0.5], colors=TEXTO2, linewidths=0.4)


def limites(arr, p=98):
    v = np.abs(np.asarray(arr)[np.isfinite(arr)])
    return float(np.percentile(v, p))


def media_espacial(arq, var, sel=CAL, mascara=None):
    """Série mensal da média espacial de uma variável de um arquivo grande (lido em blocos com dask)."""
    ds = xr.open_dataset(dados.caminho(arq), chunks={"tempo": 60})
    da = ds[var].sel(tempo=sel)
    if mascara is not None:
        da = da.where(mascara)
    return da.mean(("lat", "lon")).compute()


def clima_medio(uf, ok_fino, ds_fino):
    """P e ETo mensais 1991-2020 médios sobre os pixels finos válidos, com os pesos bilineares do T6.

    A média espacial do campo interpolado é a média ponderada das células grossas (pesos = soma dos
    pesos bilineares de cada célula), sem montar a grade fina.
    """
    cl = abrir(f"clima_{uf}_mensal_brdwgd.nc").sel(tempo=CAL)
    jj, ii = np.nonzero(ok_fino)
    b = Bilinear(cl.lat.values, cl.lon.values, np.isfinite(cl.P.isel(tempo=0).values),
                 ds_fino.lat.values[jj], ds_fino.lon.values[ii])
    peso = np.bincount(b.idx.ravel(), b.w.ravel(), minlength=cl.lat.size * cl.lon.size)
    peso /= peso.sum()
    out = {}
    for v in ("P", "ETo"):
        x = np.nan_to_num(cl[v].values.reshape(cl.sizes["tempo"], -1))
        out[v] = xr.DataArray(x @ peso, dims="tempo", coords={"tempo": cl.tempo})
    return out


def clima_anual_fino(uf, ds_fino):
    """P e ETo anuais médios 1991-2020 na grade fina (interpolação bilinear da soma, que é linear)."""
    from bhc_solo.grade import para_grade_fina
    cl = abrir(f"clima_{uf}_mensal_brdwgd.nc").sel(tempo=CAL)
    return {v: para_grade_fina(cl[v].sum("tempo", min_count=1) / 30, ds_fino.lat, ds_fino.lon).values for v in ("P", "ETo")}


# ---------------------------------------------------------------- mapas por UF
def fig_entradas(uf=UF):
    cad = abrir(f"cad_{uf}_1km.nc")
    fig, axs = plt.subplots(2, 2, figsize=(8, 6))
    mapa(axs[0, 0], cad, cad.C2, AZUL, "CAD C2: solo 0–100 cm limitado à raiz (z_ef)", "mm", 60, 160, extend="both")
    mapa(axs[0, 1], cad, cad.C3, AZUL, "CAD C3: solo até a rocha (escala log)", "mm", norm=LogNorm(300, 6000),
         ticks=[300, 500, 1000, 2000, 5000], extend="both")
    mapa.cb.set_ticklabels(["300", "500", "1000", "2000", "5000"])
    mapa(axs[1, 0], cad, cad.z_ef, AZUL, "Profundidade efetiva das raízes, z_ef", "cm", 60, 100)
    mapa(axs[1, 1], cad, cad.prof_rocha / 100, AZUL, "Profundidade até a rocha (SoilGrids 2017, escala log)", "m",
         norm=LogNorm(2, 60), ticks=[2, 5, 10, 20, 50], extend="both")
    mapa.cb.set_ticklabels(["2", "5", "10", "20", "50"])
    fig.suptitle(f"Entradas do balanço hídrico, {NOME_UF[uf]}, grade 0,01° (uso e cobertura 2025)",
                 x=0.02, ha="left", fontsize=9)
    fig.tight_layout()
    salvar(fig, f"{uf}_entradas")


def fig_climatologia(uf=UF):
    res = abrir(f"t7_resumo_{uf}.nc")
    ok = np.isfinite(res.DEF_C2.values)
    cl = clima_anual_fino(uf, res)
    fig, axs = plt.subplots(2, 3, figsize=(11, 5.6))
    lim_agua = (1000, 2400)
    mapa(axs[0, 0], res, np.where(ok, cl["P"], np.nan), AZUL, "Precipitação, P", "mm/ano", *lim_agua, extend="both")
    mapa(axs[0, 1], res, np.where(ok, cl["ETo"], np.nan), LARANJA, "Evapotranspiração de referência, ETo", "mm/ano",
         900, 1500, extend="both")
    mapa(axs[0, 2], res, np.where(ok, cl["P"] - cl["ETo"], np.nan), DIV, "P − ETo", "mm/ano", -1000, 1000,
         extend="both")
    mapa(axs[1, 0], res, res.ETR_C2, AZUL, "Evapotranspiração real, ETR (C2)", "mm/ano", 800, 1400, extend="both")
    mapa(axs[1, 1], res, res.DEF_C2, LARANJA, "Deficiência hídrica, DEF (C2)", "mm/ano", 0, 300, extend="max")
    mapa(axs[1, 2], res, res.EXC_C2, AZUL, "Excedente hídrico, EXC (C2)", "mm/ano", 0, 1400, extend="max")
    fig.suptitle(f"Balanço hídrico climatológico 1991–2020, {NOME_UF[uf]}, cenário C2", x=0.02, ha="left", fontsize=9)
    fig.tight_layout()
    salvar(fig, f"{uf}_climatologia")


def fig_seca(uf=UF):
    res = abrir(f"t7_resumo_{uf}.nc")
    fig, axs = plt.subplots(2, 3, figsize=(11, 5.6))
    linhas = (("SPEI3", "seca meteorológica (SPEI-3)"), ("SSMI_C2", "seca no solo (SSMI, C2)"))
    cols = (("frequencia_ano", "eventos por ano", "eventos/ano", 0.4, 1.8),
            ("duracao_media", "duração média", "meses", 1, 5),
            ("severidade_media", "severidade média", "soma de |índice|", 0.5, 4))
    for i, (pre, nome) in enumerate(linhas):
        for j, (v, tit, rot, a, b) in enumerate(cols):
            mapa(axs[i, j], res, res[f"{pre}_{v}"], LARANJA, f"{tit.capitalize()}, {nome}", rot, a, b, extend="both")
    fig.suptitle(f"Eventos de seca com índice < −1, 1961–2025, {NOME_UF[uf]}", x=0.02, ha="left", fontsize=9)
    fig.tight_layout()
    salvar(fig, f"{uf}_seca")


def _diferencas(uf, a, b, nome):
    res = abrir(f"t7_resumo_{uf}.nc")
    d = {"DEF": res[f"DEF_{b}"] - res[f"DEF_{a}"], "EXC": res[f"EXC_{b}"] - res[f"EXC_{a}"],
         "freq": res[f"SSMI_{b}_frequencia_ano"] - res[f"SSMI_{a}_frequencia_ano"],
         "dur": res[f"SSMI_{b}_duracao_media"] - res[f"SSMI_{a}_duracao_media"]}
    fig, axs = plt.subplots(2, 2, figsize=(8, 6))
    lim = max(limites(d["DEF"]), limites(d["EXC"]))
    lim = float(np.ceil(lim / 10) * 10)
    mapa(axs[0, 0], res, d["DEF"], DIV_R, f"ΔDEF anual ({b} − {a}), 1991–2020", "mm/ano", -lim, lim, extend="both")
    mapa(axs[0, 1], res, d["EXC"], DIV, f"ΔEXC anual ({b} − {a}), 1991–2020", "mm/ano", -lim, lim, extend="both")
    lf = round(limites(d["freq"]), 2) or 0.1
    mapa(axs[1, 0], res, d["freq"], DIV_R, "Δ eventos SSMI < −1 por ano, 1961–2025", "eventos/ano", -lf, lf,
         extend="both")
    ld = round(limites(d["dur"]), 1) or 1
    mapa(axs[1, 1], res, d["dur"], DIV_R, "Δ duração média dos eventos", "meses", -ld, ld, extend="both")
    fig.suptitle(f"{ROTULO_CEN[b]} menos {ROTULO_CEN[a]}, {NOME_UF[uf]}. Vermelho: mais seco em {b}",
                 x=0.02, ha="left", fontsize=9)
    fig.tight_layout()
    salvar(fig, f"{uf}_{nome}")


def fig_c2c1(uf=UF):
    _diferencas(uf, "C1", "C2", "dif_C2_C1")


def fig_c3c2(uf=UF):
    _diferencas(uf, "C2", "C3", "dif_C3_C2")


PROP_CORES = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]
PROP_LIM = [0.5, 1.5, 2.5, 3.5, 4.5, 6.5, 9.5, 12.5]


def fig_propagacao(uf=UF):
    res = abrir(f"t7_resumo_{uf}.nc")
    fig, axs = plt.subplots(2, 3, figsize=(11, 5.6))
    for j, c in enumerate(("C1", "C2", "C3")):
        mapa(axs[0, j], res, res[f"propagacao_k_{c}"], ListedColormap(PROP_CORES), f"Escala k do SPEI-k mais "
             f"correlacionada com o SSMI, {c}", "meses", norm=BoundaryNorm(PROP_LIM, 7), ticks=[1, 2, 3, 4, 5.5, 8, 11])
        mapa.cb.set_ticklabels(["1", "2", "3", "4", "5–6", "7–9", "10–12"])
        mapa(axs[1, j], res, res[f"propagacao_r_{c}"], AZUL, f"Correlação nessa escala, {c}", "r de Pearson", 0.4, 1.0,
             extend="min")
    fig.suptitle(f"Propagação da seca meteorológica (SPEI) para o solo (SSMI), 1961–2025, {NOME_UF[uf]}",
                 x=0.02, ha="left", fontsize=9)
    fig.tight_layout()
    salvar(fig, f"{uf}_propagacao")


# ---------------------------------------------------------------- só PR
def _def_anual(arq_a, arq_b):
    """ΔDEF anual médio 1991-2020 de b − a com a mesma ETo: ΔDEF = ETR_a − ETR_b."""
    a = xr.open_dataset(dados.caminho(arq_a), chunks={"tempo": 60}).ETR.sel(tempo=CAL)
    b = xr.open_dataset(dados.caminho(arq_b), chunks={"tempo": 60}).ETR.sel(tempo=CAL)
    return ((a - b).sum("tempo", min_count=1) / 30).compute()


def fig_t2b():
    cal = abrir("cad_pr_1km_calendario.nc")
    soja = ((cal.get("tem_soja_milho2", cal.get("frac_soja_milho2")) > 0) | (cal.K_s1_95 > 0)).values
    d = _def_anual("bhc_pr_C2fixo.nc", "bhc_pr_C2cal.nc")
    a = xr.open_dataset(dados.caminho("bhc_pr_C2fixo.nc"), chunks={"tempo": 60}).ETR.sel(tempo=CAL)
    b = xr.open_dataset(dados.caminho("bhc_pr_C2cal.nc"), chunks={"tempo": 60}).ETR.sel(tempo=CAL)
    mensal = (a - b).where(soja).groupby("tempo.month").mean().mean(("lat", "lon")).compute()
    fig, axs = plt.subplots(1, 2, figsize=(10, 3.6), gridspec_kw={"width_ratios": [1.5, 1]})
    lim = float(np.ceil(limites(d.values) / 5) * 5)
    mapa(axs[0], d, d.values, DIV_R, "ΔDEF anual (C2cal − C2fixo), 1991–2020", "mm/ano", -lim, lim, extend="both")
    ax = axs[1]
    ax.bar(mensal.month, mensal.values, width=0.7, color=COR_CEN["C2"])
    ax.axhline(0, color=TEXTO2, lw=0.6)
    ax.set_xticks(range(1, 13), list("JFMAMJJASOND"))
    ax.set_ylabel("ΔDEF médio nas células com soja (mm/mês)")
    ax.set_title("Por mês, células com soja")
    ax.grid(axis="y", color=GRADE, lw=0.5)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.suptitle("Efeito do calendário de raízes da soja (1ª safra e 2ª safra de milho) no déficit, Paraná",
                 x=0.02, ha="left", fontsize=9)
    fig.tight_layout()
    salvar(fig, "pr_t2b_calendario")


def fig_p08():
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.4))
    for ax, suf, nome in zip(axs, ("zrmin", "zrmax"), ("mínimo", "máximo")):
        d = _def_anual("bhc_pr_C2.nc", f"bhc_pr_C2_{suf}.nc")
        mapa(ax, d, d.values, DIV_R, f"ΔDEF anual, z_raiz {nome} − típico (C2)", "mm/ano", -40, 40, extend="both")
    fig.suptitle("Sensibilidade do déficit à profundidade das raízes (P-08), Paraná, 1991–2020",
                 x=0.02, ha="left", fontsize=9)
    fig.tight_layout()
    salvar(fig, "pr_p08_zraiz")


def fig_sensibilidade():
    """ΔDEF médio e p5–p95 no PR para cada decisão de modelagem, na mesma escala."""
    res = abrir("t7_resumo_pr.nc")
    casos = [("C2 − C1 (CAD do solo × 100 mm)", (res.DEF_C2 - res.DEF_C1).values),
             ("C3 − C2 (solo até a rocha)", (res.DEF_C3 - res.DEF_C2).values),
             ("z_raiz mínimo − típico", _def_anual("bhc_pr_C2.nc", "bhc_pr_C2_zrmin.nc").values),
             ("z_raiz máximo − típico", _def_anual("bhc_pr_C2.nc", "bhc_pr_C2_zrmax.nc").values),
             ("Calendário da soja (C2cal − C2fixo)", _def_anual("bhc_pr_C2fixo.nc", "bhc_pr_C2cal.nc").values)]
    fig, ax = plt.subplots(figsize=(6.5, 2.8))
    for i, (nome, v) in enumerate(casos):
        v = v[np.isfinite(v)]
        p5, p95, m = np.percentile(v, 5), np.percentile(v, 95), v.mean()
        ax.plot([p5, p95], [i, i], color="#84b9f3", lw=2, solid_capstyle="round")
        ax.plot(m, i, "o", color="#1757ac", ms=5)
        ax.text(max(p95, m) + 2, i, f"{m:+.0f}", va="center", fontsize=6.5, color=TEXTO)
    ax.axvline(0, color=TEXTO2, lw=0.6)
    ax.set_yticks(range(len(casos)), [c[0] for c in casos])
    ax.invert_yaxis()
    ax.set_xlabel("ΔDEF anual médio, 1991–2020 (mm/ano); ponto = média no PR, barra = p5–p95 dos pixels")
    ax.grid(axis="x", color=GRADE, lw=0.5)
    ax.set_axisbelow(True)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.set_title("Quanto cada decisão de modelagem muda o déficit hídrico, Paraná")
    salvar(fig, "pr_sensibilidade")


def fig_validacao():
    p05 = pd.read_csv(PROC / "p05_cad_ana_pr.csv").dropna(subset=["cad_0_100_cc10_mean", "cad_ana_mm_m"])
    a02 = pd.read_csv(PROC / "a02_terraclimate_pontos.csv")
    fig, axs = plt.subplots(1, 3, figsize=(11, 3.5))
    ax = axs[0]
    s = 4 + 60 * np.sqrt(p05.area_km2 / p05.area_km2.max())
    ax.scatter(p05.cad_ana_mm_m, p05.cad_0_100_cc10_mean, s=s, color=COR_CEN["C1"], alpha=0.6, edgecolors="white",
               linewidths=0.5)
    ax.plot([20, 200], [20, 200], color=TEXTO2, lw=0.6, ls="--")
    ax.set_xlabel("CAD ANA/UFPR (mm/m)")
    ax.set_ylabel("CAD nossa, 0–100 cm, CC −10 kPa (mm/m)")
    ax.set_title("CAD por unidade de mapeamento (P-05); área = tamanho")
    for ax, (nos, tc, nome) in zip(axs[1:], (("ETR", "AET_tc", "ETR"), ("DEF", "DEF_tc", "DEF"))):
        ax.scatter(a02[tc], a02[nos], s=20, color=COR_CEN["C1"], edgecolors="white", linewidths=0.5, zorder=3)
        for _, r in a02.iterrows():
            ax.annotate(r.ponto, (r[tc], r[nos]), xytext=(3, 2), textcoords="offset points", fontsize=5.5,
                        color=TEXTO2)
        lo = min(a02[tc].min(), a02[nos].min()) * 0.9
        hi = max(a02[tc].max(), a02[nos].max()) * 1.05
        ax.plot([lo, hi], [lo, hi], color=TEXTO2, lw=0.6, ls="--")
        ax.set_xlabel(f"{nome} TerraClimate (mm/ano)")
        ax.set_ylabel(f"{nome} BR-DWGD + C2 (mm/ano)")
        ax.set_title(f"{nome} médio 1991–2020, 8 pontos do PR (A-02)")
    for ax in axs:
        ax.grid(color=GRADE, lw=0.5)
        ax.set_axisbelow(True)
        for s_ in ("top", "right"):
            ax.spines[s_].set_visible(False)
    fig.suptitle("Conferências externas: CAD contra ANA/UFPR e balanço contra TerraClimate; linha tracejada = 1:1",
                 x=0.02, ha="left", fontsize=9)
    fig.tight_layout()
    salvar(fig, "pr_validacao")


# ---------------------------------------------------------------- Sul
def fig_sul():
    res = {u: abrir(f"t7_resumo_{u}.nc") for u in UFS}
    cad = {u: abrir(f"cad_{u}_1km.nc") for u in UFS}
    paineis = (("CAD C2", "mm", AZUL, dict(vmin=60, vmax=160), lambda u: cad[u].C2.values, "both"),
               ("DEF anual 1991–2020 (C2)", "mm/ano", LARANJA, dict(vmin=0, vmax=300), lambda u: res[u].DEF_C2.values,
                "max"),
               ("Eventos SSMI < −1 por ano (C2), 1961–2025", "eventos/ano", LARANJA, dict(vmin=0.4, vmax=1.8),
                lambda u: res[u].SSMI_C2_frequencia_ano.values, "both"),
               ("Propagação SPEI → SSMI, escala k (C3)", "meses",
                ListedColormap(PROP_CORES), dict(norm=BoundaryNorm(PROP_LIM, 7)),
                lambda u: res[u].propagacao_k_C3.values, "neither"))
    fig, axs = plt.subplots(2, 2, figsize=(9, 9))
    for ax, (tit, rot, cmap, kw, f, ext) in zip(axs.flat, paineis):
        for u in UFS:
            arr, dentro = preencher(res[u], f(u))
            cm = cmap.copy()
            cm.set_bad((0, 0, 0, 0))
            im = ax.imshow(norte_para_cima(res[u], arr), cmap=cm, extent=extensao(res[u]), interpolation="nearest",
                           **kw)
            contorno(ax, res[u], dentro)
        ax.set_xlim(-58.0, -47.8)
        ax.set_ylim(-34.0, -22.4)
        ax.set_aspect(1 / np.cos(np.deg2rad(-28)))
        ax.set_title(tit)
        for s in ax.spines.values():
            s.set_visible(False)
        cb = plt.colorbar(im, ax=ax, shrink=0.75, extend=ext, pad=0.02,
                          ticks=[1, 2, 3, 4, 5.5, 8, 11] if "norm" in kw else None)
        if "norm" in kw:
            cb.set_ticklabels(["1", "2", "3", "4", "5–6", "7–9", "10–12"])
        cb.set_label(rot, fontsize=6.5)
        cb.outline.set_visible(False)
    fig.suptitle("Região Sul (PR, SC, RS), grade 0,01°", x=0.02, ha="left", fontsize=9)
    fig.tight_layout()
    salvar(fig, "sul_mosaico")


def fig_ciclo():
    """Ciclo mensal médio 1991-2020 (C2): P, ETo, ETR; área entre ETo e ETR = DEF."""
    fig, axs = plt.subplots(1, 3, figsize=(11, 3.2), sharey=True)
    for ax, u in zip(axs, UFS):
        res = abrir(f"t7_resumo_{u}.nc")
        ok = np.isfinite(res.DEF_C2.values)
        cl = clima_medio(u, ok, res)
        etr = media_espacial(f"bhc_{u}_C2.nc", "ETR")
        exc = media_espacial(f"bhc_{u}_C2.nc", "EXC")
        m = {k: v.groupby("tempo.month").mean().values for k, v in
             {"P": cl["P"], "ETo": cl["ETo"], "ETR": etr, "EXC": exc}.items()}
        x = np.arange(1, 13)
        ax.fill_between(x, m["ETR"], m["ETo"], color="#f9b48c", alpha=0.6, lw=0, label="DEF = ETo − ETR")
        ax.plot(x, m["P"], color="#1757ac", lw=2, label="P")
        ax.plot(x, m["ETo"], color="#c4521a", lw=2, label="ETo")
        ax.plot(x, m["ETR"], color="#00b894", lw=2, label="ETR")
        ax.plot(x, m["EXC"], color="#84b9f3", lw=1.2, ls="--", label="EXC")
        ax.set_xticks(x, list("JFMAMJJASOND"))
        ax.set_title(NOME_UF[u])
        ax.grid(axis="y", color=GRADE, lw=0.5)
        ax.set_axisbelow(True)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    axs[0].set_ylabel("mm/mês (média da UF)")
    axs[-1].legend(frameon=False, fontsize=6.5, loc="upper left", bbox_to_anchor=(1.0, 1.0))
    fig.suptitle("Balanço hídrico mensal médio 1991–2020, cenário C2", x=0.02, ha="left", fontsize=9)
    fig.tight_layout()
    salvar(fig, "sul_ciclo_mensal")


def fig_area_seca():
    """Fração da área de cada UF com SSMI < −1, 1961-2025, média móvel de 3 meses: C2 (área) e C3 (linha).

    C1 fica fora do gráfico: a série dele quase coincide com a do C2 (ver pr/sc/rs_dif_C2_C1).
    """
    fig, axs = plt.subplots(3, 1, figsize=(10, 6.4), sharex=True, sharey=True)
    for ax, u in zip(axs, UFS):
        serie = {}
        for c in ("C2", "C3"):
            ds = xr.open_dataset(dados.caminho(f"ssmi_{u}_{c}.nc"), chunks={"tempo": 60})
            frac = ((ds.SSMI < -1).sum(("lat", "lon")) / ds.SSMI.notnull().sum(("lat", "lon"))).compute()
            serie[c] = 100 * frac.rolling(tempo=3, center=True, min_periods=1).mean()
        t = serie["C2"].tempo.values
        ax.fill_between(t, 0, serie["C2"].values, color="#f9b48c", lw=0, label=ROTULO_CEN["C2"])
        ax.plot(t, serie["C3"].values, color="#007a62", lw=0.9, label=ROTULO_CEN["C3"])
        ax.set_title(NOME_UF[u])
        ax.set_ylabel("% da área")
        ax.set_ylim(0, 100)
        ax.grid(axis="y", color=GRADE, lw=0.5)
        ax.set_axisbelow(True)
        for s_ in ("top", "right"):
            ax.spines[s_].set_visible(False)
    axs[0].legend(frameon=False, ncol=2, fontsize=6.5, loc="upper left")
    fig.suptitle("Área com seca no solo (SSMI < −1), 1961–2025, média móvel de 3 meses. C1 quase coincide com C2",
                 x=0.02, ha="left", fontsize=9)
    fig.tight_layout()
    salvar(fig, "sul_area_seca")


POR_UF = {"entradas": fig_entradas, "climatologia": fig_climatologia, "seca": fig_seca, "c2c1": fig_c2c1,
          "c3c2": fig_c3c2, "propagacao": fig_propagacao}
OUTRAS = {"t2b": fig_t2b, "p08": fig_p08, "sensibilidade": fig_sensibilidade, "validacao": fig_validacao,
          "sul": fig_sul, "ciclo": fig_ciclo, "area_seca": fig_area_seca}

if __name__ == "__main__":
    SAIDA.mkdir(parents=True, exist_ok=True)
    pedidos = sys.argv[1:] or list(POR_UF) + list(OUTRAS)
    for p in pedidos:
        if p in POR_UF:
            for u in ([UF] if "UF" in os.environ else UFS):
                POR_UF[p](u)
        else:
            OUTRAS[p]()
