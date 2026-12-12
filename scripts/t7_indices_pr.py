"""T7 (plan.md §4.3): índices padronizados, eventos e tampão edáfico no Paraná.

- SPI-k e SPEI-k (k = 1..12) na grade do clima (0,1°), calibração 1991-2020.
- SSMI de ARM/CAD por cenário (C1, C2, C3) na grade de 0,01°, calibração 1991-2020.
- Eventos (teoria de corridas, SSMI < −1 e SPEI-3 < −1), 1961-2025: frequência,
  duração, severidade, intensidade.
- DEF e EXC médios anuais 1991-2020 por cenário (DEF = ETo − ETR).
- Tempo de propagação seca meteorológica → solo: escala k do SPEI-k com maior
  correlação de Pearson com o SSMI (1..12 meses), e essa correlação.

Saídas: data/processed/indices_clima_pr.nc, ssmi_pr_C*.nc, t7_resumo_pr.nc

Uso: python t7_indices_pr.py [cenário ...]   (padrão C1 C2 C3). "C2@ottoni" usa bhc_<uf>_C2_ottoni.nc e
a CAD de cad_<uf>_1km_ottoni.nc; com variantes, o resumo vai para t7_resumo_<uf>_<variantes>.nc.
"""
import os
import sys
import time
from pathlib import Path

import numpy as np
import xarray as xr

from bhc_solo import dados, indices
from bhc_solo.grade import Bilinear

UF = os.environ.get("UF", "PR").lower()  # sigla da UF (io_gee.UFS)

RAIZ = Path(__file__).resolve().parents[1]
CENARIOS = tuple(sys.argv[1:]) or ("C1", "C2", "C3")
NOME = {c: c.replace("@", "_") for c in CENARIOS}  # C2@ottoni -> C2_ottoni (arquivos e variáveis)


def cad_de(c):
    base, _, var = c.partition("@")
    fonte = cad if not var else xr.open_dataset(dados.caminho(f"cad_{UF}_1km_{var}.nc"))
    return fonte[base]
ESCALAS = range(1, 13)
t0 = time.time()

clima = xr.open_dataset(dados.caminho(f"clima_{UF}_mensal_brdwgd.nc"))
cad = xr.open_dataset(dados.caminho(f"cad_{UF}_1km.nc"))
tempo = clima.tempo.values
CAL = (int(np.argmax(tempo >= np.datetime64("1991-01-01"))), int(np.argmax(tempo >= np.datetime64("2021-01-01"))))
mes0 = int(clima.tempo.dt.month[0])
anos_cal = slice("1991", "2020")


def log(msg):
    print(f"[{time.time() - t0:5.0f} s] {msg}", flush=True)


# 1. SPI e SPEI na grade do clima
okc = np.isfinite(clima.P.isel(tempo=0).values)
cj, ci = np.nonzero(okc)
P = clima.P.values[:, cj, ci].astype(float)
E = clima.ETo.values[:, cj, ci].astype(float)
ind = xr.Dataset(coords={"tempo": tempo, "lat": clima.lat, "lon": clima.lon})
for k in ESCALAS:
    for nome, arr in (("SPI", indices.spi(P, k, mes0, CAL)), ("SPEI", indices.spei(P, E, k, mes0, CAL))):
        g = np.full((len(tempo),) + okc.shape, np.nan, "float32")
        g[:, cj, ci] = arr
        ind[f"{nome}{k}"] = (("tempo", "lat", "lon"), g)
ind.attrs = {"calibracao": "1991-2020", "fonte": "BR-DWGD; bhc_solo.indices"}
ind.to_netcdf(RAIZ / "data" / "processed" / f"indices_clima_{UF}.nc",
              encoding={v: {"zlib": True, "complevel": 4} for v in ind.data_vars})
log("SPI/SPEI prontos")

# Clima e SPEI levados à grade de 0,01° por interpolação bilinear (bhc_solo.grade), os mesmos
# pesos e pixels do T6. O SPEI é calculado a 0,1° e interpolado (ajustar as distribuições
# em cada pixel fino custaria 100× mais e o campo padronizado já é suave).
jj, ii = np.nonzero(np.isfinite(cad.C2.values))
interp = Bilinear(clima.lat.values, clima.lon.values, okc, cad.lat.values[jj], cad.lon.values[ii])
jj, ii, interp = jj[interp.ok], ii[interp.ok], interp.subconjunto(interp.ok)
N = jj.size
forma = cad.C2.shape
log(f"{N} pixels na grade de 0,01°")


def mapa(v):
    g = np.full(forma, np.nan, "float32")
    g[jj, ii] = v
    return (("lat", "lon"), g)


res = xr.Dataset(coords={"lat": cad.lat, "lon": cad.lon},
                 attrs={"calibracao": "1991-2020", "eventos": "1961-2025, limiar −1, duração ≥ 1 mês"})


def correlacao(a, b):
    """Pearson coluna a coluna, ignorando pares com NaN."""
    a, b = a.astype(float), b.astype(float)
    m = np.isfinite(a) & np.isfinite(b)
    n = m.sum(0)
    a = np.where(m, a, 0.0)
    b = np.where(m, b, 0.0)
    ma, mb = a.sum(0) / n, b.sum(0) / n
    cov = (a * b).sum(0) / n - ma * mb
    va = (a * a).sum(0) / n - ma ** 2
    vb = (b * b).sum(0) / n - mb ** 2
    return cov / np.sqrt(va * vb)


# Tudo o que é por pixel roda em faixas de LINHAS linhas da grade fina: o pico de RAM
# não depende do tamanho da UF (o RS inteiro de uma vez passava dos 8 GB). Os pixels
# de np.nonzero estão em ordem de linha, então cada faixa é um trecho contíguo de jj.
LINHAS = 100
faixas = []
for r0 in range(0, forma[0], LINHAS):
    p0, p1 = np.searchsorted(jj, r0), np.searchsorted(jj, r0 + LINHAS)
    if p1 > p0:
        faixas.append((r0, min(r0 + LINHAS, forma[0]), p0, p1))


def acumula(nome, sl, v):
    if nome not in acum:
        acum[nome] = np.full(N, np.nan, "float32")
    acum[nome][sl] = v


acum = {}
for r0, r1, p0, p1 in faixas:  # eventos de seca meteorológica (SPEI-3) na grade fina
    sl = slice(p0, p1)
    for chave, v in indices.resumo_eventos(interp(ind["SPEI3"].values, sl).astype(float), -1.0).items():
        acumula(f"SPEI3_{chave}", sl, v)
for nome, v in acum.items():
    res[nome] = mapa(v)

i0, i1 = CAL
for c in CENARIOS:
    b = xr.open_dataset(dados.caminho(f"bhc_{UF}_{NOME[c]}.nc"))
    capac_c = cad_de(c).values
    g = np.full((len(tempo),) + forma, -32768, "int16")
    acum = {}
    for r0, r1, p0, p1 in faixas:
        sl = slice(p0, p1)
        lj, li = jj[sl] - r0, ii[sl]

        def ler(v):
            return b[v].isel(lat=slice(r0, r1)).values[:, lj, li].astype("float32")

        eto = interp(clima.ETo.values, sl)
        etr = ler("ETR")
        acumula("DEF", sl, (eto[i0:i1] - etr[i0:i1]).sum(0, dtype=float) / 30.0)
        acumula("ETR", sl, etr[i0:i1].sum(0, dtype=float) / 30.0)
        acumula("EXC", sl, ler("EXC")[i0:i1].sum(0, dtype=float) / 30.0)
        del eto, etr
        capac = capac_c[jj[sl], ii[sl]].astype("float32")
        with np.errstate(invalid="ignore", divide="ignore"):
            rel = np.where(capac > 0, ler("ARM") / capac, np.float32(np.nan)).astype("float32")
        sm = indices.ssmi(rel, mes0, CAL)
        del rel
        g[:, jj[sl], ii[sl]] = np.where(np.isfinite(sm), np.round(sm * 1000), -32768).astype("int16")
        for chave, v in indices.resumo_eventos(sm, -1.0).items():
            acumula(f"SSMI_{chave}", sl, v)
        melhor_r = np.full(p1 - p0, -np.inf)
        melhor_k = np.zeros(p1 - p0)
        for k in ESCALAS:
            r = correlacao(interp(ind[f"SPEI{k}"].values, sl), sm)
            m = r > melhor_r
            melhor_r[m], melhor_k[m] = r[m], k
        sem = ~np.isfinite(melhor_r)  # sem correlação válida (ex. SSMI todo NaN)
        melhor_r[sem], melhor_k[sem] = np.nan, np.nan
        acumula("propagacao_k", sl, melhor_k)
        acumula("propagacao_r", sl, melhor_r)
        del sm
    for nome, v in acum.items():
        base, _, chave = nome.partition("_")
        cn = NOME[c]
        alvo = {"DEF": f"DEF_{cn}", "ETR": f"ETR_{cn}", "EXC": f"EXC_{cn}"}.get(nome) or \
            (f"SSMI_{cn}_{chave}" if base == "SSMI" else f"{nome}_{cn}")
        res[alvo] = mapa(v)
    log(f"{c}: SSMI, eventos, DEF/EXC e propagação prontos")

    xs = xr.Dataset({"SSMI": (("tempo", "lat", "lon"), g)}, coords={"tempo": tempo, "lat": cad.lat, "lon": cad.lon},
                    attrs={"cenario": c, "variavel": "SSMI de ARM/CAD (Gringorten), calibração 1991-2020"})
    xs.SSMI.attrs["scale_factor"] = 0.001
    xs.to_netcdf(RAIZ / "data" / "processed" / f"ssmi_{UF}_{NOME[c]}.nc",
                 encoding={"SSMI": {"zlib": True, "complevel": 4, "chunksizes": (60, 100, 100), "_FillValue": -32768}})
    del g, xs

if {"C1", "C2"} <= set(CENARIOS):
    for v in ("DEF", "EXC", "ETR"):
        res[f"d{v}_C2_C1"] = res[f"{v}_C2"] - res[f"{v}_C1"]
    res["dfreq_C2_C1"] = res["SSMI_C2_frequencia_ano"] - res["SSMI_C1_frequencia_ano"]
    res["ddur_C2_C1"] = res["SSMI_C2_duracao_media"] - res["SSMI_C1_duracao_media"]
variantes = [c.partition("@")[2] for c in CENARIOS if "@" in c]
arq = RAIZ / "data" / "processed" / (f"t7_resumo_{UF}_{'_'.join(variantes)}.nc" if variantes else f"t7_resumo_{UF}.nc")
res.to_netcdf(arq, encoding={v: {"zlib": True, "complevel": 4} for v in res.data_vars})
log(f"{arq.name} salvo")

# resumo para o terminal (média no PR)
for v in ("DEF", "EXC"):
    print(v, " ".join(f"{c} {float(res[f'{v}_{NOME[c]}'].mean()):.0f}" for c in CENARIOS), "mm/ano")
for chave in ("frequencia_ano", "duracao_media", "severidade_media"):
    print(f"SSMI {chave}:", " ".join(f"{c} {float(res[f'SSMI_{NOME[c]}_{chave}'].mean()):.2f}" for c in CENARIOS),
          f"| SPEI3 {float(res[f'SPEI3_{chave}'].mean()):.2f}")
print("propagação k (mediana):", " ".join(f"{c} {float(res[f'propagacao_k_{NOME[c]}'].median()):.0f}" for c in CENARIOS),
      "| r médio:", " ".join(f"{c} {float(res[f'propagacao_r_{NOME[c]}'].mean()):.2f}" for c in CENARIOS))
