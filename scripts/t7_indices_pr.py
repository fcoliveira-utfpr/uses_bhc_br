"""T7 (plan.md §4.3): índices padronizados, eventos e tampão edáfico no Paraná.

- SPI-k e SPEI-k (k = 1..12) na grade do clima (0,1°), calibração 1991-2020.
- SSMI de ARM/CAD por cenário (C1, C2, C3) na grade de 0,01°, calibração 1991-2020.
- Eventos (teoria de corridas, SSMI < −1 e SPEI-3 < −1), 1961-2025: frequência,
  duração, severidade, intensidade.
- DEF e EXC médios anuais 1991-2020 por cenário (DEF = ETo − ETR).
- Tempo de propagação seca meteorológica → solo: escala k do SPEI-k com maior
  correlação de Pearson com o SSMI (1..12 meses), e essa correlação.

Saídas: data/processed/indices_clima_pr.nc, ssmi_pr_C*.nc, t7_resumo_pr.nc
"""
import time
from pathlib import Path

import numpy as np
import xarray as xr

from bhc_solo import dados, indices

RAIZ = Path(__file__).resolve().parents[1]
CENARIOS = ("C1", "C2", "C3")
ESCALAS = range(1, 13)
t0 = time.time()

clima = xr.open_dataset(dados.caminho("clima_pr_mensal_brdwgd.nc"))
cad = xr.open_dataset(dados.caminho("cad_pr_1km.nc"))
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
ind.to_netcdf(RAIZ / "data" / "processed" / "indices_clima_pr.nc",
              encoding={v: {"zlib": True, "complevel": 4} for v in ind.data_vars})
log("SPI/SPEI prontos")

# Clima levado à grade de 0,01° pelo vizinho mais próximo, via índices (reindexar
# os 12 SPEI na grade fina inteira ocuparia ~11 GB).
lat_c, lon_c = clima.lat.values, clima.lon.values
iy = np.abs(cad.lat.values[:, None] - lat_c[None, :]).argmin(1)
ix = np.abs(cad.lon.values[:, None] - lon_c[None, :]).argmin(1)
perto = ((np.abs(cad.lat.values - lat_c[iy]) <= 0.06)[:, None] & (np.abs(cad.lon.values - lon_c[ix]) <= 0.06)[None, :])
valido = np.isfinite(cad.C2.values) & perto & okc[iy][:, ix]
jj, ii = np.nonzero(valido)
cy, cx = iy[jj], ix[ii]  # célula do clima de cada pixel fino
N = jj.size
forma = valido.shape
log(f"{N} pixels na grade de 0,01°")


def no_pixel(da):
    """Série (T, N) de uma variável da grade do clima nos pixels finos."""
    return da.values[:, cy, cx].astype("float32")


def mapa(v):
    g = np.full(forma, np.nan, "float32")
    g[jj, ii] = v
    return (("lat", "lon"), g)


res = xr.Dataset(coords={"lat": cad.lat, "lon": cad.lon},
                 attrs={"calibracao": "1991-2020", "eventos": "1961-2025, limiar −1, duração ≥ 1 mês"})

# eventos de seca meteorológica (SPEI-3) na grade fina, para comparar com o solo
s3 = no_pixel(ind["SPEI3"])
for c, v in indices.resumo_eventos(s3, -1.0).items():
    res[f"SPEI3_{c}"] = mapa(v)
del s3


def correlacao(a, b, bloco=20000):
    """Pearson coluna a coluna, ignorando pares com NaN (em blocos de colunas: 8 GB de RAM)."""
    out = np.empty(a.shape[1])
    for c0 in range(0, a.shape[1], bloco):
        s = slice(c0, c0 + bloco)
        out[s] = _correlacao(a[:, s].astype(float), b[:, s].astype(float))
    return out


def _correlacao(a, b):
    m = np.isfinite(a) & np.isfinite(b)
    n = m.sum(0)
    a = np.where(m, a, 0.0)
    b = np.where(m, b, 0.0)
    ma, mb = a.sum(0) / n, b.sum(0) / n
    cov = (a * b).sum(0) / n - ma * mb
    va = (a * a).sum(0) / n - ma ** 2
    vb = (b * b).sum(0) / n - mb ** 2
    return cov / np.sqrt(va * vb)


eto = no_pixel(clima.ETo)
PJ, PI = xr.DataArray(jj, dims="p"), xr.DataArray(ii, dims="p")


def ler(b, v):
    """Variável do BHC nos pixels válidos, (T, N) float32, sem carregar a grade toda."""
    return b[v].isel(lat=PJ, lon=PI).values.astype("float32")


for c in CENARIOS:
    b = xr.open_dataset(dados.caminho(f"bhc_pr_{c}.nc"))
    i0, i1 = CAL
    etr = ler(b, "ETR")
    res[f"DEF_{c}"] = mapa((eto[i0:i1] - etr[i0:i1]).sum(0, dtype=float) / 30.0)
    res[f"ETR_{c}"] = mapa(etr[i0:i1].sum(0, dtype=float) / 30.0)
    del etr
    exc = ler(b, "EXC")
    res[f"EXC_{c}"] = mapa(exc[i0:i1].sum(0, dtype=float) / 30.0)
    del exc
    arm = ler(b, "ARM")
    capac = cad[c].values[jj, ii].astype("float32")
    with np.errstate(invalid="ignore", divide="ignore"):
        rel = np.where(capac > 0, arm / capac, np.float32(np.nan)).astype("float32")
    del arm
    sm = indices.ssmi(rel, mes0, CAL).astype("float32")
    del rel
    log(f"{c}: SSMI pronto")

    g = np.full((len(tempo),) + forma, -32768, "int16")
    g[:, jj, ii] = np.where(np.isfinite(sm), np.round(sm * 1000), -32768).astype("int16")
    xs = xr.Dataset({"SSMI": (("tempo", "lat", "lon"), g)}, coords={"tempo": tempo, "lat": cad.lat, "lon": cad.lon},
                    attrs={"cenario": c, "variavel": "SSMI de ARM/CAD (Gringorten), calibração 1991-2020"})
    xs.SSMI.attrs["scale_factor"] = 0.001
    xs.to_netcdf(RAIZ / "data" / "processed" / f"ssmi_pr_{c}.nc",
                 encoding={"SSMI": {"zlib": True, "complevel": 4, "chunksizes": (60, 100, 100), "_FillValue": -32768}})

    for chave, v in indices.resumo_eventos(sm, -1.0).items():
        res[f"SSMI_{c}_{chave}"] = mapa(v)

    melhor_r = np.full(N, -np.inf)
    melhor_k = np.zeros(N)
    for k in ESCALAS:
        r = correlacao(no_pixel(ind[f"SPEI{k}"]), sm)
        m = r > melhor_r
        melhor_r[m], melhor_k[m] = r[m], k
    sem = ~np.isfinite(melhor_r)  # sem correlação válida (ex. SSMI todo NaN)
    melhor_r[sem], melhor_k[sem] = np.nan, np.nan
    res[f"propagacao_k_{c}"] = mapa(melhor_k)
    res[f"propagacao_r_{c}"] = mapa(melhor_r)
    log(f"{c}: eventos, DEF/EXC e propagação prontos")
    del sm, g, xs

for v in ("DEF", "EXC", "ETR"):
    res[f"d{v}_C2_C1"] = res[f"{v}_C2"] - res[f"{v}_C1"]
res["dfreq_C2_C1"] = res["SSMI_C2_frequencia_ano"] - res["SSMI_C1_frequencia_ano"]
res["ddur_C2_C1"] = res["SSMI_C2_duracao_media"] - res["SSMI_C1_duracao_media"]
arq = RAIZ / "data" / "processed" / "t7_resumo_pr.nc"
res.to_netcdf(arq, encoding={v: {"zlib": True, "complevel": 4} for v in res.data_vars})
log(f"{arq.name} salvo")

# resumo para o terminal (média no PR)
for v in ("DEF", "EXC"):
    print(v, " ".join(f"{c} {float(res[f'{v}_{c}'].mean()):.0f}" for c in CENARIOS), "mm/ano")
for chave in ("frequencia_ano", "duracao_media", "severidade_media"):
    print(f"SSMI {chave}:", " ".join(f"{c} {float(res[f'SSMI_{c}_{chave}'].mean()):.2f}" for c in CENARIOS),
          f"| SPEI3 {float(res[f'SPEI3_{chave}'].mean()):.2f}")
print("propagação k (mediana):", " ".join(f"{c} {float(res[f'propagacao_k_{c}'].median()):.0f}" for c in CENARIOS),
      "| r médio:", " ".join(f"{c} {float(res[f'propagacao_r_{c}'].mean()):.2f}" for c in CENARIOS))
