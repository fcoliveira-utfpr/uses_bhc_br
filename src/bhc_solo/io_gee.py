"""Extração de dados do Google Earth Engine (plan.md §3; assets em data/catalog.yaml).

Requer `earthengine-api` autenticado. Projeto Cloud padrão: mapbiomas-brazil.

Clima (BR-DWGD, Xavier et al., 2022), duas fontes no GEE:
- "autor" (padrão): projects/ee-alexandrexavier/assets/BR-DWGD/BRDWGDaaaammdd,
  uma imagem por dia com as bandas pr, ET, Tmax, Tmin, RH, Rs, u2, 1961-01-01 a
  2025-12-31. Escala e offset vêm nas propriedades da imagem
  (BAND_<b>_MULT, BAND_<b>_ADD) e são lidos dela.
- "satio": projects/sat-io/open-datasets/BR-DWGD/<VAR> (v3.2.2; P até 2022-12,
  ETo até 2020-07). Escala/offset da tabela do catálogo sat-io, que dá offset 0
  para ET, RH, Rs e u2 — o autor declara -1 passo de quantização (ET: -0,0512 mm/dia).
"""

import calendar

import numpy as np

try:
    import ee
except ImportError:  # pragma: no cover
    ee = None

PROJETO_GEE = "mapbiomas-brazil"
BR_DWGD_AUTOR = "projects/ee-alexandrexavier/assets/BR-DWGD/BRDWGD"
BR_DWGD_SATIO = "projects/sat-io/open-datasets/BR-DWGD/"
LIMITES_ADM1 = "WM/geoLab/geoBoundaries/600/ADM1"

# nome no projeto -> (banda no autor, coleção sat-io)
VARIAVEIS = {"P": ("pr", "PR"), "ETo": ("ET", "ET"), "Tmax": ("Tmax", "TMAX"), "Tmin": ("Tmin", "TMIN"),
             "RH": ("RH", "RH"), "Rs": ("Rs", "RS"), "u2": ("u2", "U2")}

# Tabela do catálogo sat-io (https://gee-community-catalog.org/projects/br_dwgd/): real = guardado*escala + offset.
ESCALA_SATIO = {
    "PR": (0.006866665, 225.0), "ET": (0.051181102, 0.0), "TMAX": (0.001068148, 15.0),
    "TMIN": (0.001068148, 15.0), "RH": (0.393700787, 0.0), "RS": (0.157086614, 0.0), "U2": (0.059055118, 0.0),
}
NAO_NEGATIVAS = ("P", "ETo")

__all__ = ["inicializar", "limite", "grade_br_dwgd", "clima_mensal", "amostrar_grade", "VARIAVEIS", "UFS"]

# sigla -> (shapeName no geoBoundaries ADM1, caixa da grade de 0,01°: x0, y0 (topo), x1, y1 (base))
UFS = {
    "PR": ("Parana", (-54.70, -22.50, -48.00, -26.75)),
    "SC": ("Santa Catarina", (-53.85, -26.00, -48.35, -29.45)),
    "RS": ("Rio Grande do Sul", (-57.65, -27.05, -49.70, -33.80)),
}


def inicializar(projeto=PROJETO_GEE):
    if ee is None:
        raise ImportError("Instale earthengine-api.")
    ee.Initialize(project=projeto)


def limite(uf=None):
    """Geometria do Brasil (uf=None) ou de uma UF (nome sem acento, ex. 'Parana'), geoBoundaries ADM1."""
    fc = ee.FeatureCollection(LIMITES_ADM1).filter(ee.Filter.eq("shapeGroup", "BRA"))
    if uf is not None:
        fc = fc.filter(ee.Filter.eq("shapeName", uf))
    return fc.geometry()


def _imagem_referencia(fonte):
    if fonte == "autor":
        return ee.Image(BR_DWGD_AUTOR + "19610101")
    return ee.ImageCollection(BR_DWGD_SATIO + "PR").first()


def grade_br_dwgd(geometria, fonte="autor"):
    """Grade nativa do BR-DWGD (0,1°) recortada ao retângulo envolvente da geometria."""
    proj = _imagem_referencia(fonte).projection().getInfo()
    dx, _, x0, _, dy, y0 = proj["transform"]
    coords = np.array(geometria.bounds(1).coordinates().getInfo()[0])
    (xmin, ymin), (xmax, ymax) = coords.min(0), coords.max(0)
    i0 = int(np.floor((xmin - x0) / dx))
    i1 = int(np.ceil((xmax - x0) / dx))
    j0 = int(np.floor((ymax - y0) / dy))  # dy < 0
    j1 = int(np.ceil((ymin - y0) / dy))
    transf = [dx, 0.0, x0 + i0 * dx, 0.0, dy, y0 + j0 * dy]
    nx, ny = i1 - i0, j1 - j0
    lon = transf[2] + dx * (np.arange(nx) + 0.5)
    lat = transf[5] + dy * (np.arange(ny) + 0.5)
    return {"crs": proj["crs"], "transform": transf, "nx": nx, "ny": ny, "lon": lon, "lat": lat}


def _meses(inicio, fim):
    (a, m), saida = inicio, []
    while (a, m) <= tuple(fim):
        saida.append((a, m))
        a, m = (a + 1, 1) if m == 12 else (a, m + 1)
    return saida


def _diarias_autor(var, ano, mes):
    banda = VARIAVEIS[var][0]
    dias = calendar.monthrange(ano, mes)[1]

    def escalar(img):
        img = ee.Image(img)
        mult = ee.Number(img.get(f"BAND_{banda}_MULT"))
        add = ee.Number(img.get(f"BAND_{banda}_ADD"))
        return img.select(banda).toFloat().multiply(mult).add(add)

    ids = [f"{BR_DWGD_AUTOR}{ano:04d}{mes:02d}{d:02d}" for d in range(1, dias + 1)]
    return ee.ImageCollection([escalar(ee.Image(i)) for i in ids]), dias


def _diarias_satio(var, ano, mes):
    col = VARIAVEIS[var][1]
    escala, offset = ESCALA_SATIO[col]
    ini = ee.Date.fromYMD(ano, mes, 1)
    ic = (ee.ImageCollection(BR_DWGD_SATIO + col).filterDate(ini, ini.advance(1, "month")).select("b1")
          .map(lambda i: i.toFloat().multiply(escala).add(offset)))
    return ic, calendar.monthrange(ano, mes)[1]


def _mensal(var, ano, mes, fonte, agregacao):
    ic, dias = (_diarias_autor if fonte == "autor" else _diarias_satio)(var, ano, mes)
    if var in NAO_NEGATIVAS:
        # Código mínimo vira ~-0,007 mm (P) ou ~0 (ETo): ruído de quantização.
        ic = ic.map(lambda i: ee.Image(i).max(0))
    red = ic.sum() if agregacao == "soma" else ic.mean()
    return red.updateMask(ic.count().eq(dias)).rename(f"{var}_{ano:04d}_{mes:02d}")


def clima_mensal(geometria, inicio, fim, variaveis=("P", "ETo"), fonte="autor",
                 meses_por_pedido=60, mascarar=True):
    """Variáveis mensais do BR-DWGD na grade nativa (0,1°), como xarray.Dataset.

    P e ETo: soma mensal (mm/mês); demais: média mensal. Pixel com algum dia
    faltando no mês fica NaN.

    Parâmetros
    ----------
    geometria : ee.Geometry
    inicio, fim : tuple (ano, mês), inclusive. Fonte "autor": 1961-01 a 2025-12.
    variaveis : nomes de VARIAVEIS ('P', 'ETo', 'Tmax', 'Tmin', 'RH', 'Rs', 'u2').
    fonte : 'autor' (padrão) ou 'satio'.
    meses_por_pedido : meses por chamada a computePixels.
    mascarar : se True, NaN fora da geometria.
    """
    import pandas as pd
    import xarray as xr

    if fonte not in ("autor", "satio"):
        raise ValueError("fonte deve ser 'autor' ou 'satio'.")
    grade = grade_br_dwgd(geometria, fonte)
    meses = _meses(inicio, fim)
    dados = {v: np.full((len(meses), grade["ny"], grade["nx"]), np.nan, dtype=np.float32) for v in variaveis}
    for k in range(0, len(meses), meses_por_pedido):
        bloco = meses[k:k + meses_por_pedido]
        for v in variaveis:
            agreg = "soma" if v in ("P", "ETo") else "media"
            img = ee.Image.cat([_mensal(v, a, m, fonte, agreg) for a, m in bloco])
            if mascarar:
                img = img.clip(geometria)
            arr = ee.data.computePixels({
                "expression": img.toFloat(),
                "fileFormat": "NUMPY_NDARRAY",
                "grid": {
                    "dimensions": {"width": grade["nx"], "height": grade["ny"]},
                    "affineTransform": dict(zip(
                        ["scaleX", "shearX", "translateX", "shearY", "scaleY", "translateY"],
                        grade["transform"])),
                    "crsCode": grade["crs"],
                },
            })
            for i, (a, m) in enumerate(bloco):
                camada = np.asarray(arr[f"{v}_{a:04d}_{m:02d}"], dtype=np.float32)
                camada[~np.isfinite(camada)] = np.nan  # pixels mascarados chegam como -inf
                dados[v][k + i] = camada
    tempo = pd.to_datetime([f"{a:04d}-{m:02d}-01" for a, m in meses])
    unidades = {"P": "mm/mes", "ETo": "mm/mes", "Tmax": "degC", "Tmin": "degC", "RH": "%", "Rs": "MJ m-2 dia-1",
                "u2": "m/s"}
    return xr.Dataset(
        {v: (("tempo", "lat", "lon"), dados[v], {"units": unidades[v]}) for v in variaveis},
        coords={"tempo": tempo, "lat": grade["lat"], "lon": grade["lon"]},
        attrs={"fonte": f"BR-DWGD (Xavier et al., 2022) via GEE, fonte '{fonte}'", "crs": grade["crs"]},
    )


def amostrar_grade(img, bandas, x0, y0, x1, y1, passo, bloco=30, paralelo=8, log=print):
    """Lê `img` numa grade regular EPSG:4326 (origem x0, y0 no canto superior esquerdo)
    em blocos paralelos via computePixels. Devolve {banda: array (ny, nx)}.

    Pixels mascarados vêm como 0 no computePixels: exporte a máscara como banda.
    """
    import time
    from concurrent.futures import ThreadPoolExecutor, as_completed

    nx, ny = round((x1 - x0) / passo), round((y0 - y1) / passo)
    saida = {b: np.full((ny, nx), np.nan, "float32") for b in bandas}
    t = time.time()

    def um(j0, i0):
        w, h = min(bloco, nx - i0), min(bloco, ny - j0)
        tr = [passo, 0, x0 + i0 * passo, 0, -passo, y0 - j0 * passo]
        grade = {"dimensions": {"width": w, "height": h},
                 "affineTransform": dict(zip(["scaleX", "shearX", "translateX", "shearY", "scaleY", "translateY"], tr)),
                 "crsCode": "EPSG:4326"}
        expr = img.select(list(bandas)).reproject("EPSG:4326", tr)
        for tentativa in range(4):
            try:
                return j0, i0, h, w, ee.data.computePixels({"expression": expr, "fileFormat": "NUMPY_NDARRAY", "grid": grade})
            except ee.EEException as e:
                if tentativa == 3:
                    raise
                log(f"bloco {j0},{i0}: {e}; nova tentativa")
                time.sleep(5 * (tentativa + 1))

    blocos = [(j0, i0) for j0 in range(0, ny, bloco) for i0 in range(0, nx, bloco)]
    with ThreadPoolExecutor(max_workers=paralelo) as ex:
        for n, fut in enumerate(as_completed([ex.submit(um, *b) for b in blocos]), 1):
            j0, i0, h, w, arr = fut.result()
            for b in bandas:
                saida[b][j0:j0 + h, i0:i0 + w] = arr[b]
            if n % 50 == 0 or n == len(blocos):
                log(f"{n}/{len(blocos)} blocos ({time.time() - t:.0f} s)")
    return saida
