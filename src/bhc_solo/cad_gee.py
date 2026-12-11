"""CAD do solo no Google Earth Engine a partir do MapBiomas Solo Col. 4.

Mesmas equações de `bhc_solo.ptf.ptf_huf2024` (conferidas por teste contra a
versão numpy). Assets em data/catalog.yaml.
"""

import ee

RAIZ_SOLO = "projects/mapbiomas-public/assets/brazil/soil/collection4/"
CAMADAS = ["000_010", "010_020", "020_030", "030_040", "040_050",
           "050_060", "060_070", "070_080", "080_090", "090_100"]

RAIZ_LULC = "projects/mapbiomas-public/assets/brazil/lulc/collection11/"

__all__ = ["CAMADAS", "granulometria", "ptf_huf2024", "cad_camadas", "cad_0_100",
           "cobertura", "z_raiz", "prof_efetiva", "cad_c2"]


def _fracao(nome, camada):
    ic = ee.ImageCollection(RAIZ_SOLO + f"mapbiomas_brazil_collection4_soil_psd_{nome}_fraction_v1")
    return ee.Image(ic.filter(ee.Filter.eq("system:index", f"{nome}_fraction_{camada}_v1")).first()).toFloat()


def granulometria(camada):
    """(areia, silte, argila) em %, normalizadas para 100; mascara soma 0 (sem dado)."""
    sa, si, cl = (_fracao(n, camada) for n in ("sand", "silt", "clay"))
    soma = sa.add(si).add(cl)
    f = ee.Image(100).divide(soma).updateMask(soma.gt(0))
    return sa.multiply(f), si.multiply(f), cl.multiply(f)


def ptf_huf2024(sa, si, cl, cc_kpa=10, densidade=None):
    """(θcc, θpmp) em cm³/cm³ — Huf dos Reis et al. (2024a,b); ver bhc_solo.ptf."""
    if cc_kpa == 33:
        cc = ee.Image(0.3250728).subtract(sa.multiply(0.002244)).add(cl.multiply(0.0018446))
    elif cc_kpa == 10:
        cc = ee.Image(0.379717).subtract(sa.multiply(0.002157)).add(cl.multiply(0.001553))
    else:
        raise ValueError("cc_kpa deve ser 33 ou 10.")
    if densidade is None:
        densidade = ee.Image(1.286).add(sa.multiply(3.208e-3)).subtract(cl.multiply(2.013e-3))
    pmp = (ee.Image(0.0981397).subtract(sa.multiply(0.0005522)).add(cl.multiply(0.0039005))
           .subtract(ee.Image(densidade).multiply(0.001)))
    cc = cc.clamp(0, 1)
    pmp = pmp.clamp(0, 1).min(cc)
    return cc, pmp


def cad_camadas(cc_kpa=10):
    """Imagem com 10 bandas 'cad_000_010'... : CAD de cada camada de 10 cm (mm)."""
    bandas = []
    for c in CAMADAS:
        cc, pmp = ptf_huf2024(*granulometria(c), cc_kpa=cc_kpa)
        bandas.append(cc.subtract(pmp).multiply(100.0).rename(f"cad_{c}"))
    return ee.Image.cat(bandas)


def cad_0_100(cc_kpa=10):
    """CAD de 0-100 cm (mm) = mm/m: soma das 10 camadas."""
    return cad_camadas(cc_kpa).reduce(ee.Reducer.sum()).rename(f"cad_0_100_cc{cc_kpa}")


def cobertura(ano):
    """Classe de cobertura MapBiomas Col. 11 do ano (1985-2025)."""
    img = ee.Image(RAIZ_LULC + "mapbiomas_brazil_collection11_coverage_v3")
    return img.select(f"classification_{ano}").rename("classe")


def z_raiz(classes, tabela=None, cenario="tipico"):
    """z_raiz (cm) por classe; classes sem valor na tabela ficam mascaradas.

    classes : ee.Image de códigos MapBiomas. tabela: DataFrame de
    bhc_solo.zraiz.carregar_tabela() (padrão: data/zraiz_mapbiomas_col11.csv).
    """
    from bhc_solo import zraiz
    tab = zraiz.carregar_tabela() if tabela is None else tabela
    col = tab[f"zr_{cenario}_m"].dropna()
    de = [int(c) for c in col.index]
    para = [float(v) * 100.0 for v in col.values]
    return classes.remap(de, para).rename("z_raiz")


def prof_efetiva(limiar=90):
    """Profundidade (cm) em que a pedregosidade atinge `limiar` % (50 ou 90); teto 100 cm."""
    ic = ee.ImageCollection(RAIZ_SOLO + "mapbiomas_brazil_collection4_soil_psd_stoniness_v1")
    img = ic.filter(ee.Filter.eq("system:index", f"soil_depth_stoniness_{limiar}_v1")).first()
    return ee.Image(img).toFloat().rename("prof_efetiva")


def cad_c2(ano, cc_kpa=10, cenario="tipico", tabela=None, limiar=90):
    """C2 (mm): integral da CAD das camadas até z_ef = min(z_raiz, profundidade efetiva).

    Devolve bandas C2, z_ef, cad_0_100 e cad_090_100 (esta para estender C3 abaixo de 1 m).
    """
    camadas = cad_camadas(cc_kpa)
    zef = z_raiz(cobertura(ano), tabela, cenario).min(prof_efetiva(limiar)).rename("z_ef")
    partes = []
    for i, c in enumerate(CAMADAS):
        frac = zef.subtract(10 * i).divide(10).clamp(0, 1)
        partes.append(camadas.select(f"cad_{c}").multiply(frac).rename("cad"))
    c2 = ee.ImageCollection(partes).sum().updateMask(zef.mask()).rename("C2")
    soma = camadas.reduce(ee.Reducer.sum()).rename("cad_0_100")
    # Mesma máscara em todas as bandas: a agregação divide pela fração válida de C2.
    return ee.Image.cat([c2, zef, soma, camadas.select("cad_090_100")]).updateMask(zef.mask())


PROFUNDIDADES_CALENDARIO = (30, 60, 80, 95, 100)


def irrigado(ano):
    """1 onde o mapa de sistemas de irrigação (Col. 11) tem qualquer classe no ano."""
    img = ee.Image(RAIZ_LULC + "mapbiomas_brazil_collection11_agriculture_irrigation_systems_v1")
    return img.select(f"classification_{ano}").gt(0).unmask(0).rename("irrigado")


def segunda_safra(ano):
    """1 onde o mapa de 2ª safra (Col. 11) tem o valor 41 (2ª safra presente, sobretudo milho)."""
    img = ee.Image(RAIZ_LULC + "mapbiomas_brazil_collection11_agriculture_second_crop_v1")
    return img.select(f"classification_{ano}").eq(41).unmask(0).rename("segunda_safra")


def cad_c2_componentes(ano, cc_kpa=10, tabela=None, limiar=90, profundidades=PROFUNDIDADES_CALENDARIO):
    """Componentes para a CAD mensal com calendário de soja (T2b) e sem irrigados (T2c).

    Bandas (0 fora do grupo; a agregação por média dá somas por célula):
    - valido: pixel com z_raiz, não irrigado;
    - A: C2 (z_raiz típico) dos pixels válidos que não são soja (classe 39);
    - K_s2_<d>, K_s1_<d>: CAD integrada até min(d, prof. efetiva), em pixels de soja
      com 2ª safra (s2) e sem (s1);
    - irrigado: pixel irrigado (qualquer classe).
    """
    classe = cobertura(ano)
    camadas = cad_camadas(cc_kpa)
    pe = prof_efetiva(limiar)
    zr = z_raiz(classe, tabela, "tipico")
    irr = irrigado(ano)
    valido = zr.mask().And(irr.Not())
    soja = classe.eq(39)
    s2 = segunda_safra(ano)

    def integral(z):
        partes = [camadas.select(f"cad_{c}").multiply(z.subtract(10 * i).divide(10).clamp(0, 1)).rename("cad")
                  for i, c in enumerate(CAMADAS)]
        return ee.ImageCollection(partes).sum()

    c2 = integral(zr.min(pe))
    bandas = [valido.rename("valido").toFloat(),
              c2.updateMask(valido.And(soja.Not())).unmask(0).rename("A")]
    for d in profundidades:
        k = integral(pe.min(d))
        bandas.append(k.updateMask(valido.And(soja).And(s2)).unmask(0).rename(f"K_s2_{d}"))
        bandas.append(k.updateMask(valido.And(soja).And(s2.Not())).unmask(0).rename(f"K_s1_{d}"))
    bandas.append(irr.toFloat())
    return ee.Image.cat(bandas).toFloat()
