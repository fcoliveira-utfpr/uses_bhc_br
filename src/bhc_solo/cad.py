"""CAD do solo por camada, profundidade efetiva e cenários C1-C3 (plan.md §1).

A PTF entra como parâmetro: qualquer função
``ptf(areia, silte, argila) -> (theta_cc, theta_pmp)`` em cm³/cm³, com
granulometria em %. Assim a escolha da PTF (tarefas P-01 a P-04) não muda
o restante do código.

Convenções
----------
- Granulometria em % (como no MapBiomas Solo Col. 4); 0 em todas as frações = sem dado.
- Camadas do MapBiomas: 10 camadas de 10 cm, 0-100 cm.
- Profundidades em cm; CAD em mm.
"""

import numpy as np

__all__ = [
    "CAMADAS_MAPBIOMAS_CM",
    "CLASSES_USDA",
    "classe_textural_usda",
    "normalizar_granulometria",
    "cad_por_camada",
    "cad_integrada",
    "cad_cenarios",
    "agregar_media",
    "ptf_classe_ottoni2018",
]

CAMADAS_MAPBIOMAS_CM = np.array([[z, z + 10] for z in range(0, 100, 10)], dtype=float)

# Códigos das 12 classes texturais do USDA (Soil Survey Manual).
CLASSES_USDA = {
    1: "Sand", 2: "Loamy sand", 3: "Sandy loam", 4: "Loam", 5: "Silt loam", 6: "Silt",
    7: "Sandy clay loam", 8: "Clay loam", 9: "Silty clay loam", 10: "Sandy clay",
    11: "Silty clay", 12: "Clay",
}


def normalizar_granulometria(areia, silte, argila):
    """Reescala as frações para somarem 100 %. Soma 0 ou não finita vira NaN."""
    areia, silte, argila = (np.asarray(x, dtype=float) for x in (areia, silte, argila))
    soma = areia + silte + argila
    with np.errstate(divide="ignore", invalid="ignore"):
        f = np.where(soma > 0, 100.0 / soma, np.nan)
    return areia * f, silte * f, argila * f


def classe_textural_usda(areia, silte, argila):
    """Classe textural USDA (códigos de CLASSES_USDA); 0 = sem dado.

    As frações são normalizadas para 100 % antes (o MapBiomas arredonda para inteiros).
    """
    sa, si, cl = normalizar_granulometria(areia, silte, argila)
    condicoes = [
        si + 1.5 * cl < 15,                                                      # Sand
        (si + 1.5 * cl >= 15) & (si + 2 * cl < 30),                              # Loamy sand
        ((cl >= 7) & (cl < 20) & (sa > 52) & (si + 2 * cl >= 30))
        | ((cl < 7) & (si < 50) & (si + 2 * cl >= 30)),                          # Sandy loam
        (cl >= 7) & (cl < 27) & (si >= 28) & (si < 50) & (sa <= 52),             # Loam
        ((si >= 50) & (cl >= 12) & (cl < 27)) | ((si >= 50) & (si < 80) & (cl < 12)),  # Silt loam
        (si >= 80) & (cl < 12),                                                  # Silt
        (cl >= 20) & (cl < 35) & (si < 28) & (sa > 45),                          # Sandy clay loam
        (cl >= 27) & (cl < 40) & (sa > 20) & (sa <= 45),                         # Clay loam
        (cl >= 27) & (cl < 40) & (sa <= 20),                                     # Silty clay loam
        (cl >= 35) & (sa > 45),                                                  # Sandy clay
        (cl >= 40) & (si >= 40),                                                 # Silty clay
        (cl >= 40) & (sa <= 45) & (si < 40),                                     # Clay
    ]
    return np.select(condicoes, list(CLASSES_USDA), default=0).astype(np.int8)


# Ottoni et al. (2018), Vadose Zone J. 17:170095, Tabela 3: θ médio (cm³/cm³) por
# classe textural no HYBRAS, a 60 cm (~ -6 kPa), 330 cm (~ -33 kPa) e 15.000 cm (-1500 kPa).
# Classes com < 10 amostras não têm valor na tabela (NaN).
_OTTONI2018_TAB3 = {
    #  classe: (θ60, θ330, θ15000)
    1: (0.11, 0.08, 0.05),
    2: (np.nan, 0.13, 0.04),
    3: (0.27, 0.21, 0.13),
    4: (0.33, 0.27, 0.19),
    5: (np.nan, np.nan, np.nan),
    6: (np.nan, np.nan, np.nan),
    7: (0.30, 0.22, 0.16),
    8: (0.39, 0.35, 0.27),
    9: (0.44, 0.39, 0.29),
    10: (0.33, 0.28, 0.20),
    11: (0.41, 0.37, 0.29),
    12: (0.39, 0.35, 0.29),
}


def ptf_classe_ottoni2018(areia, silte, argila, cc_cm=330):
    """PTF de classe a partir da Tabela 3 de Ottoni et al. (2018) — HYBRAS.

    Candidata (não escolhida). `cc_cm` = 330 (~ -33 kPa) ou 60 (~ -6 kPa).
    Retorna (theta_cc, theta_pmp) em cm³/cm³; NaN onde a classe não tem dado.
    """
    if cc_cm not in (60, 330):
        raise ValueError("cc_cm deve ser 60 ou 330 (potenciais da Tabela 3).")
    idx = 0 if cc_cm == 60 else 1
    classe = classe_textural_usda(areia, silte, argila)
    lut_cc = np.full(13, np.nan)
    lut_pmp = np.full(13, np.nan)
    for c, v in _OTTONI2018_TAB3.items():
        lut_cc[c], lut_pmp[c] = v[idx], v[2]
    return lut_cc[classe], lut_pmp[classe]


def cad_por_camada(theta_cc, theta_pmp, espessura_cm=10.0):
    """CAD de cada camada (mm) = (θcc − θpmp) · Δz. Diferença negativa vira 0."""
    theta_cc = np.asarray(theta_cc, dtype=float)
    theta_pmp = np.asarray(theta_pmp, dtype=float)
    return np.maximum(theta_cc - theta_pmp, 0.0) * np.asarray(espessura_cm, dtype=float) * 10.0


def cad_integrada(cad_camadas, z_ef_cm, camadas_cm=CAMADAS_MAPBIOMAS_CM, extrapolar=True):
    """Integra a CAD das camadas (L, ...) do topo até z_ef (cm).

    Camadas parcialmente incluídas contam na proporção da espessura. Abaixo da
    base da última camada, se `extrapolar`, repete a CAD por cm da última
    camada (plan.md §1: limitação a declarar); senão, trunca na base.
    """
    cad_camadas = np.asarray(cad_camadas, dtype=float)
    camadas_cm = np.asarray(camadas_cm, dtype=float)
    if cad_camadas.shape[0] != camadas_cm.shape[0]:
        raise ValueError("O primeiro eixo de cad_camadas deve ter uma entrada por camada.")
    z = np.asarray(z_ef_cm, dtype=float)
    forma = (-1,) + (1,) * (cad_camadas.ndim - 1)
    topo = camadas_cm[:, 0].reshape(forma)
    base = camadas_cm[:, 1].reshape(forma)
    frac = np.clip((z - topo) / (base - topo), 0.0, 1.0)
    total = np.nansum(cad_camadas * frac, axis=0)
    if extrapolar:
        espessura_ultima = camadas_cm[-1, 1] - camadas_cm[-1, 0]
        extra = np.maximum(z - camadas_cm[-1, 1], 0.0)
        total = total + cad_camadas[-1] / espessura_ultima * extra
    sem_dado = np.all(~np.isfinite(cad_camadas), axis=0) | ~np.isfinite(z)
    return np.where(sem_dado, np.nan, total)


def cad_cenarios(cad_camadas, z_raiz_cm, prof_efetiva_cm, prof_rocha_cm=None,
                 camadas_cm=CAMADAS_MAPBIOMAS_CM, cad_fixa_mm=100.0, extrapolar=True):
    """Cenários de CAD (plan.md §1).

    C1: CAD fixa (100 mm).
    C2: integral até z_ef = min(z_raiz, profundidade efetiva do solo).
    C3: integral até a profundidade até a rocha (precisa de `prof_rocha_cm`,
        fonte externa: a Col. 4 do MapBiomas tem teto de 100 cm).
    Afloramento (profundidade efetiva 0) dá CAD = 0 em C2 e C3.
    """
    cad_camadas = np.asarray(cad_camadas, dtype=float)
    z_ef = np.minimum(np.asarray(z_raiz_cm, dtype=float), np.asarray(prof_efetiva_cm, dtype=float))
    c2 = cad_integrada(cad_camadas, z_ef, camadas_cm, extrapolar)
    c1 = np.where(np.isfinite(c2), cad_fixa_mm, np.nan)
    saida = {"C1": c1, "C2": c2}
    if prof_rocha_cm is not None:
        saida["C3"] = cad_integrada(cad_camadas, prof_rocha_cm, camadas_cm, extrapolar)
    return saida


def agregar_media(arr, fator):
    """Média por blocos fator × fator nos dois últimos eixos, ignorando NaN.

    Usada para levar a CAD de 30 m à grade de trabalho depois do cálculo
    (plan.md §1: agregar a CAD, nunca a textura). Bordas incompletas são descartadas.
    """
    arr = np.asarray(arr, dtype=float)
    *lead, ny, nx = arr.shape
    ny2, nx2 = ny // fator, nx // fator
    a = arr[..., : ny2 * fator, : nx2 * fator].reshape(*lead, ny2, fator, nx2, fator)
    with np.errstate(invalid="ignore"), np.testing.suppress_warnings() as sup:
        sup.filter(RuntimeWarning)
        return np.nanmean(a, axis=(-3, -1))
