"""Testes do módulo de CAD (independentes da PTF escolhida)."""

import numpy as np
import pytest

from bhc_solo import cad


@pytest.mark.parametrize("sa, si, cl, esperado", [
    (95, 3, 2, "Sand"),
    (82, 12, 6, "Loamy sand"),
    (65, 25, 10, "Sandy loam"),
    (40, 40, 20, "Loam"),
    (20, 65, 15, "Silt loam"),
    (5, 90, 5, "Silt"),
    (60, 12, 28, "Sandy clay loam"),
    (32, 34, 34, "Clay loam"),
    (10, 58, 32, "Silty clay loam"),
    (52, 8, 40, "Sandy clay"),
    (5, 50, 45, "Silty clay"),
    (20, 20, 60, "Clay"),
])
def test_classe_textural_usda_pontos_conhecidos(sa, si, cl, esperado):
    assert cad.CLASSES_USDA[int(cad.classe_textural_usda(sa, si, cl))] == esperado


def test_triangulo_inteiro_cada_ponto_tem_uma_classe():
    sa, cl = np.meshgrid(np.arange(0, 100.5, 0.5), np.arange(0, 100.5, 0.5))
    ok = sa + cl <= 100
    sa, cl = sa[ok], cl[ok]
    si = 100 - sa - cl
    classes = cad.classe_textural_usda(sa, si, cl)
    assert (classes > 0).all()


def test_sem_dado_e_normalizacao():
    assert cad.classe_textural_usda(0, 0, 0) == 0
    # Soma 104 (arredondamento do MapBiomas) é reescalada.
    # Somas de 104 (arredondamento do MapBiomas) são reescaladas para 100.
    assert cad.CLASSES_USDA[int(cad.classe_textural_usda(46, 37, 21))] == "Loam"      # 21/104 = 20,2 % -> Loam
    assert cad.CLASSES_USDA[int(cad.classe_textural_usda(55, 21, 28))] == "Sandy clay loam"  # 28/104 = 26,9 %


def test_cad_por_camada():
    assert cad.cad_por_camada(0.35, 0.29, 10) == pytest.approx(6.0)
    assert cad.cad_por_camada(0.10, 0.20, 10) == 0.0


def test_cad_integrada_camada_parcial_e_extrapolacao():
    camadas = np.full(10, 8.0)  # 8 mm por camada de 10 cm
    assert cad.cad_integrada(camadas, 100) == pytest.approx(80.0)
    assert cad.cad_integrada(camadas, 45) == pytest.approx(36.0)
    assert cad.cad_integrada(camadas, 0) == pytest.approx(0.0)
    assert cad.cad_integrada(camadas, 200) == pytest.approx(160.0)
    assert cad.cad_integrada(camadas, 200, extrapolar=False) == pytest.approx(80.0)


def test_cad_integrada_em_grade():
    camadas = np.stack([np.full((2, 3), v) for v in np.arange(1.0, 11.0)])
    z = np.array([[10, 20, 100], [55, 150, np.nan]])
    r = cad.cad_integrada(camadas, z)
    assert r[0, 0] == pytest.approx(1.0)
    assert r[0, 1] == pytest.approx(3.0)
    assert r[0, 2] == pytest.approx(55.0)
    assert r[1, 0] == pytest.approx(15.0 + 0.5 * 6.0)
    assert r[1, 1] == pytest.approx(55.0 + 50 * 1.0)
    assert np.isnan(r[1, 2])


def test_cenarios():
    camadas = np.full(10, 10.0)
    s = cad.cad_cenarios(camadas, z_raiz_cm=80, prof_efetiva_cm=50, prof_rocha_cm=300)
    assert s["C1"] == 100.0
    assert s["C2"] == pytest.approx(50.0)  # limitado pela profundidade efetiva
    assert s["C3"] == pytest.approx(300.0)
    aflor = cad.cad_cenarios(camadas, z_raiz_cm=80, prof_efetiva_cm=0)
    assert aflor["C2"] == 0.0 and "C3" not in aflor


def test_ptf_classe_ottoni2018():
    cc, pmp = cad.ptf_classe_ottoni2018(20, 20, 60)  # Clay
    assert (cc, pmp) == (pytest.approx(0.35), pytest.approx(0.29))
    cc6, _ = cad.ptf_classe_ottoni2018(20, 20, 60, cc_cm=60)
    assert cc6 == pytest.approx(0.39)
    cc, pmp = cad.ptf_classe_ottoni2018(20, 65, 15)  # Silt loam: sem dado
    assert np.isnan(cc) and np.isnan(pmp)
    with pytest.raises(ValueError):
        cad.ptf_classe_ottoni2018(20, 20, 60, cc_cm=100)


def test_agregar_media_ignora_nan_e_bordas():
    a = np.arange(36, dtype=float).reshape(6, 6)
    a[0, 0] = np.nan
    r = cad.agregar_media(a, 3)
    assert r.shape == (2, 2)
    assert r[0, 0] == pytest.approx(np.nanmean(a[:3, :3]))
    assert cad.agregar_media(np.ones((7, 7)), 3).shape == (2, 2)
