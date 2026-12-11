"""PTFs escolhidas (Huf dos Reis et al., 2024a,b; Benites et al., 2006)."""

import numpy as np
import pytest

from bhc_solo import cad, ptf


def test_coeficientes_conferidos_com_os_artigos():
    # Valores calculados à mão a partir das Tabelas 3 (ISWCR) e 5 (Sci. Agric.).
    assert ptf.theta_33kpa_huf2024(0, 0) == pytest.approx(0.3250728)
    assert ptf.theta_33kpa_huf2024(15, 65) == pytest.approx(0.3250728 - 0.002244 * 15 + 0.0018446 * 65)
    assert ptf.theta_10kpa_huf2024(15, 65) == pytest.approx(0.379717 - 0.002157 * 15 + 0.001553 * 65)
    assert ptf.theta_1500kpa_huf2024(15, 65, 1.2) == pytest.approx(
        0.0981397 - 0.0005522 * 15 + 0.0039005 * 65 - 0.001 * 1.2)
    assert ptf.densidade_huf2024(15, 65) == pytest.approx(1.286 + 3.208e-3 * 15 - 2.013e-3 * 65)
    assert ptf.densidade_benites2006_m7(40) == pytest.approx(1.5224 - 0.0005 * 400)


def test_densidade_plausivel():
    assert ptf.densidade_huf2024(15, 65) == pytest.approx(1.203, abs=1e-3)   # argiloso
    assert ptf.densidade_huf2024(90, 5) == pytest.approx(1.565, abs=1e-3)    # arenoso


def test_densidade_quase_nao_afeta_pmp():
    a = ptf.theta_1500kpa_huf2024(30, 50, 0.9)
    b = ptf.theta_1500kpa_huf2024(30, 50, 1.7)
    assert abs(a - b) == pytest.approx(0.0008)


@pytest.mark.parametrize("sa, si, cl", [(92, 3, 5), (70, 15, 15), (45, 40, 15), (36, 14, 50), (15, 20, 65), (5, 16, 79)])
def test_cad_positiva_e_faixa_razoavel(sa, si, cl):
    cc, pmp = ptf.ptf_huf2024(sa, si, cl, cc_kpa=33)
    assert 0 < pmp < cc < 0.6
    cad_mm_m = (cc - pmp) * 1000
    assert 40 < cad_mm_m < 160


def test_cc10_maior_que_cc33():
    sa = np.linspace(5, 90, 10)
    cl = np.clip(80 - sa, 3, 79)
    cc33, _ = ptf.ptf_huf2024(sa, 100 - sa - cl, cl, cc_kpa=33)
    cc10, _ = ptf.ptf_huf2024(sa, 100 - sa - cl, cl, cc_kpa=10)
    assert (cc10 > cc33).all()


def test_normalizacao_sem_dado_e_validacao():
    a = ptf.ptf_huf2024(42, 42, 20)
    b = ptf.ptf_huf2024(40.3846, 40.3846, 19.2308)
    assert np.allclose(a, b, atol=1e-4)
    cc, pmp = ptf.ptf_huf2024(0, 0, 0)
    assert np.isnan(cc) and np.isnan(pmp)
    with pytest.raises(ValueError):
        ptf.ptf_huf2024(40, 40, 20, cc_kpa=6)


def test_integra_com_cad_por_camada():
    sa = np.array([[15.0, 85.0]] * 10)
    cl = np.array([[65.0, 10.0]] * 10)
    cc, pmp = ptf.ptf_huf2024(sa, 100 - sa - cl, cl, cc_kpa=33)
    camadas = cad.cad_por_camada(cc, pmp, 10.0)
    total = cad.cad_integrada(camadas, np.array([100.0, 60.0]))
    assert total.shape == (2,)
    assert 50 < total[0] < 90 and 25 < total[1] < 50
