import numpy as np
import pytest
from scipy.stats import genextreme

from bhc_solo import extremos


@pytest.mark.parametrize("k", [-0.2, 0.0, 0.15])
def test_recupera_parametros_e_quantis(k):
    rng = np.random.default_rng(1)
    x = genextreme.rvs(k, loc=100, scale=30, size=(20000, 3), random_state=rng)
    xi, alfa, kh = extremos.gev_lmom(*extremos.lmomentos(x))
    assert np.allclose(xi, 100, atol=2)
    assert np.allclose(alfa, 30, atol=1.5)
    assert np.allclose(kh, k, atol=0.03)
    niv, p0, _ = extremos.nivel_retorno(x, [10, 50])
    assert np.all(p0 == 0)
    for i, T in enumerate([10, 50]):
        verdade = genextreme.ppf(1 - 1 / T, k, loc=100, scale=30)
        assert np.allclose(niv[i], verdade, rtol=0.03)


def test_lmomentos_conhecidos():
    # uniforme 0..1: l1 = 1/2, l2 = 1/6, t3 = 0
    x = np.linspace(0, 1, 100001)[:, None]
    l1, l2, t3 = extremos.lmomentos(x)
    assert np.allclose([l1[0], l2[0], t3[0]], [0.5, 1 / 6, 0], atol=1e-4)


def test_mistura_de_zeros():
    rng = np.random.default_rng(2)
    pos = genextreme.rvs(-0.1, loc=50, scale=20, size=60000, random_state=rng).clip(1)
    x = np.where(rng.random(60000) < 0.4, 0.0, pos)[:, None]
    niv, p0, _ = extremos.nivel_retorno(x, [1.5, 10])
    assert np.isclose(p0[0], 0.4, atol=0.01)
    assert niv[0, 0] == 0  # F = 1/3 < p0
    # F = 0,9 na mista equivale a G = (0,9 − 0,4)/0,6 nos positivos
    assert np.isclose(niv[1, 0], genextreme.ppf(0.5 / 0.6, -0.1, loc=50, scale=20), rtol=0.03)


def test_poucos_positivos_e_nan():
    x = np.zeros((65, 3))
    x[:5, 0] = 10.0  # 5 positivos: menos que MIN_POSITIVOS
    x[:, 2] = np.nan
    niv, p0, _ = extremos.nivel_retorno(x, [50])
    assert np.isnan(niv[0, 0])
    assert niv[0, 1] == 0  # sempre zero
    assert np.isnan(niv[0, 2])


def test_series_anuais():
    m = np.arange(30, dtype=float)[:, None]  # começa em março: primeiro ano completo no passo 10
    s = extremos.series_anuais(m, mes0=3)
    assert s.shape == (1, 1) and s[0, 0] == sum(range(10, 22))
    mx = extremos.series_anuais(m, mes0=1, reducao="max")
    assert mx[:, 0].tolist() == [11, 23]
