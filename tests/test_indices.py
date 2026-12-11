import numpy as np
import pytest
from scipy import stats

from bhc_solo import indices

RNG = np.random.default_rng(7)
ANOS = 60
T = 12 * ANOS


def _p_gama(N=3):
    escala = 60 + 50 * np.sin(2 * np.pi * np.arange(T) / 12)[:, None]
    return RNG.gamma(2.0, 1.0, (T, N)) * escala


def test_acumular():
    x = np.arange(1.0, 7.0)
    r = indices.acumular(x, 3)
    assert np.isnan(r[:2]).all()
    assert r[2:] == pytest.approx([6, 9, 12, 15])
    assert indices.acumular(x, 1) == pytest.approx(x)


def test_spi_aproximadamente_normal():
    s = indices.spi(_p_gama(), k=1)
    assert np.nanmean(s) == pytest.approx(0.0, abs=0.1)
    assert np.nanstd(s) == pytest.approx(1.0, abs=0.1)


def test_spi_com_zeros():
    P = _p_gama(1)[:, 0]
    P[RNG.random(T) < 0.2] = 0.0
    s = indices.spi(P, k=1)
    assert np.isfinite(s).all()
    assert np.mean(s) == pytest.approx(0.0, abs=0.15)


def test_spei_aproximadamente_normal_e_monotono():
    P = _p_gama(2)
    ETP = np.full_like(P, 90.0) + RNG.normal(0, 10, P.shape)
    s = indices.spei(P, ETP, k=3)
    assert np.nanmean(s) == pytest.approx(0.0, abs=0.1)
    assert np.nanstd(s) == pytest.approx(1.0, abs=0.12)
    # Dentro de um mês do calendário, mais D significa SPEI maior.
    D = indices.acumular(P - ETP, 3)
    jan = np.arange(12, T, 12)
    o = np.argsort(D[jan, 0])
    assert np.all(np.diff(s[jan, 0][o]) >= -1e-9)


def test_ssmi_uniforme_e_empates():
    arm = RNG.uniform(0, 100, (T, 2))
    arm[RNG.random((T, 2)) < 0.3] = 100.0  # solo cheio: empates
    s = indices.ssmi(arm)
    assert np.isfinite(s).all()
    # Empates no mesmo mês do calendário e pixel recebem o mesmo índice.
    jan = np.arange(0, T, 12)
    cheio = s[jan, 0][arm[jan, 0] == 100.0]
    assert cheio.size > 1 and np.allclose(cheio, cheio[0])
    assert np.mean(s) == pytest.approx(0.0, abs=0.1)


def test_eventos_corridas():
    x = np.array([0, -1.5, -2.0, 0.5, -1.2, np.nan, -3, -1.1, 0])
    ev = indices.eventos(x, limiar=-1.0)
    assert list(ev["duracao"]) == [2, 1, 2]
    assert ev["severidade"].iloc[0] == pytest.approx(0.5 + 1.0)
    assert ev["pico"].iloc[2] == pytest.approx(-3.0)
    assert len(indices.eventos(x, limiar=-1.0, min_duracao=2)) == 2


def test_resumo_eventos():
    X = np.zeros((24, 2))
    X[3:6, 0] = -2.0
    X[10, 0] = -1.5
    r = indices.resumo_eventos(X, limiar=-1.0)
    assert r["frequencia_ano"][0] == pytest.approx(1.0)
    assert r["duracao_max"][0] == 3
    assert r["frequencia_ano"][1] == 0.0 and r["duracao_media"][1] == 0.0


def test_resumo_eventos_igual_a_eventos_por_pixel():
    rng = np.random.default_rng(3)
    X = rng.normal(size=(240, 30))
    X[rng.random(X.shape) < 0.03] = np.nan
    r = indices.resumo_eventos(X, limiar=-0.8, min_duracao=2)
    for j in range(X.shape[1]):
        ev = indices.eventos(X[:, j], limiar=-0.8, min_duracao=2)
        anos = np.isfinite(X[:, j]).sum() / 12
        assert r["frequencia_ano"][j] == pytest.approx(len(ev) / anos)
        assert r["duracao_max"][j] == (ev["duracao"].max() if len(ev) else 0)
        assert r["severidade_media"][j] == pytest.approx(ev["severidade"].mean() if len(ev) else 0)
        assert r["intensidade_media"][j] == pytest.approx(ev["intensidade"].mean() if len(ev) else 0)


def test_ssmi_vetorizado_igual_ao_laco():
    """Referência: laço por pixel com searchsorted (versão original)."""
    rng = np.random.default_rng(5)
    X = np.round(rng.random((240, 7)), 1)  # muitos empates
    X[rng.random(X.shape) < 0.05] = np.nan
    cal = (60, 180)
    ref_out = np.full(X.shape, np.nan)
    mes = np.arange(240) % 12
    for m in range(12):
        sel = np.where(mes == m)[0]
        calm = (mes == m) & (np.arange(240) >= cal[0]) & (np.arange(240) < cal[1])
        for j in range(X.shape[1]):
            r = np.sort(X[calm, j][np.isfinite(X[calm, j])])
            if r.size < 10:
                continue
            x = X[sel, j]
            pos = (np.searchsorted(r, x, "left") + np.searchsorted(r, x, "right")) / 2 + 0.5
            z = indices._norm_ppf((pos - 0.44) / (r.size + 0.12))
            ref_out[sel, j] = np.where(np.isfinite(x), z, np.nan)
    np.testing.assert_allclose(indices.ssmi(X, 1, cal, bloco=3), ref_out, equal_nan=True)
