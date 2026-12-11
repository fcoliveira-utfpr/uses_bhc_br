"""Testes do oráculo do BHC (plan.md §4.2; tarefas A-00b, A-00c, A-01, A-05)."""

import numpy as np
import pytest

from bhc_solo.oraculo import bh_thornthwaite_mather_mensal as bh

RNG = np.random.default_rng(42)


def _fechamento(P, s):
    """Σ P − (Σ ETR + Σ EXC + ARM_final − ARM0), por pixel."""
    return P.sum(0) - (s["ETR"].sum(0) + s["EXC"].sum(0) + s["ARM"][-1] - s["ARM0"])


def _clima(T=120, N=6):
    P = RNG.gamma(1.2, 110.0, size=(T, N))
    ETP = 110.0 + 40.0 * np.sin(2 * np.pi * np.arange(T) / 12)[:, None] + RNG.normal(0, 5, (T, N))
    return P, ETP


def test_A01_fechamento_de_massa_cad_fixa():
    P, ETP = _clima()
    CAD = np.array([0.0, 25.0, 100.0, 180.0, 600.0, 2500.0])
    s = bh(P, ETP, CAD)
    assert np.abs(_fechamento(P, s)).max() < 0.01
    # ETP = ETR + DEF, e limites físicos
    assert np.allclose(ETP, s["ETR"] + s["DEF"])
    assert (s["ARM"] >= 0).all() and (s["ARM"] <= CAD + 1e-9).all()
    assert (s["DEF"] >= -1e-9).all() and (s["EXC"] >= -1e-9).all()


def test_serie_umida_solo_sempre_cheio():
    P = np.full(36, 200.0)
    ETP = np.full(36, 100.0)
    s = bh(P, ETP, 100.0)
    assert np.allclose(s["ARM"], 100.0)
    assert np.allclose(s["ETR"], ETP) and np.allclose(s["DEF"], 0.0)
    assert np.allclose(s["EXC"], 100.0)


def test_P_zero_varios_meses_decai_exponencialmente():
    P = np.zeros(8)
    ETP = np.full(8, 50.0)
    s = bh(P, ETP, 100.0, arm_inicial=100.0)
    esperado = 100.0 * np.exp(-50.0 * np.arange(1, 9) / 100.0)
    assert np.allclose(s["ARM"], esperado)
    assert s["ETR"][0] == pytest.approx(100.0 - esperado[0])
    assert np.allclose(s["EXC"], 0.0)


def test_cad_zero_afloramento():
    P = np.array([10.0, 200.0, 0.0, 80.0])
    ETP = np.array([100.0, 100.0, 50.0, 80.0])
    s = bh(P, ETP, 0.0)
    assert np.allclose(s["ARM"], 0.0)
    assert np.allclose(s["ETR"], np.minimum(P, ETP))
    assert np.allclose(s["EXC"], np.maximum(P - ETP, 0.0))
    assert np.allclose(s["DEF"], np.maximum(ETP - P, 0.0))
    assert np.allclose(s["ARM_rel"], 0.0)


def test_cad_muito_alta_suprime_deficit():
    # C3: CAD ~ 10^3 mm; seca de 4 meses quase não gera DEF.
    P = np.array([200, 200, 200, 0, 0, 0, 0, 200.0])
    ETP = np.full(8, 100.0)
    s = bh(P, ETP, 3000.0, arm_inicial=3000.0)
    assert s["DEF"].sum() < 0.07 * 400.0
    s100 = bh(P, ETP, 100.0, arm_inicial=100.0)
    assert s100["DEF"].sum() > 5 * s["DEF"].sum()


def test_nan_no_meio_da_serie():
    P, ETP = _clima(T=48, N=2)
    P[20, 0] = np.nan
    s = bh(P, ETP, np.array([100.0, 100.0]))
    assert np.isnan(s["ARM"][20, 0]) and np.isnan(s["ETR"][20, 0])
    assert np.isfinite(s["ARM"][21:, 0]).all()
    assert np.isfinite(s["ARM"][:, 1]).all()
    # O mês ausente não entra no fechamento: ARM é mantido nele.
    valido = np.isfinite(P[:, 0])
    fech = (P[valido, 0].sum()
            - (s["ETR"][valido, 0].sum() + s["EXC"][valido, 0].sum() + s["ARM"][-1, 0] - s["ARM0"][0]))
    assert abs(fech) < 0.01


def test_cad_nan_pixel_sem_dado():
    P, ETP = _clima(T=24, N=2)
    s = bh(P, ETP, np.array([np.nan, 100.0]))
    assert np.isnan(s["ARM"][:, 0]).all()
    assert np.isfinite(s["ARM"][:, 1]).all()


def test_A00c_invariancia_ao_spinup():
    # Depois de alguns anos, o ponto de partida não importa mais.
    P, ETP = _clima(T=240, N=4)
    CAD = np.array([50.0, 100.0, 150.0, 250.0])
    a = bh(P, ETP, CAD, arm_inicial=CAD)
    b = bh(P, ETP, CAD, arm_inicial=np.zeros(4))
    c = bh(P, ETP, CAD)  # spin-up
    for chave in ("ARM", "ETR", "DEF", "EXC"):
        assert np.abs(a[chave][120:] - b[chave][120:]).max() < 0.1
        assert np.abs(a[chave][120:] - c[chave][120:]).max() < 0.1


def test_A05_cad_variavel_soja_milho_pousio():
    # Calendário mensal (jan..dez): soja (z 0,8 m), milho 2ª safra (0,8 m), pousio (0,3 m).
    dta = 1.2  # mm de água disponível por cm de solo
    z_cm = np.array([80, 80, 80, 80, 80, 80, 30, 30, 30, 80, 80, 80.0])
    cad_ano = z_cm * dta
    T = 12 * 10
    CAD = np.tile(cad_ano, T // 12)[:, None]
    P, ETP = _clima(T=T, N=1)
    s = bh(P, ETP, CAD)
    assert np.abs(_fechamento(P, s)).max() < 0.01
    assert (s["ARM"] <= CAD + 1e-9).all()
    # Na queda da CAD (jun -> jul), a água acima da nova CAD vai para EXC.
    jun, jul = 5, 6
    for ano in range(1, 10):
        t = 12 * ano + jul
        sobra = max(s["ARM"][t - 1, 0] - CAD[t, 0], 0.0)
        assert s["EXC"][t, 0] >= sobra - 1e-9


def test_cad_variavel_igual_a_fixa_quando_constante():
    P, ETP = _clima(T=60, N=3)
    CAD = np.array([60.0, 100.0, 200.0])
    fixa = bh(P, ETP, CAD)
    variavel = bh(P, ETP, np.broadcast_to(CAD, P.shape))
    for chave in ("ARM", "ETR", "DEF", "EXC"):
        assert np.allclose(fixa[chave], variavel[chave])


def test_entrada_1d_e_validacoes():
    s = bh(np.full(24, 100.0), np.full(24, 80.0), 100.0)
    assert s["ARM"].shape == (24,)
    with pytest.raises(ValueError):
        bh(np.ones((12, 2)), np.ones((12, 3)), 100.0)
    with pytest.raises(ValueError):
        bh(np.ones(12), np.ones(12), -1.0)
