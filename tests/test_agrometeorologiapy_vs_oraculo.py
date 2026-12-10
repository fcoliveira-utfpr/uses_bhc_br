"""Auditoria da agrometeorologiapy contra o oráculo (plan.md §4.0, A-00a/b, A-03).

Problemas encontrados em 2026-12-10 e corrigidos na versão 1.6.0 (commit c62cc67):
BUG-1 (1º período seco no BH de cultura), BUG-2 (CAD caindo em período seco),
LIM-1 (sem BHC sequencial) e LIM-2 (CAD = 0). Os testes abaixo os cobrem.
"""

import numpy as np
import pandas as pd
import pytest

amp = pytest.importorskip("agrometeorologiapy")
from agrometeorologiapy.en.water_balance import (  # noqa: E402
    climatic_water_balance_grid,
    crop_water_balance,
    sequential_water_balance_grid,
)

from bhc_solo.oraculo import bh_thornthwaite_mather_mensal as bh  # noqa: E402

P_UMIDO = np.array([203.4, 189.53, 196.27, 116.93, 14.03, 3.33, 1.3, 4.37, 18.03, 99.47, 223.73, 234.97])
ETP_UMIDO = np.array([128.73, 106.29, 117.3, 109.26, 106.8, 102.03, 114.99, 134.52, 141.43, 149.15, 118.62, 119.96])
P_SEMIARIDO = np.array([40.0, 80, 110, 70, 20, 10, 5, 2, 3, 8, 20, 35])
ETP_SEMIARIDO = np.array([170.0, 145, 150, 135, 125, 110, 120, 150, 170, 190, 185, 180])


# ---------------------------------------------------------------- BHC normal
@pytest.mark.parametrize("P, ETP", [(P_UMIDO, ETP_UMIDO), (P_SEMIARIDO, ETP_SEMIARIDO)])
@pytest.mark.parametrize("CAD", [25.0, 100.0, 300.0])
def test_A03_normal_ciclica_igual_ao_oraculo_em_equilibrio(P, ETP, CAD):
    """A normal cíclica da biblioteca = último ano do oráculo com a normal repetida."""
    anos = 60
    s = bh(np.tile(P, anos), np.tile(ETP, anos), CAD)
    lib = climatic_water_balance_grid(P, ETP, CAD, cyclic=True, tol=1e-6, max_iter=1000)
    for k_or, k_lib in [("ARM", "STO"), ("ETR", "ETa"), ("DEF", "DEF"), ("EXC", "SUR")]:
        assert s[k_or][-12:] == pytest.approx(lib[k_lib], abs=0.1)


def test_normal_aceita_so_12_meses():
    """Limitação (não é bug): a função de grade é normal, não sequencial."""
    with pytest.raises(ValueError):
        climatic_water_balance_grid(np.ones(24), np.ones(24))


def test_normal_cad_zero():
    lib = climatic_water_balance_grid(P_UMIDO, ETP_UMIDO, 0.0)
    assert np.allclose(lib["ETa"], np.minimum(P_UMIDO, ETP_UMIDO))


# ---------------------------------------------------------------- BH de cultura (CAD variável)
def _cultura(P, ETc, AWC):
    return crop_water_balance(pd.DataFrame({"P": P, "ETc": ETc, "AWC": AWC}))


def test_cultura_igual_ao_oraculo_caso_sem_bug():
    """CAD constante e primeiro período úmido: a biblioteca concorda com o oráculo."""
    P = np.array([150.0, 20, 0, 5, 120, 200, 30, 0])
    ETc = np.array([100.0, 90, 80, 70, 90, 100, 110, 120])
    AWC = np.full(8, 90.0)
    lib = _cultura(P, ETc, AWC)
    s = bh(P, ETc, AWC, arm_inicial=AWC[0])
    for k_or, k_lib in [("ARM", "STO"), ("ETR", "ETa"), ("DEF", "DEF"), ("EXC", "SUR")]:
        assert lib[k_lib].to_numpy() == pytest.approx(s[k_or], abs=1e-6)


def test_cultura_primeiro_periodo_seco():
    P, ETc, AWC = np.zeros(2), np.full(2, 50.0), np.full(2, 100.0)
    lib = _cultura(P, ETc, AWC)
    s = bh(P, ETc, AWC, arm_inicial=100.0)
    assert lib["ETa"].to_numpy() == pytest.approx(s["ETR"], abs=1e-6)


def test_cultura_cad_cai_em_periodo_seco():
    P = np.array([100.0, 0.0])
    ETc = np.array([50.0, 5.0])
    AWC = np.array([100.0, 20.0])
    lib = _cultura(P, ETc, AWC)
    assert (lib["STO"] <= lib["AWC"] + 1e-9).all()
    assert (lib["ETa"] <= lib["ETc"] + 1e-9).all()
    fech = P.sum() - (lib["ETa"].sum() + lib["SUR"].sum() + lib["STO"].iloc[-1] - AWC[0])
    assert abs(fech) < 1e-6


# ---------------------------------------------------------------- BHC sequencial (v1.6.0)
RNG = np.random.default_rng(3)
PARES = [("ARM", "STO"), ("ETR", "ETa"), ("DEF", "DEF"), ("EXC", "SUR")]


def _serie(T=240, N=6):
    P = RNG.gamma(1.2, 110.0, size=(T, N))
    ETP = 110.0 + 40.0 * np.sin(2 * np.pi * np.arange(T) / 12)[:, None] + RNG.normal(0, 5, (T, N))
    return P, ETP


def _compara(s, lib, tol=1e-6):
    for k_or, k_lib in PARES:
        a, b = s[k_or], lib[k_lib]
        assert np.array_equal(np.isnan(a), np.isnan(b)), k_or
        assert np.nanmax(np.abs(a - b)) < tol, k_or


@pytest.mark.parametrize("arm0", [None, "cheio", "seco"])
def test_A03_sequencial_cad_fixa_igual_ao_oraculo(arm0):
    P, ETP = _serie()
    CAD = np.array([0.0, 25.0, 100.0, 180.0, 600.0, 2500.0])
    inicial = {None: None, "cheio": CAD, "seco": np.zeros(6)}[arm0]
    s = bh(P, ETP, CAD, arm_inicial=inicial)
    lib = sequential_water_balance_grid(P, ETP, CAD, sto_initial=inicial)
    # Spin-up: critérios de parada ligeiramente diferentes -> tolerância de 0,1 mm.
    _compara(s, lib, tol=0.1 if arm0 is None else 1e-6)


def test_A05_sequencial_cad_variavel_igual_ao_oraculo():
    z_cm = np.array([80, 80, 80, 80, 80, 80, 30, 30, 30, 80, 80, 80.0])
    P, ETP = _serie(T=240, N=3)
    CAD = np.tile(z_cm * 1.2, 20)[:, None] * np.array([0.5, 1.0, 2.0])
    s = bh(P, ETP, CAD, arm_inicial=CAD[0])
    lib = sequential_water_balance_grid(P, ETP, CAD, sto_initial=CAD[0])
    _compara(s, lib)


def test_sequencial_nan_igual_ao_oraculo():
    P, ETP = _serie(T=60, N=2)
    P[20, 0] = np.nan
    ETP[33, 1] = np.nan
    s = bh(P, ETP, np.array([100.0, 150.0]), arm_inicial=np.array([100.0, 150.0]))
    lib = sequential_water_balance_grid(P, ETP, np.array([100.0, 150.0]), sto_initial=np.array([100.0, 150.0]))
    _compara(s, lib)


def test_sequencial_grade_3d():
    P, ETP = _serie(T=120, N=6)
    CAD = np.array([50.0, 100.0, 150.0, 200.0, 250.0, 300.0])
    lib = sequential_water_balance_grid(P.reshape(120, 2, 3), ETP.reshape(120, 2, 3), CAD.reshape(2, 3),
                                        sto_initial=CAD.reshape(2, 3))
    s = bh(P, ETP, CAD, arm_inicial=CAD)
    assert lib["STO"].shape == (120, 2, 3)
    assert np.abs(lib["STO"].reshape(120, 6) - s["ARM"]).max() < 1e-6
