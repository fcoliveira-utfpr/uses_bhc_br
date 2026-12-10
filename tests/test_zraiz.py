import numpy as np
import pytest

from bhc_solo import zraiz


def test_tabela_e_lookup():
    z = zraiz.z_raiz_cm(np.array([39, 15, 11, 24, 0, 3]))
    assert z[0] == pytest.approx(95.0)    # soja: média de 0,6-1,3 m
    assert z[1] == pytest.approx(100.0)   # pastagem: média de 0,5-1,5 m
    assert np.isnan(z[2])                 # campo alagado: pendente
    assert z[5] == pytest.approx(730.0)   # floresta: Canadell et al. (1996)
    assert np.isnan(z[3]) and np.isnan(z[4])  # urbano / sem classe
    assert zraiz.z_raiz_cm(39, "min") == pytest.approx(60.0)
    assert zraiz.z_raiz_cm(39, "max") == pytest.approx(130.0)
    with pytest.raises(ValueError):
        zraiz.z_raiz_cm(39, "medio")
