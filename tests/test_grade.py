import numpy as np

from bhc_solo.grade import Bilinear, para_grade_fina

LAT = np.array([-22.0, -22.1, -22.2])  # decrescente, como no BR-DWGD
LON = np.array([-54.0, -53.9, -53.8, -53.7])


def test_plano_linear_reproduzido():
    a = 3.0 * LAT[:, None] + 2.0 * LON[None, :] + 1.0
    lat_f = np.array([-22.05, -22.13, -22.0, -22.2])
    lon_f = np.array([-53.95, -53.71, -53.8, -54.0])
    b = Bilinear(LAT, LON, np.ones(a.shape, bool), lat_f, lon_f)
    np.testing.assert_allclose(b(a), 3.0 * lat_f + 2.0 * lon_f + 1.0, rtol=0, atol=1e-4)


def test_nos_da_grade_e_borda_presa():
    a = np.arange(12.0).reshape(3, 4)
    b = Bilinear(LAT, LON, np.ones(a.shape, bool), np.array([-22.1, -21.97, -22.25]), np.array([-53.8, -54.04, -53.62]))
    np.testing.assert_allclose(b(a), [a[1, 2], a[0, 0], a[2, 3]])


def test_vizinho_sem_dado_renormaliza():
    a = np.array([[10.0, np.nan], [10.0, 10.0]])
    b = Bilinear(LAT[:2], LON[:2], np.isfinite(a), np.array([-22.05]), np.array([-53.95]))
    np.testing.assert_allclose(b(a), [10.0])


def test_sem_vizinho_valido_vira_nan():
    a = np.array([[np.nan, np.nan], [1.0, 1.0]])
    b = Bilinear(LAT[:2], LON[:2], np.isfinite(a), np.array([-21.99]), np.array([-53.95]))
    assert not b.ok[0] and np.isnan(b(a)[0])


def test_tempo_e_soma_comutam():
    rng = np.random.default_rng(0)
    import xarray as xr
    da = xr.DataArray(rng.random((5, 3, 4)), dims=("tempo", "lat", "lon"), coords={"lat": LAT, "lon": LON})
    lat_f, lon_f = np.linspace(-22.2, -22.0, 7), np.linspace(-54.0, -53.7, 9)
    fino = para_grade_fina(da, lat_f, lon_f)
    np.testing.assert_allclose(fino.sum("tempo"), para_grade_fina(da.sum("tempo"), lat_f, lon_f), rtol=1e-5)


def test_nan_temporal_propaga():
    a = np.ones((2, 2, 2))
    a[0, 0, 0] = np.nan  # ex. SPEI-k no início da série
    b = Bilinear(LAT[:2], LON[:2], np.ones((2, 2), bool), np.array([-22.05]), np.array([-53.95]))
    r = b(a)
    assert np.isnan(r[0, 0]) and r[1, 0] == 1.0
