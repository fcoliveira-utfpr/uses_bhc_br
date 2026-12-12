"""Confere as versões do Earth Engine (cad_gee) contra as de numpy (cad, ptf). Pula sem acesso ao GEE."""
import numpy as np
import pytest

from bhc_solo import cad

ee = pytest.importorskip("ee")


@pytest.fixture(scope="module")
def gee():
    try:
        from bhc_solo import io_gee
        io_gee.inicializar()
    except Exception as e:  # sem credenciais ou sem rede
        pytest.skip(f"Earth Engine indisponível: {e}")
    from bhc_solo import cad_gee
    return cad_gee


def _texturas():
    """Combinações de areia, silte e argila (%) que cobrem as 12 classes e as fronteiras."""
    out = []
    for cl in range(0, 101, 5):
        for si in range(0, 101 - cl, 5):
            out.append((100 - cl - si, si, cl))
    return np.array(out, float)


def _avaliar(gee, func, tex):
    """Aplica func(sa, si, cl) -> lista de ee.Image a cada textura, numa só chamada ao servidor."""
    feats = [ee.Feature(None, {"i": i, "sa": float(a), "si": float(b), "cl": float(c)})
             for i, (a, b, c) in enumerate(tex)]

    def um(f):
        sa, si, cl = (ee.Image.constant(ee.Number(f.get(k))).toFloat() for k in ("sa", "si", "cl"))
        imgs = func(sa, si, cl)
        vals = ee.Image.cat([im.rename(f"b{j}") for j, im in enumerate(imgs)]).reduceRegion(
            ee.Reducer.first(), ee.Geometry.Point(-52, -25), 1000)
        return f.set(vals)

    res = ee.FeatureCollection(feats).map(um).getInfo()["features"]
    res.sort(key=lambda f: f["properties"]["i"])
    n = len(func(*(ee.Image(1),) * 3))
    return np.array([[f["properties"].get(f"b{j}", np.nan) for j in range(n)] for f in res], float)


def test_classe_textural_igual_ao_numpy(gee):
    tex = _texturas()
    esperado = cad.classe_textural_usda(*tex.T)
    obtido = _avaliar(gee, lambda sa, si, cl: [gee.classe_textural(sa, si, cl)], tex)[:, 0]
    np.testing.assert_array_equal(obtido.astype(int), esperado)


@pytest.mark.parametrize("cc_kpa,cc_cm", [(6, 60), (33, 330)])
def test_ottoni_igual_ao_numpy_onde_ha_tabela(gee, cc_kpa, cc_cm):
    tex = _texturas()
    cc_np, pmp_np = cad.ptf_classe_ottoni2018(*tex.T, cc_cm=cc_cm)
    r = _avaliar(gee, lambda sa, si, cl: list(gee.ptf_ottoni2018(sa, si, cl, cc_kpa)), tex)
    tem = np.isfinite(cc_np) & np.isfinite(pmp_np)
    np.testing.assert_allclose(r[tem, 0], cc_np[tem], atol=1e-6)
    np.testing.assert_allclose(r[tem, 1], pmp_np[tem], atol=1e-6)
    assert np.all(r[tem, 2] == 0) and np.all(r[~tem, 2] == 1)  # banda fallback
