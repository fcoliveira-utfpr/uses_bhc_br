"""Clima da grade grossa (BR-DWGD 0,1°) para a grade fina da CAD (0,01°) por interpolação bilinear.

Os quatro centros vizinhos de cada pixel fino entram com os pesos bilineares usuais. Centros sem
dado (fora da UF, mar) recebem peso 0 e os demais são renormalizados, para a borda do estado não
virar NaN nem puxar o valor para zero. Fora do envelope dos centros, a posição é presa à borda
(equivale ao vizinho mais próximo na direção de fora). A interpolação é linear nos valores, então
somar no tempo antes ou depois de interpolar dá o mesmo resultado.
"""
import numpy as np
import xarray as xr


def _posicao(centros, x):
    """Posição fracionária de x no vetor monótono `centros` (crescente ou decrescente), presa às bordas."""
    centros = np.asarray(centros, float)
    o = np.argsort(centros)
    return np.interp(np.asarray(x, float), centros[o], o.astype(float))


class Bilinear:
    """Pesos bilineares de uma grade grossa (lat_c, lon_c) para pixels finos (lat_f[i], lon_f[i]).

    ok_c: máscara (ny, nx) dos centros com dado. Depois de construído, `self(a)` leva um array
    (..., ny, nx) para (..., N); `self.ok` diz quais pixels têm ao menos um vizinho com dado.
    """

    def __init__(self, lat_c, lon_c, ok_c, lat_f, lon_f):
        ok_c = np.asarray(ok_c, bool)
        ny, nx = ok_c.shape
        fy, fx = _posicao(lat_c, lat_f), _posicao(lon_c, lon_f)
        y0 = np.clip(np.floor(fy).astype(int), 0, ny - 1)
        x0 = np.clip(np.floor(fx).astype(int), 0, nx - 1)
        y1, x1 = np.minimum(y0 + 1, ny - 1), np.minimum(x0 + 1, nx - 1)
        ty, tx = fy - y0, fx - x0
        cantos = ((y0, x0, (1 - ty) * (1 - tx)), (y0, x1, (1 - ty) * tx),
                  (y1, x0, ty * (1 - tx)), (y1, x1, ty * tx))
        self.idx = np.stack([y * nx + x for y, x, _ in cantos])
        w = np.stack([p * ok_c[y, x] for y, x, p in cantos])
        soma = w.sum(0)
        self.ok = soma > 1e-12
        self.w = np.where(self.ok, w / np.where(self.ok, soma, 1.0), 0.0).astype("float32")
        self.forma_c = (ny, nx)

    def subconjunto(self, m):
        """Cópia restrita aos pixels de m (máscara booleana ou índices)."""
        novo = object.__new__(Bilinear)
        novo.idx, novo.w, novo.ok, novo.forma_c = self.idx[:, m], self.w[:, m], self.ok[m], self.forma_c
        return novo

    def __call__(self, a, pixels=slice(None)):
        """a (..., ny, nx) → (..., N) em float32; `pixels` restringe a um trecho dos N pixels."""
        # NaN num vizinho com peso propaga (ex. primeiros k−1 meses do SPEI-k); vizinho de peso 0 é ignorado.
        a = np.asarray(a)
        plano = a.reshape(a.shape[:-2] + (-1,)).astype("float32", copy=False)
        idx, w = self.idx[:, pixels], self.w[:, pixels]
        out = np.zeros(a.shape[:-2] + (idx.shape[1],), "float32")
        for k in range(4):
            usa = w[k] > 0
            out[..., usa] += w[k][usa] * plano[..., idx[k][usa]]
        out[..., ~self.ok[pixels]] = np.nan
        return out


def para_grade_fina(da, lat, lon):
    """DataArray (..., lat, lon) da grade grossa → mesma variável na grade (lat, lon) fina."""
    ok_c = np.isfinite(da.isel({d: 0 for d in da.dims[:-2]}).values)
    la, lo = np.meshgrid(np.asarray(lat), np.asarray(lon), indexing="ij")
    b = Bilinear(da[da.dims[-2]].values, da[da.dims[-1]].values, ok_c, la.ravel(), lo.ravel())
    v = b(da.values).reshape(da.shape[:-2] + la.shape)
    coords = {d: da[d] for d in da.dims[:-2]} | {"lat": np.asarray(lat), "lon": np.asarray(lon)}
    return xr.DataArray(v, dims=da.dims[:-2] + ("lat", "lon"), coords=coords, name=da.name, attrs=da.attrs)
