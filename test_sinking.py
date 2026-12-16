"""Initial speeds from the compiled WOMBAT post-reaction sinking blocks."""
import unittest

import numpy as np
import xarray as xr

from wombat0d import lite, mid, full
from wombat0d.sinking import speeds


class TestSinking(unittest.TestCase):
    def test_single_box(self):
        pools = dict(phy=0.5, dia=0.5, zoo=0.2, mes=0.1, caco3=0.01,
                     det=0.2, sdet=0.1, ldet=0.1, ldetsi=0.015)
        forcing = dict(temp=[8.], salt=34.5, w_zm=5., w_zw=10.)
        reference = {lite: dict(wdet=0.5592381),
                     mid: dict(wsdet=3.89302907, wldet=10.82731418),
                     full: dict(wsdet=2.4526402, wldet=55.31472903)}
        for model, expected in reference.items():
            with self.subTest(model=model.__name__):
                ds = xr.Dataset({k: ('time', [v*1e-6]*2) for k,v in pools.items()
                                 if k in model.tracers})
                result = speeds(ds, forcing, model.params)
                self.assertEqual(result.keys(), expected.keys())
                for key, value in expected.items():
                    np.testing.assert_allclose(result[key], [value, value], rtol=1e-7)
