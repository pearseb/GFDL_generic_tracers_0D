"""Compare the time series with direct calls to the generated steps."""
import unittest

import numpy as np

from test_convert import env, initial
from wombat0d import lite, mid, full, run


class TestRun(unittest.TestCase):
    def test_forcing_and_output(self):
        for model in lite, mid, full:
            with self.subTest(model=model.__name__):
                state = initial(model)
                forcing = dict(env, w_radbio=[0., 40.])
                ds = run(model, state, forcing, model.params, 1800, 2, ['npp3d'])
                np.testing.assert_allclose(ds.time, [0, 1/48, 2/48])
                self.assertEqual(set(ds.data_vars), set(state) | {'npp3d'})
                self.assertTrue(np.isnan(ds.npp3d[0]))
                for name in state:
                    self.assertEqual(ds[name][0], state[name])
                for i, light in enumerate(forcing['w_radbio'], start=1):
                    state, diag = model.step(state, dict(env, w_radbio=light), model.params, 1800)
                    for name in state:
                        self.assertEqual(ds[name][i], state[name])
                    self.assertEqual(ds.npp3d[i], diag['npp3d'])
