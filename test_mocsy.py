"""Run after building the ACCESS-NRI solver with python -m wombat0d.mocsy."""
import unittest
import numpy as np

from test_convert import env, initial
from wombat0d import lite, mid, full, mocsy, run


@unittest.skipUnless(mocsy.library.exists(), "Build MOCSY to run carbonate tests")
class TestMocsy(unittest.TestCase):
    def test_fortran_reference(self):
        # Standalone double-precision call to mocsy_vars.vars, ff8fe8c.
        result = mocsy.calculate(temp=8., salt=34.5, alk=2300e-6, dic=2150e-6,
                                 sil=15e-6, phos=25e-6/16, depth=10.)
        reference = dict(ph=7.992913012692605, pco2=463.82500350719,
                         fco2=460.175781339645, co2_star=2.16273861956313e-5,
                         hco3=0.002016536268693594, co3=0.00011183653352527,
                         omega_ara=1.69075683220378, omega_cal=2.66862408940445,
                         revelle=13.9338827989304, rho_sw=1026.92702548679,
                         pressure=10.0730777764346, temp_insitu=8.00099998859597,
                         htotal=1.0164522634774e-8)
        for key, value in reference.items():
            np.testing.assert_allclose(result[key], value, rtol=1e-9, atol=0)

    def test_dynamic(self):
        forcing = {key: value for key, value in env.items() if key not in
                   ('w_co2_star', 'w_co3', 'w_htotal', 'w_omega_ara', 'w_omega_cal')}
        for model in lite, mid, full:
            with self.subTest(model=model.__name__):
                state = initial(model)
                ds = run(model, state, forcing, model.params, 1800, 8, carbonate=True)
                self.assertIn('local_hco3', ds)
                self.assertNotEqual(ds.pco2[0].item(), ds.pco2[-1].item())
                # MOCSY uses the alkalinity solution in the species calculation.
                np.testing.assert_allclose(ds.co2_star + ds.hco3 + ds.co3, ds.dic, rtol=2e-7)
                for i in range(9):
                    carbon = mocsy.chemistry(state, forcing, model.params)
                    self.assertEqual(ds.ph[i].item(), carbon['ph'])
                    self.assertEqual(ds.dic[i].item(), state['dic'])
                    inputs = dict(forcing, **{'w_' + k: v for k, v in carbon.items()})
                    state, _ = model.step(state, inputs, model.params, 1800)
