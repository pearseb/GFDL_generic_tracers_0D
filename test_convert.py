"""Smoke tests after running convert.py. No external Python dependencies."""
import ast
import math
import unittest

from convert import expression, statements, tendency_terms
from wombat0d import lite, mid, full


# Synthetic local inputs for exercising the generated code.
env = dict(temp=8., salt=34.5, hblt_depth=30., w_zw=10., w_zm=5.,
           w_radbio=40., w_radmld=35., w_co2_star=15e-6, w_co3=150e-6,
           w_htotal=1e-8, w_omega_ara=2., w_omega_cal=3.)


def initial(model):
    state = dict.fromkeys(model.tracers, 1e-7)
    for name in state:
        if name.endswith("fe"):
            state[name] = 1e-12
    state.update(phyfe=6e-12, pchl=1e-9, no3=25e-6, dic=2150e-6, alk=2300e-6, o2=300e-6, fe=0.3e-9)
    return state


class TestConversion(unittest.TestCase):
    def test_translation(self):
        self.assertEqual(expression("wombat%feScaven(i,j,k) = fescaven"),
                         "w_fescaven = fescaven")
        self.assertEqual(list(statements(["a = 1 & ! comment", "& + 2; b = 0"])),
                         [(1, "a = 1  + 2"), (1, "b = 0")])

    def test_reactions(self):
        for model in lite, mid, full:
            with self.subTest(model=model.__name__):
                state = initial(model)
                result, diag = model.step(state, env, model.params, 1800.)
                self.assertEqual(state.keys(), result.keys())
                self.assertNotEqual(result["phy"], state["phy"])
                self.assertTrue(all(map(math.isfinite, result.values())))
                # The two-ligand branch is inactive by default.
                inactive = {"fe3", "fel1_mid", "fel2_mid", "inv1", "inv2"}
                self.assertEqual({k for k, v in diag.items() if not math.isfinite(v)}, inactive)
                first, d1 = model.step(state, env, model.params, 900.)
                second, d2 = model.step(first, env, model.params, 900.)
                self.assertEqual(result, second)
                self.assertTrue(math.isclose(diag["npp3d"], (d1["npp3d"] + d2["npp3d"]) / 2))

    def test_day(self):
        for model in lite, mid, full:
            for temp in 8., 26.:
                for light in 0., 40.:
                    with self.subTest(model=model.__name__, temp=temp, light=light):
                        forcing = dict(env, temp=temp, w_radbio=light, w_radmld=light)
                        state = initial(model)
                        for i in range(48):
                            state, diag = model.step(state, forcing, model.params, 1800.)
                            self.assertTrue(all(map(math.isfinite, state.values())))
                            if i == 0:
                                self.assertEqual(diag["npp3d"] > 0, light > 0)

    def test_new_tendency_term(self):
        tree = ast.parse("new_flux = 1\nother = 2\np_expl = new_flux\ntr_fe = tr_fe + dtsb * p_expl")
        self.assertEqual(tendency_terms(tree), {"new_flux", "p_expl"})

    def test_iron_terms(self):
        for model in lite, mid, full:
            with self.subTest(model=model.__name__):
                state = initial(model)
                params = model.params
                result, diag = model.step(state, env, params, 900.)
                excretion = (diag["zoograzphy"] * state["phyfe"] / state["phy"]
                             * params["zooFeingest"] * (1 - params["zooFeassim"]))
                self.assertGreater(excretion, 0.)
                self.assertTrue(math.isclose(diag["zooexcrphyfe"], excretion))
                fe = (state["fe"] + 900. * diag["fe_p_expl"]) / (1 + 900. * diag["fe_k_loss"])
                self.assertEqual(result["fe"], fe)
                _, last = model.step(result, env, params, 900.)
                _, both = model.step(state, env, params, 1800.)
                self.assertEqual(last["zooexcrphyfe"], both["zooexcrphyfe"])
