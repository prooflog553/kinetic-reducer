"""Regression checks using the distributed GRI and hydrogen mechanisms."""
import unittest

import cantera as ct
import numpy as np
from chemistry import Chemistry
from reactors import simulate


class RealMechanisms(unittest.TestCase):
    def test_flux_subset_singleton_duplicate(self):
        gas = ct.Solution("gri30.yaml",transport_model=None)
        chem = Chemistry(gas)
        index = next(i for i,rx in enumerate(chem.reactions) if rx.duplicate)
        sub, ids = chem.extract(gas.species_names,[index])
        self.assertEqual(ids,[index])
        self.assertFalse(sub.reaction(0).duplicate)
        self.assertEqual(sub.reaction(0).equation,gas.reaction(index).equation)

    def test_explicit_colliders_and_efficiencies(self):
        gas = ct.Solution("gri30.yaml",transport_model=None)
        chem = Chemistry(gas)
        sub,ids = chem.extract(set(gas.species_names)-{"N2"})
        for j in ids:
            self.assertNotIn("N2",chem.participants[j])
        for rx in sub.reactions():
            if rx.third_body:
                self.assertNotIn("N2",rx.third_body.efficiencies)
        self.assertLess(len(ids),gas.n_reactions)

    def test_nonideal_isothermal_conversion(self):
        gas=ct.Solution("h2o2.yaml","ohmech-RK",transport_model=None)
        sub,_=Chemistry(gas).extract(set(gas.species_names)-{"AR"})
        cfg=dict(reactor="pressure",energy=False,event=dict(species="H2",conversion=.15),
                 max_time_s=.2,end_tau=3)
        tr=simulate(sub,cfg,dict(T=1350,P_atm=2,X="H2:2,O2:1,N2:3.76"))
        self.assertGreater(tr["tau"],0)
        self.assertGreater(tr["t"][-1],tr["tau"])
        self.assertLess(np.ptp(tr["T"]),1e-5)


if __name__=="__main__":
    unittest.main()
