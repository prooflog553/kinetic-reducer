"""Single-phase mechanism extraction and DRGEP. No case labels enter the graph."""
import heapq
import json
import re
from copy import deepcopy

import cantera as ct
import numpy as np
from ruamel.yaml import YAML


class Chemistry:
    def __init__(self, gas):
        self.gas = gas
        self.names = gas.species_names
        self.doc = YAML(typ="safe").load(gas.write_yaml(precision=17))
        self.phase = self.doc["phases"][0]
        if gas.kinetics_model != "bulk" or len(self.doc["phases"]) != 1:
            raise ValueError("A homogeneous single-phase bulk kinetics mechanism is required")
        self.reactions = gas.reactions()
        self.participants = []
        self.mask = np.zeros((gas.n_reactions, gas.n_species))
        for j, rx in enumerate(self.reactions):
            names = set(rx.reactants) | set(rx.products) | set(rx.orders)
            if rx.third_body and rx.third_body.name != "M":
                names.add(rx.third_body.name)
            self.participants.append(names)
            for name in names:
                self.mask[j, gas.species_index(name)] = 1
        self.nu = gas.product_stoich_coeffs - gas.reactant_stoich_coeffs

    def extract(self, names, indices=None):
        names = set(names)
        allowed = range(len(self.reactions)) if indices is None else indices
        ids = sorted(i for i in allowed if self.participants[i] <= names)
        doc = {k: v for k, v in self.doc.items() if k not in ("species", "phases", "reactions")}
        doc["species"] = [s for s in self.doc["species"] if s["name"] in names]
        phase = deepcopy(self.phase)
        phase["species"] = [s["name"] for s in doc["species"]]
        phase.pop("state", None)
        doc["phases"] = [phase]
        doc["reactions"] = []
        for i in ids:
            rx = self.doc["reactions"][i].copy()
            if "efficiencies" in rx:
                rx["efficiencies"] = {s: v for s, v in rx["efficiencies"].items() if s in names}
            doc["reactions"].append(rx)
        if not ids:
            phase["reactions"] = "none"
            del doc["reactions"]
        # JSON is a YAML subset. Reparse to check Cantera's kinetics/thermo validation.
        while True:
            try:
                gas = ct.Solution(yaml=json.dumps(doc), transport_model=None)
                break
            except ct.CanteraError as exc:
                # Cantera identifies singleton duplicate declarations by local index.
                # A flux cut may remove the other member without changing this rate.
                orphan = re.findall(r"^No duplicate found for declared duplicate reaction number (\d+)",
                                    str(exc), re.MULTILINE)
                if not orphan:
                    raise
                for j in set(map(int, orphan)):
                    del doc["reactions"][j]["duplicate"]
        check_chemistry(self.gas, gas, ids)
        return gas, ids


def check_chemistry(parent, child, ids):
    atoms = np.array([[child.n_atoms(s, e) for s in child.species_names]
                      for e in child.element_names])
    delta = child.product_stoich_coeffs - child.reactant_stoich_coeffs
    if delta.size and np.max(np.abs(atoms @ delta)) > 1e-10:
        raise ValueError("Unbalanced element stoichiometry")
    if len(ids) != child.n_reactions:
        raise ValueError("Reaction count mismatch")
    index = [parent.species_index(s) for s in child.species_names]
    # Identical inherited species thermo functions, including polynomial breakpoints.
    for i, j in enumerate(index):
        a, b = parent.species(j).thermo, child.species(i).thermo
        if type(a) != type(b) or not np.allclose(a.coeffs, b.coeffs, rtol=2e-14, atol=0):
            raise ValueError("Species thermochemistry changed")
    old_parent, old_child = parent.state, child.state
    try:
        # Same composition and pressure for activity-dependent rate constants.
        mix = {s: 1 for s in child.species_names}
        for t in np.linspace(max(parent.min_temp, child.min_temp), min(parent.max_temp, child.max_temp), 3):
            parent.TPX = t, ct.one_atm, mix
            child.TPX = t, ct.one_atm, mix
            for attr in ("equilibrium_constants", "forward_rate_constants", "reverse_rate_constants"):
                ref = getattr(parent, attr)[ids]
                val = getattr(child, attr)
                if not np.all(np.isfinite(val)) or not np.allclose(ref, val, rtol=1e-9, atol=1e-280):
                    raise ValueError(f"Inconsistent {attr} at {t:g} K")
    finally:
        parent.state, child.state = old_parent, old_child


def max_products(edges, roots):
    best = np.zeros(len(edges))
    best[roots] = 1
    queue = [(-1., int(i)) for i in roots]
    heapq.heapify(queue)
    while queue:
        neg, i = heapq.heappop(queue)
        if -neg < best[i]:
            continue
        possible = -neg * edges[i]
        for j in np.flatnonzero(possible > best):
            best[j] = possible[j]
            heapq.heappush(queue, (-possible[j], int(j)))
    return best


def graph_sample(chem, rates, roots):
    contributions = chem.nu * rates
    scale = np.maximum(np.maximum(contributions, 0).sum(axis=1),
                       -np.minimum(contributions, 0).sum(axis=1))
    edges = np.abs(contributions @ chem.mask)
    np.divide(edges, scale[:, None], out=edges, where=scale[:, None] > 0)
    return max_products(np.minimum(edges, 1), roots)
