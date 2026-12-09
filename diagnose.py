"""Post-freeze explanation of the first failing DRGEP level. Never modifies models."""
import argparse
from pathlib import Path
from reduce import assess, dump, read, table
from reactors import simulate, errors
from chemistry import Chemistry
import cantera as ct
import numpy as np


def analyze(out):
    cfg, hold = read(out/"protocol.json"), read(out/"holdout.json")
    parent = ct.Solution(str(out/"parent.yaml"), transport_model=None)
    chem = Chemistry(parent)
    raw = sorted((m for m in hold if m.startswith("drg-")),key=lambda m:-int(m.split("-")[1]))
    failing = next((m for m in raw if any(r["worst"] is None or r["worst"] > cfg["error"]
                                           for r in hold[m])), None)
    if not failing:
        dump(out/"diagnosis.json",dict(result="All frozen DRGEP levels passed the holdout limit"))
        return
    pos = raw.index(failing)
    prior = raw[pos-1] if pos else "parent"
    def species_of(name):
        if name == "parent":
            return set(chem.names)
        return set(ct.Solution(str(out/"models"/(name+".yaml")),transport_model=None).species_names)
    keep = species_of(failing)
    removed = sorted(species_of(prior)-keep)
    case_result = max(hold[failing], key=lambda r:np.inf if r["worst"] is None else r["worst"])
    label = case_result["case"]
    i = int(label[1:])-1
    case = cfg["holdout"][i]
    with np.load(out/"truth"/(label+".npz")) as data:
        ref=dict(data)
    def measure(gas):
        row = assess(gas,cfg,[case],[ref],"H")[0]
        row["case"] = label
        return row
    trials = []
    for s in removed:
        sub, ids = chem.extract(keep | {s})
        rows = measure(sub)
        trials.append(dict(restored=s, **rows))
    good = [r for r in trials if r["worst"] is not None]
    channels=[]
    if good:
        best=min(good, key=lambda r:r["worst"])
        s=best["restored"]
        sub, ids = chem.extract(keep | {s})
        for j, orig in enumerate(ids):
            if s not in chem.participants[orig]:
                continue
            sub.set_multiplier(0,j)
            try:
                rows=measure(sub)
            finally:
                sub.set_multiplier(1,j)
            channels.append(dict(restored=s, parent_index=orig, equation=chem.reactions[orig].equation, **rows))
    dump(out/"diagnosis.json",dict(failing=failing,prior=prior,removed=removed,case=label,
                                   condition=case,base=case_result,addbacks=trials,channel_knockouts=channels))
    table(out/"channel-knockouts.csv",channels)


def verify_accuracy(out):
    cfg=read(out/"protocol.json")
    chosen=read(out/"overlay.json")["model"]
    tight=dict(cfg,rtol=cfg.get("rtol",1e-9)/10,atol=cfg.get("atol",1e-16)/10)
    gases=[ct.Solution(str(p),transport_model=None) for p in
           (out/"parent.yaml",out/"models"/(chosen+".yaml"))]
    rows=[]
    for i, case in enumerate(cfg["holdout"]):
        label=f"H{i+1:02}"
        with np.load(out/"truth"/(label+".npz")) as data:
            ref=dict(data)
        end=float(ref["t"][-1])
        a,b=[simulate(g,tight,case,end) for g in gases]
        floor=errors(cfg,ref,a)
        metrics=errors(cfg,a,b)
        # Compare elemental mass fractions with their initial values on both trajectories.
        residuals=[]
        for gas,tr in zip(gases,(a,b)):
            mat=np.array([[gas.n_atoms(s,e)*gas.atomic_weight(e)/gas.molecular_weights[j]
                           for j,s in enumerate(gas.species_names)] for e in gas.element_names])
            elems=tr["Y"] @ mat.T
            residuals.append(float(np.max(abs(elems-elems[0]))))
        rows.append(dict(case=label, parent_refinement=max(floor.values()),worst=max(metrics.values()),
                         element_drift_parent=residuals[0],element_drift_reduced=residuals[1],**metrics))
    table(out/"refinement.csv",rows)


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("output",type=Path)
    out=ap.parse_args().output
    analyze(out)
    if (out/"overlay.json").exists():
        verify_accuracy(out)
