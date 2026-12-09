"""Summarize the frozen experiment and draw figures from its saved trajectories."""
import argparse
import csv
import json
import zipfile
from pathlib import Path

from reduce import read, dump, table, worst
import cantera as ct
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from reactors import simulate, series


def dominates(a, b):
    return (a["n"] <= b["n"] and a["error"] <= b["error"] and a["speed"] >= b["speed"]
            and (a["n"], a["error"], a["speed"]) != (b["n"], b["error"], b["speed"]))


def summarize(out):
    frozen, cfg, hold = [read(out / p) for p in ("frozen.json","protocol.json","holdout.json")]
    parent = ct.Solution(str(out / "parent.yaml"), transport_model=None)
    observables = []
    for split,prefix in (("calibration","C"),("holdout","H")):
        for i,case in enumerate(cfg[split]):
            label=f"{prefix}{i+1:02}"
            with np.load(out/"truth"/(label+".npz")) as data:
                ref=dict(data)
            row=dict(case=label,split=split, **case, tau_s=float(ref["tau"]),
                     end_s_observed=ref["t"][-1],final_T_K=ref["T"][-1])
            for s in cfg["curves"]:
                row["final_conversion_"+s]=series(ref,s,"curve")[-1]
            for s in cfg["peaks"]:
                curve=series(ref,s,"peak")
                row["peak_kmol_m3_"+s]=curve.max()
                row["peak_s_"+s]=ref["t"][curve.argmax()]
            for s in cfg["products"]:
                row["end_kmol_m3_"+s]=series(ref,s,"end")[-1]
            observables.append(row)
    table(out/"truth-observables.csv",observables)
    with (out/"timings.csv").open(encoding="utf-8-sig") as f:
        timing = list(csv.DictReader(f))
    def suites(m):
        return np.array([sum(float(r["seconds"]) for r in timing if r["model"] == m and int(r["rep"]) == i)
                         for i in range(cfg["repeats"])])
    signatures, aliases = {}, {}
    for m, spec in frozen["models"].items():
        saved = ct.Solution(str(out/"models"/(m+".yaml")),transport_model=None)
        key = (tuple(saved.species_names),tuple(spec["ids"]))
        signatures.setdefault(key,[]).append(m)
    for group in signatures.values():
        for name in group:
            aliases[name]=group
    full_time = suites("parent")
    rows = [dict(model="parent", n=parent.n_species, nr=parent.n_reactions, cal=0., error=0.,
                 speed=1., speed_min=1., speed_max=1., seconds=float(np.median(full_time)),
                 ok=True, solver_errors=0, no_event=0)]
    for m, spec in frozen["models"].items():
        w = worst(hold[m])
        cal = worst(spec["calibration"])
        # Identical induced networks share the within-block median of their timings.
        suite = np.median([suites(alias) for alias in aliases[m]],axis=0)
        ratios = full_time / suite if np.all(suite > 0) else None
        rows.append(dict(model=m, canonical=aliases[m][0], n=spec["n"], nr=spec["nr"], cal=cal if np.isfinite(cal) else None,
                         error=w if np.isfinite(w) else None, ok=max(w,cal)<=cfg["error"],
                         speed=float(np.median(ratios)) if ratios is not None else None,
                         speed_min=float(ratios.min()) if ratios is not None else None,
                         speed_max=float(ratios.max()) if ratios is not None else None,
                         seconds=float(np.median(suite)) if ratios is not None else None,
                         solver_errors=sum(r["status"]=="solver_error" for r in hold[m]),
                         no_event=sum(r["status"]=="no_event" for r in hold[m])))
    valid = [r for r in rows if r["speed"] is not None and r["error"] is not None]
    for r in rows:
        r["pareto"] = r in valid and not any(dominates(a, r) for a in valid)
        r["feasible_pareto"] = r["ok"] and not any(a["ok"] and dominates(a, r) for a in valid)
    table(out/"performance.csv", rows)
    unique_front = [r for r in rows if r["feasible_pareto"] and r.get("canonical",r["model"])==r["model"]]
    table(out/"pareto.csv", unique_front)
    front_models = [r for r in unique_front if r["model"] != "parent"]
    with zipfile.ZipFile(out/"frontier.zip","w",compression=zipfile.ZIP_DEFLATED) as archive:
        manifest=[]
        for r in front_models:
            name = r["model"]
            archive.write(out/"models"/(name+".yaml"),name+".yaml")
            manifest.append(dict(**r,sha256=frozen["models"][name]["sha256"]))
        archive.writestr("index.json",json.dumps(manifest,indent=2))
    pairs = []
    for a in rows[1:]:
        m = a["model"]
        b = f"flux-{a['n']}"
        if m.startswith("flux-") or b not in hold:
            continue
        bs = next(r for r in rows if r["model"] == b)
        wins = sum(x["status"]=="ok" and (y["status"]!="ok" or x["worst"] < y["worst"])
                   for x,y in zip(hold[m],hold[b]))
        pairs.append(dict(model=m, flux=b, n=a["n"], nr=a["nr"], flux_nr=bs["nr"], error=a["error"],
                          flux_error=bs["error"], wins=wins, cases=len(hold[m]),
                          flux_error_ratio=(bs["error"]/a["error"] if bs["error"] is not None
                                            and a["error"] else None)))
    table(out/"matched.csv", pairs)
    fig, ax = plt.subplots(figsize=(8.5,5.3), layout="constrained")
    norm = Normalize(min(r["speed"] for r in valid)-0.01, max(r["speed"] for r in valid)+0.01)
    for label, marker in (("parent","s"),("drg","o"),("greedy","D"),("flux","^")):
        group = [r for r in valid if r["model"].split("-")[0] == label]
        if group:
            ax.scatter([r["n"] for r in group],[100*r["error"] for r in group],
                       c=[r["speed"] for r in group], marker=marker, norm=norm, cmap="viridis",
                       s=65, edgecolors="black", linewidths=.5, label=label)
    front = [r for r in valid if r["feasible_pareto"]]
    ax.scatter([r["n"] for r in front], [100*r["error"] for r in front],
               facecolors="none", edgecolors="#dd6328", s=140, linewidths=1.4, label="feasible frontier")
    ax.axhline(100*cfg["error"], color="#b44935", linestyle="--", linewidth=1)
    ax.set(yscale="symlog", xlabel="Retained species", ylabel="Worst hold-out error (%)",
           title="Accuracy, model size and ODE time on the frozen test grid")
    ax.set_yscale("symlog", linthresh=.001)
    ax.set_ylim(0, max(100*cfg["error"],max(100*r["error"] for r in valid))*1.7)
    from matplotlib.ticker import MaxNLocator
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    ax.text(.99,100*cfg["error"],f" {100*cfg['error']:g}% limit ",ha="right",va="bottom",
            transform=ax.get_yaxis_transform(),color="#a43829",fontsize=8)
    ax.grid(alpha=.2)
    ax.legend(loc="best", fontsize=8, ncols=2)
    fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap="viridis"), ax=ax, label="Median suite speedup (×)")
    fig.savefig(out/"pareto.png",dpi=180)
    plt.close(fig)
    feasible = [r for r in rows[1:] if r["ok"] and not r["model"].startswith("flux")]
    chosen = frozen["chosen"]
    if not any(r["model"]==chosen for r in feasible) and feasible:
        chosen = min(feasible, key=lambda r:(r["n"],r["error"]))["model"]
    if chosen == "parent" or not np.isfinite(worst(hold[chosen])):
        return
    detail = max(hold[chosen], key=lambda r:r["worst"])
    label = detail["case"]
    i = int(label[1:])-1
    with np.load(out/"truth"/(label+".npz")) as data:
        ref = dict(data)
    gas = ct.Solution(str(out/"models"/(chosen+".yaml")),transport_model=None)
    tr = simulate(gas,cfg,cfg["holdout"][i],float(ref["t"][-1]))
    np.savez_compressed(out/"overlay-reduced.npz", **tr)
    dump(out/"overlay.json", dict(model=chosen,case=label,**cfg["holdout"][i]))
    measurements = [("temperature","T")]
    measurements += [(k,s) for k,names in (("curve",cfg["curves"]),("peak",cfg["peaks"]),("end",cfg["products"]))
                     for s in names]
    fig, axes = plt.subplots(len(measurements),2,figsize=(10,2*len(measurements)),squeeze=False,
                             sharex="col",layout="constrained")
    for (kind,s), pair in zip(measurements, axes):
        for j, ax in enumerate(pair):
            for rec,style,color,tag in ((ref,"-","#163e58","parent"),(tr,"--","#df602e",chosen)):
                y = rec["T"] if kind=="temperature" else series(rec,s,kind)
                ax.plot(rec["t"]*1e3,y,style,color=color,lw=1.4,label=tag)
            if j==1:
                # Center zoom on main heat release (or conversion front for isothermal cases).
                signal = ref["T"] if cfg["energy"] and np.ptp(ref["T"])>1 else series(ref,cfg["curves"][0],"curve") if cfg["curves"] else ref["t"]
                lo, hi = signal.min()+.3*np.ptp(signal), signal.min()+.95*np.ptp(signal)
                where = np.flatnonzero((signal >= lo) & (signal <= hi))
                center = ref["tau"]
                left,right=(ref["t"][where[0]],ref["t"][where[-1]]) if len(where)>1 else (.98*center,1.02*center)
                pad=max(.25*(right-left),center*1e-5)
                ax.set_xlim(max(0,left-pad)*1e3,(right+pad)*1e3)
            ax.grid(alpha=.18)
        pair[0].set_ylabel("T (K)" if kind=="temperature" else f"{s} conversion" if kind=="curve" else f"{s} (kmol/m³)")
    axes[0,0].set_title("Full observation window")
    axes[0,1].set_title("Main reaction interval")
    axes[0,0].legend(fontsize=8)
    for ax in axes[-1]:
        ax.set_xlabel("Physical time (ms)")
    case=cfg["holdout"][i]
    condition=f"{case['T']:g} K, {case['P_atm']:g} atm"
    if "phi" in case:
        condition+=f", φ = {case['phi']:g}"
    fig.suptitle(f"{label}  |  {condition}  |  {chosen}")
    fig.savefig(out/"overlay.png",dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("output",type=Path)
    summarize(ap.parse_args().output)
