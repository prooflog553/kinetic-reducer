"""Calibrate, freeze and evaluate homogeneous kinetic skeletons."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import platform
import sys
from time import perf_counter

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import cantera as ct
from cantera import ck2yaml
import numpy as np
from chemistry import Chemistry, graph_sample
from reactors import MissingEvent, errors, initialize, network, normalize, sample_indices, simulate

ROOT = Path(__file__).resolve().parent


def dump(path, obj):
    path.write_text(json.dumps(obj, indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def table(path, rows):
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def assess(gas, cfg, cases, refs, prefix, save=None):
    rows = []
    for i, (case, ref) in enumerate(zip(cases, refs, strict=True)):
        label = f"{prefix}{i+1:02}"
        try:
            tr = simulate(gas, cfg, case, ref["t"][-1])
            values = errors(cfg, ref, tr)
            rows.append(dict(case=label, status="ok", worst=max(values.values()),
                             metric=max(values, key=values.get), **values))
            if save:
                np.savez_compressed(save / (label + ".npz"), **tr)
        except (ct.CanteraError, RuntimeError) as exc:
            status = "no_event" if isinstance(exc, MissingEvent) else "solver_error"
            rows.append(dict(case=label, status=status, worst=None, metric=status, reason=str(exc)))
    return rows


def worst(rows):
    return max(row["worst"] if row["status"] == "ok" else np.inf for row in rows)


def full_reference(gas, cfg, cases, path, prefix):
    refs = []
    for i, case in enumerate(cases):
        ref = simulate(gas, cfg, case)
        np.savez_compressed(path / f"{prefix}{i+1:02}.npz", **ref)
        refs.append(ref)
    return refs


def load_source(args, out):
    src = args.mechanism
    if Path(src).suffix.lower() not in (".yaml", ".yml"):
        path = out / "converted.yaml"
        ck2yaml.convert(src, args.thermo, args.transport, phase_name=args.phase or "gas",
                        out_name=str(path), quiet=True)
        src = str(path)
    return ct.Solution(src, args.phase, transport_model=None)


def validate_case(cfg, case, gas):
    if not all(np.isfinite(case[k]) and case[k] > 0 for k in ("T", "P_atm")):
        raise ValueError(f"Expected positive temperature and absolute pressure: {case}")
    if not np.isfinite(case.get("end_s", 1)) or case.get("end_s", 1) <= 0:
        raise ValueError("end_s must be finite and positive")
    event = cfg["event"]
    needed = list(cfg["curves"])
    if "rise_K" in event:
        if not cfg["energy"] or not np.isfinite(event["rise_K"]) or event["rise_K"] <= 0:
            raise ValueError("A temperature-rise event requires energy on and a positive rise")
    else:
        if not 0 < event["conversion"] < 1:
            raise ValueError("Conversion event must be between zero and one")
        needed.append(event["species"])
    for s in needed:
        if gas[s].Y[0] <= 0:
            raise ValueError(f"Positive initial concentration required for conversion of {s}")


def prepare(args):
    out = args.output.resolve()
    if out.exists() and any(out.iterdir()):
        raise ValueError("Use an empty output directory to preserve existing runs")
    out.mkdir(parents=True, exist_ok=True)
    models, truth = out / "models", out / "truth"
    models.mkdir()
    truth.mkdir()
    cfg = read(args.grid)
    if args.targets:
        cfg["targets"] = [name.strip() for name in args.targets.split(",") if name.strip()]
    for key in ("calibration", "holdout"):
        cfg[key] = [normalize(row) for row in cfg[key]]
        if not cfg[key]:
            raise ValueError("Both grids must contain conditions")
    if not 0 < args.error < 1 or args.repeats < 1:
        raise ValueError("Specify a fractional error in (0,1) and positive repeats")
    if not np.isfinite(cfg["max_time_s"]) or cfg["max_time_s"] <= 0 or cfg.get("end_tau",4) < 1:
        raise ValueError("Specify positive max_time_s and end_tau >= 1")
    cfg.update(error=args.error, repeats=args.repeats)
    gas = load_source(args, out)
    gas.write_yaml(str(out / "parent.yaml"), precision=17)
    chem = Chemistry(gas)
    protected = set(cfg["targets"] + cfg["curves"] + cfg["peaks"] + cfg["products"])
    if "species" in cfg["event"]:
        protected.add(cfg["event"]["species"])
    # Reject duplicated physical initial states even when equivalent feed syntax differs.
    signatures = set()
    for split in ("calibration", "holdout"):
        for case in cfg[split]:
            initialize(gas, cfg, case)
            validate_case(cfg, case, gas)
            key = (round(gas.T, 8), round(gas.P, 5), *gas.X.round(13))
            if key in signatures:
                raise ValueError(f"Repeated initial state: {case}")
            signatures.add(key)
            feed = {s for s, x in zip(chem.names, gas.X) if x > 0}
            if split == "calibration":
                protected.update(feed)
            elif not feed <= protected:
                raise ValueError("Declare hold-out-only feed species as targets")
    if not protected <= set(chem.names):
        raise ValueError(f"Unknown species {protected - set(chem.names)}")
    if not cfg["targets"]:
        raise ValueError("At least one graph target is required")
    dump(out / "protocol.json", cfg)
    cases = cfg["calibration"]
    refs = full_reference(gas, cfg, cases, truth, "C")
    roots = [gas.species_index(s) for s in cfg["targets"]]
    scores, flux = np.zeros(gas.n_species), np.zeros(gas.n_reactions)
    n_samples = 0
    for ref in refs:
        for i in sample_indices(ref):
            gas.TPY = ref["T"][i], ref["P"][i], ref["Y"][i]
            rates = gas.net_rates_of_progress
            flux = np.maximum(flux, abs(rates))
            scores = np.maximum(scores, graph_sample(chem, rates, roots))
            n_samples += 1
    table(out / "drgep.csv", [dict(species=s, score=w, protected=s in protected)
                              for s, w in zip(chem.names, scores)])
    table(out / "flux.csv", [dict(index=i, equation=r.equation, max_abs_net=q)
                             for i, (r, q) in enumerate(zip(chem.reactions, flux))])
    optional = sorted(set(chem.names) - protected, key=lambda s: (scores[gas.species_index(s)], s))
    history, candidates, cache = [], {}, {}
    invalid = {}

    def evaluate(keep):
        key = frozenset(keep)
        if key not in cache:
            try:
                candidate, _ = chem.extract(keep)
            except (ct.CanteraError, ValueError) as exc:
                reason = str(exc).split("|  Line |",1)[0].strip()
                invalid[",".join(sorted(keep))] = reason
                rows = [dict(case=f"C{i+1:02}",status="invalid_subnetwork",worst=None,
                             metric="invalid_subnetwork",reason=reason) for i in range(len(cases))]
            else:
                rows = assess(candidate, cfg, cases, refs, "C")
            cache[key] = rows
        return cache[key]

    def archive(name, keep, rows, ids=None):
        sub, ids = chem.extract(keep, ids)
        path = models / (name + ".yaml")
        sub.write_yaml(str(path), precision=17)
        # Serialized artifact is part of acceptance.
        from chemistry import check_chemistry
        check_chemistry(gas, ct.Solution(str(path), transport_model=None), ids)
        candidates[name] = dict(n=sub.n_species, nr=sub.n_reactions, sha256=sha(path),
                                ids=ids, calibration=rows)

    def audit(stage, keep, rows, species="", accepted=False):
        row = max(rows, key=lambda r: np.inf if r["worst"] is None else r["worst"])
        history.append(dict(stage=stage, n=len(keep), species=species, retained_trial=accepted,
                            case=row["case"], metric=row["metric"], worst=row["worst"]))

    # Sweep nested DRGEP ranks. Report the first two calibration failures as stress models.
    full = set(chem.names)
    accepted = full
    rejects = 0
    counts = sorted(set(range(1,len(optional)+1,2)) | {len(optional)}) if optional else []
    for count in counts:
        keep = full - set(optional[:count])
        rows = evaluate(keep)
        ok = worst(rows) <= args.error
        audit("DRGEP", keep, rows, accepted=ok)
        if (ok or rejects < 2) and rows[0]["status"] != "invalid_subnetwork":
            archive(f"drg-{len(keep)}", keep, rows)
        if ok:
            accepted = keep
        else:
            rejects += 1
        if rejects >= 2:
            break
    # Screen the lower two thirds of remaining optional species on the same anchor.
    edge = [s for s in optional if s in accepted]
    edge = edge[:int(np.ceil(2 * len(edge) / 3))]
    ranking = []
    for s in edge:
        trial = accepted - {s}
        rows = evaluate(trial)
        audit("sensitivity", trial, rows, s)
        ranking.append((worst(rows), s))
    for _, s in sorted(ranking):
        trial = accepted - {s}
        rows = evaluate(trial)
        ok = worst(rows) <= args.error
        audit("greedy", trial, rows, s, ok)
        if ok:
            accepted = trial
            archive(f"greedy-{len(trial)}", trial, rows)
    table(out / "calibration-decisions.csv", history)
    passed = [m for m, v in candidates.items() if worst(v["calibration"]) <= args.error]
    pick = min(passed, key=lambda m: (candidates[m]["n"], worst(candidates[m]["calibration"])),
               default="parent")
    ns = {v["n"] for v in candidates.values()}
    # Pure reaction-flux threshold. Retain all above threshold, plus mandatory species.
    # Use the lowest obtainable threshold for each exact count; never pad a mismatch.
    order = np.argsort(-flux, kind="stable")
    keep = protected.copy()
    matches = {}
    for pos, i in enumerate(order):
        keep.update(chem.participants[i])
        if (pos+1 == len(order) or flux[order[pos+1]] < flux[i]) and len(keep) in ns:
            matches[len(keep)] = (keep.copy(), sorted(order[:pos+1].tolist()))
    for n, (keep, ids) in sorted(matches.items()):
        name = f"flux-{n}"
        try:
            sub, _ = chem.extract(keep, ids)
        except (ct.CanteraError, ValueError) as exc:
            invalid[name] = str(exc).split("|  Line |",1)[0].strip()
            continue
        archive(name, keep, assess(sub, cfg, cases, refs, "C"), ids)
        candidates[name]["threshold"] = float(min(flux[ids]))
    dump(out / "frozen.json", dict(chosen=pick, graph_samples=n_samples,
         parent_sha256=sha(out/"parent.yaml"), protocol_sha256=sha(out/"protocol.json"),
         unmatched_counts=sorted(ns-set(matches)), models=candidates,
         invalid_subnetworks=invalid,
         python=sys.version, cantera=ct.__version__, numpy=np.__version__, platform=platform.platform()))
    print(f"Frozen {len(candidates)} candidates; calibration selection = {pick}", flush=True)


def validate(out):
    frozen = read(out / "frozen.json")
    cfg = read(out / "protocol.json")
    paths = {"parent": out / "parent.yaml", **{m: out/"models"/(m+".yaml") for m in frozen["models"]}}
    if sha(out/"protocol.json") != frozen["protocol_sha256"]:
        raise ValueError("Protocol changed since freeze")
    for name, path in paths.items():
        expected = frozen["parent_sha256"] if name == "parent" else frozen["models"][name]["sha256"]
        if sha(path) != expected:
            raise ValueError(f"Frozen artifact changed: {name}")
    gases = {k: ct.Solution(str(v), transport_model=None) for k, v in paths.items()}
    cases = cfg["holdout"]
    refs = full_reference(gases["parent"], cfg, cases, out/"truth", "H")
    evaluations = {}
    for m in frozen["models"]:
        evaluations[m] = assess(gases[m], cfg, cases, refs, "H")
    dump(out/"holdout.json", evaluations)
    table(out/"holdout.csv", [dict(model=m, **r) for m, rows in evaluations.items() for r in rows])
    # Interleave complete holdout suites in seeded random order, single process.
    # Failed or nonigniting suites have no comparable acceleration.
    valid = ["parent"] + [m for m, rows in evaluations.items() if np.isfinite(worst(rows))]
    rng = np.random.default_rng(841)
    timings = []
    for rep in range(-1, cfg["repeats"]):
        for m in rng.permutation(valid):
            for i, (case, ref) in enumerate(zip(cases, refs)):
                reactor, net = network(gases[m], cfg, case)
                start = perf_counter()
                net.advance(float(ref["t"][-1]))
                elapsed = perf_counter()-start
                if rep >= 0:
                    timings.append(dict(rep=rep, model=m, case=f"H{i+1:02}", seconds=elapsed,
                                        steps=net.solver_stats["steps"]))
    table(out/"timings.csv", timings)
    print("Holdout evaluation and interleaved timing complete.", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("action", choices=["run","calibrate","validate"])
    ap.add_argument("--mechanism", default="gri30.yaml")
    ap.add_argument("--phase", default="")
    ap.add_argument("--thermo", help="Chemkin thermodynamic database")
    ap.add_argument("--transport", help="Chemkin transport database")
    ap.add_argument("--grid", type=Path, default=ROOT/"gri-grid.json")
    ap.add_argument("--targets", help="comma-separated DRGEP roots")
    ap.add_argument("--error", type=float, default=0.05, help="fractional calibration limit")
    ap.add_argument("--repeats", type=int, default=5)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    if args.action in ("calibrate", "run"):
        prepare(args)
    if args.action in ("validate", "run"):
        validate(args.output.resolve())
        from results_view import summarize
        summarize(args.output.resolve())


if __name__ == "__main__":
    main()
