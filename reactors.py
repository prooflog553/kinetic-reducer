"""Adiabatic or isothermal homogeneous batch reactors, native-step trajectories."""
import cantera as ct
import numpy as np


def normalize(row):
    if isinstance(row, list):
        t, p, phi = row
        return {"T": t, "P_atm": p, "phi": phi}
    return dict(row)


def initialize(gas, cfg, case):
    gas.TP = case["T"], case["P_atm"] * ct.one_atm
    if "X" in case:
        gas.TPX = gas.T, gas.P, case["X"]
    else:
        gas.set_equivalence_ratio(case["phi"], cfg["fuel"], cfg["oxidizer"])


def network(gas, cfg, case):
    initialize(gas, cfg, case)
    ideal = gas.thermo_model == "ideal-gas"
    if cfg["reactor"] == "volume":
        cls = ct.IdealGasReactor if ideal else ct.Reactor
    elif cfg["reactor"] == "pressure":
        cls = ct.IdealGasConstPressureReactor if ideal else ct.ConstPressureReactor
    else:
        raise ValueError("reactor must be pressure or volume")
    reactor = cls(gas, energy="on" if cfg["energy"] else "off", clone=False)
    net = ct.ReactorNet([reactor])
    net.rtol, net.atol = cfg.get("rtol", 1e-9), cfg.get("atol", 1e-16)
    net.max_steps = 200000
    net.initialize()
    return reactor, net


def event_value(event, temp, y, names, initial_t, initial_y):
    if "rise_K" in event:
        return temp - initial_t - event["rise_K"]
    i = names.index(event["species"])
    return (1 - y[i] / initial_y[i]) - event["conversion"]


def simulate(gas, cfg, case, end=None):
    reactor, net = network(gas, cfg, case)
    event = cfg["event"]
    times, temps, pressures, densities, ys = [0.], [gas.T], [gas.P], [gas.density], [gas.Y]
    fixed = end is not None or "end_s" in case
    limit = end if end is not None else case.get("end_s", cfg["max_time_s"])
    tau = None
    prev = event_value(event, gas.T, ys[0], gas.species_names, temps[0], ys[0])
    names = gas.species_names
    while times[-1] < limit:
        if len(times) > 200000:
            raise RuntimeError("Step budget exhausted")
        t = net.step()
        y, temp, p, density = gas.Y, reactor.T, gas.P, gas.density
        if t > limit:
            f = (limit - times[-1]) / (t - times[-1])
            t, y = limit, ys[-1] + f * (y - ys[-1])
            temp = temps[-1] + f * (temp - temps[-1])
            p = pressures[-1] + f * (p - pressures[-1])
            density = densities[-1] + f * (density - densities[-1])
        value = event_value(event, temp, y, names, temps[0], ys[0])
        if tau is None and prev < 0 <= value:
            tau = t - value / (value - prev) * (t - times[-1])
            if not fixed:
                limit = min(limit, max(t, cfg.get("end_tau", 4) * tau))
        times.append(t)
        temps.append(temp)
        pressures.append(p)
        densities.append(density)
        ys.append(y)
        prev = value
    if tau is None:
        raise MissingEvent(f"Event absent by {limit:.8g} s")
    return dict(t=np.array(times), T=np.array(temps), P=np.array(pressures),
                rho=np.array(densities), Y=np.array(ys), tau=tau,
                species=np.array(names), mw=gas.molecular_weights)


class MissingEvent(RuntimeError):
    pass


def series(tr, name, kind):
    i = list(tr["species"]).index(name)
    y = tr["Y"][:, i]
    if kind == "curve":
        if y[0] <= 0:
            raise ValueError(f"Conversion requires positive initial {name}")
        return 1 - y / y[0]
    return tr["rho"] * y / tr["mw"][i]


def errors(cfg, ref, tr):
    result = {"tau": abs(tr["tau"] / ref["tau"] - 1)}
    for s in cfg["curves"]:
        a, b = series(ref, s, "curve"), series(tr, s, "curve")
        # Piecewise linear curves have maximal separation at a knot of either.
        d1 = np.max(np.abs(a - np.interp(ref["t"], tr["t"], b)))
        d2 = np.max(np.abs(b - np.interp(tr["t"], ref["t"], a)))
        result["curve_" + s] = max(d1, d2) / max(np.max(np.abs(a)), 1e-30)
    for kind, names in (("peak", cfg["peaks"]), ("end", cfg["products"])):
        for s in names:
            a, b = series(ref, s, kind), series(tr, s, kind)
            u, v = (a.max(), b.max()) if kind == "peak" else (a[-1], b[-1])
            result[kind + "_" + s] = abs(v - u) / max(abs(u), 1e-30)
    if not np.all(np.isfinite(list(result.values()))):
        raise RuntimeError("Nonfinite observable")
    return result


def sample_indices(tr):
    size = len(tr["t"])
    # Native step quantiles cover the narrow ignition layer. Log time adds induction.
    times = np.geomspace(max(tr["t"][1], 1e-30), tr["t"][-1], 48)
    return np.unique(np.r_[np.linspace(0, size - 1, 96).astype(int),
                           np.searchsorted(tr["t"], times).clip(0, size - 1)])
