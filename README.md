# Kinetic Reducer

### Smaller chemical mechanisms, with measurable control over accuracy.

Detailed chemical mechanisms can be expensive to integrate. But deleting species or reactions indiscriminately can destroy ignition timing and radical chemistry. **Kinetic Reducer** explores a practical alternative: build a smaller reaction network, measure what was lost, and validate the frozen model on conditions not used to select it.

[中文介绍](README.zh-CN.md) · [Research report](REPORT.md) · [Benchmark data](benchmark/) · [Reproduction & release notes](docs/REPRODUCTION.md)

## Results at a glance

| Mechanism | Species | Reactions | Worst holdout error | ODE speedup |
| --- | ---: | ---: | ---: | ---: |
| Full GRI-Mech 3.0 | 53 | 325 | Reference | 1.00× |
| Greedy-38 | 38 | 233 | 0.298% | 1.50× |
| **Greedy-36 (calibration-selected)** | **36** | **220** | **4.284%** | **1.71×** |
| Flux-36 baseline | 36 | 151 | 192.628% | 1.82× |

The 36-species candidate removes approximately **32% of species and 32% of reactions**, while satisfying the predefined 5% error criterion on 12 calibration and eight holdout conditions for six observables. The reference is the full numerical mechanism, not experimental ground truth.

![Error–speed–size trade-off across candidate mechanisms](benchmark/pareto.png)

*Accuracy, mechanism size and computational cost: the goal is a useful trade-off, not simply the smallest network.*

## How it works

1. Simulate the full mechanism across a specified operating grid.
2. Rank species using directed relation graph with error propagation (DRGEP).
3. Test greedy deletions against observable errors, rolling back unacceptable changes.
4. Freeze candidate mechanisms before evaluating independent holdout conditions.
5. Compare errors, ODE timings and a species-count-matched flux baseline.

![Full and reduced mechanism trajectories at the worst holdout condition](benchmark/overlay.png)

## Run the benchmark

Python 3.12 and Cantera 3.2.0 are the reference environment.

```sh
python -m venv .venv
# Activate it: . .venv/bin/activate (Linux/macOS) or .venv\Scripts\Activate.ps1 (PowerShell).
python -m pip install -r requirements.txt
python -m unittest discover -v
python reduce.py run --mechanism gri30.yaml --grid gri-grid.json --targets CH4,O2,OH,HO2,CO2,H2O --error 0.05 --output run-new
python diagnose.py run-new
```

The run writes the parent mechanism, frozen reduced YAMLs, trajectories and timing results into `run-new/`. To validate those same frozen candidates again, run `python reduce.py validate --output run-new`. This updates validation and timing outputs. See the [reproduction guide](docs/REPRODUCTION.md) for staged runs and the locally generated Chemkin example.

| Explore | Contents |
| --- | --- |
| [Research report](REPORT.md) | Methods, results, diagnostics and scientific limits |
| [Performance table](benchmark/performance.csv) | Model sizes, errors and timing comparisons |
| [Holdout records](benchmark/holdout.csv) | Per-condition, per-observable validation |
| [Implementation](reduce.py) | Candidate selection, rollback and frozen validation |
| [Third-party provenance](docs/THIRD_PARTY.md) | Mechanism sources and redistribution considerations |

## Scientific scope

The benchmark covers methane oxidation in a zero-dimensional, homogeneous, adiabatic constant-volume reactor. Timings are archived, hardware-specific ODE measurements, not end-to-end speed guarantees. The flux comparison is matched by species count, not reaction count. Some trajectories exceed the common nominal 300–3000 K thermodynamic range. Aqueous chemistry, flames, NOx and other fuels require separate validation.

DRGEP is established prior work ([Pepiot-Desjardins & Pitsch](https://doi.org/10.1016/j.combustflame.2007.10.020)); see also [pyMARS](https://github.com/Niemeyer-Research-Group/pyMARS). This project does not claim a novel reduction algorithm, a globally minimal mechanism or superiority to pyMARS. The preparation audit checked 37 frozen-file hashes and recomputed maxima from 280 stored holdout records; a fresh release-preparation run with Cantera 3.2.0 reproduced the 36-species holdout error (4.284%). Its ODE speedup was 1.35× under the rerun timing conditions.
Maintainer: `prooflog553`. See [research, AI assistance and reuse notes](NOTICE.md).
