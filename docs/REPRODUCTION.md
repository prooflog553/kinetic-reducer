# Reproduce the benchmark / 复现基准

Use Python 3.12 and install the dependencies from `requirements.txt` into an activated virtual environment. Cantera 3.2.0 supplies the input `gri30.yaml`. Run these commands in the repository root and choose a new output directory if `run-new` already exists.

```sh
python -m venv .venv
# Activate it for your shell before continuing.
python -m pip install -r requirements.txt
python -m unittest discover -v
python reduce.py run --mechanism gri30.yaml --grid gri-grid.json --targets CH4,O2,OH,HO2,CO2,H2O --error 0.05 --output run-new
python diagnose.py run-new
```

The output includes `parent.yaml`, `models/*.yaml`, `frozen.json` and the calibration and holdout trajectories. Candidate filenames match the model identifiers in the [archived performance table](../benchmark/performance.csv). ODE timings depend on hardware and scheduling.

To separate model selection and holdout evaluation, replace `run` in the benchmark command with `calibrate`, then run `python reduce.py validate --output run-new`. The validation command verifies hashes and updates the holdout results and timing files in place. Use `python results_view.py run-new` to redraw the plots from the generated output.

在项目根目录运行上述命令。完整机理和候选 YAML 由已安装的 Cantera 环境及校准流程在本地生成。候选文件名对应性能表中的 model 标识。把 `run` 改成 `calibrate` 可先冻结候选，随后用 `validate` 核验哈希并重新验证。归档的求解时间用于说明当时的测量结果。

## Chemkin hydrogen example / 氢氧 Chemkin 示例

Export the ideal-gas `ohmech` phase from Cantera's distributed `h2o2.yaml` into a fresh directory, then run the included fixed-composition, isothermal constant-pressure example.

```sh
mkdir chemkin-input
python -m cantera.yaml2ck h2o2.yaml --phase-name ohmech --mechanism chemkin-input/real-h2.inp --thermo chemkin-input/real-h2.therm
python reduce.py run --mechanism chemkin-input/real-h2.inp --thermo chemkin-input/real-h2.therm --grid examples/chemkin-h2/h2-grid.json --repeats 1 --output h2-check
```

从已安装的 Cantera 把 `ohmech` 相导出到新目录。示例核验气相 Chemkin、显式进料、等温恒压及转化率事件。源文件及机制出处见[第三方资料说明](THIRD_PARTY.md)。
