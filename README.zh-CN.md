# Kinetic Reducer｜化学反应机理降维

**能不能在少算三分之一反应物种的同时，仍然保住关键化学过程的预测精度？**

详细化学反应机理往往包含大量物种和反应，直接计算的成本较高，但随意删减又容易破坏点火延迟、自由基浓度等重要预测。这个项目利用 DRGEP 图传播、逐步试删、误差回退和独立工况验证，探索计算效率与预测精度之间的平衡。

[English](README.md) · [完整科研报告](REPORT.md) · [基准数据](benchmark/)

## 核心成果

| 方案 | 物种数 | 反应数 | 留出工况最大误差 | ODE 求解加速 |
| --- | ---: | ---: | ---: | ---: |
| 完整 GRI-Mech 3.0 | 53 | 325 | 参照 | 1.00 倍 |
| Greedy-38 | 38 | 233 | 0.298% | 1.50 倍 |
| **Greedy-36** | **36** | **220** | **4.284%** | **1.71 倍** |
| Flux-36 通量基线 | 36 | 151 | 192.628% | 1.82 倍 |

36 物种候选在预设的 12 个校准工况、8 个留出工况和 6 项观测指标下满足 5% 误差要求。相较完整机理，物种和反应数均减少约三分之一。

![精度、规模与速度的权衡](benchmark/pareto.png)

![最坏留出工况的轨迹对比](benchmark/overlay.png)

这里的误差相对于完整机理数值结果，并非实验真值；加速倍数为归档硬件上的 ODE 求解计时。当前基准只针对零维均相甲烷氧化，不代表已验证水相反应，也不宣称提出全新的降维算法。公开基准目录保存归档表格和图。完整机理、简化 YAML 和原始轨迹可用 Cantera 在本地生成。

## 使用与复现

使用 Python 3.12 创建并激活虚拟环境，安装依赖后在项目根目录运行：

```sh
python -m pip install -r requirements.txt
python -m unittest discover -v
python reduce.py run --mechanism gri30.yaml --grid gri-grid.json --targets CH4,O2,OH,HO2,CO2,H2O --error 0.05 --output run-new
python diagnose.py run-new
```

已有非空输出目录会被保护。冻结文件生成后，可用 `python reduce.py validate --output run-new` 重新盲测与计时。单独重画图可运行 `python results_view.py run-new`。[复现指南](docs/REPRODUCTION.md)包含分步命令及从 Cantera 环境导出氢氧 Chemkin 文件的方法。

## 替换机理与目标

- YAML 用 `--mechanism 路径.yaml`，多相文件可用 `--phase 相名` 选出一个独立的均相体相。程序沿用该相的热力学和动力学模型。气相 Chemkin 用 `--mechanism chem.inp --thermo therm.dat`；内嵌热力学数据时可省略 `--thermo`，有需要可传 `--transport tran.dat`。转换后的 YAML 留在结果目录。
- 一并替换网格的组分、观测量及特征事件。根物种由 `--targets` 或 JSON 的 `targets` 指定，根物种、进料、观测物种及转化事件物种均受保护。独立盲测才出现的进料需显式声明为保护目标。`curves` 是有正初始质量分数的反应物，`peaks`、`products` 使用 kmol/m³。误差限为小数。
- `reactor` 可取 `volume` 或 `pressure`。`energy: true` 使用绝热能量方程，`false` 使用等温反应器。工况可以是 `[温度K, 压力atm, 当量比]`，也可以是带 `T`、`P_atm`、`X` 的对象，`X` 使用 Cantera 的摩尔组成表示。显式组成无需设置 fuel/oxidizer。气相氧化之外可用 `"event": {"species":"A","conversion":0.2}` 将特征时间定义为 A 首次转化 20% 的时刻。A 应替换成机理中的实际反应物。
- `max_time_s` 为完整机理寻找特征事件的上限，`end_tau` 给出后续观测窗的倍数，工况可用 `end_s` 规定固定物理终点。需要自定义容差时使用 `rtol` 和 `atol`。曲线归一化和热力学检查详见报告。
- 当前求解接口适用于 Cantera 能由单个封闭均相反应器推进的网络。气液界面、电极耦合、外部光解速率和流入流出需要相应反应器适配器。水相应用需提供具有正确溶液热力学、活度及反应速率单位的真实机理，并重新标定、验收。

## 本地生成文件与复核


|文件|用途|
|---|---|
|`parent.yaml`、`models/*.yaml`|完整相快照与每个候选。可用 `ct.Solution(路径)` 加载|
|`protocol.json`、`frozen.json`|网格、观测协议、软件版本、校准预选、每个文件的哈希与原反应零基索引|
|`truth/*.npz`、`truth-observables.csv`|完整工况的原生步轨迹及观测量。数组含秒、K、Pa、kg/m³、质量分数、分子量和物种顺序|
|`drgep.csv`、`flux.csv`、`calibration-decisions.csv`|图权重、最大反应通量、单物种敏感度与逐步回退记录|
|`holdout.csv`、`matched.csv`|盲测逐点逐指标误差、求解状态与同规模比较。误差字段为比例|
|`timings.csv`、`performance.csv`、`pareto.csv`|原始分次分工况时间、所有候选和合格非支配集。CSV 中的空数值表示对应量未定义|
|`overlay.json`、`overlay-reduced.npz`|叠图采用的工况与简化轨迹。首选校准预选机理；若其盲测超限，图展示通过双网格的最小候选并保留原预选记录|
|`diagnosis.json`、`channel-knockouts.csv`、`refinement.csv`|加回物种、逐通道关闭与收紧十倍容差的独立复算|

在 `chemistry.py` 中实现化学闭合、热力学检查和路径传播，在 `reactors.py` 中实现工况与误差，在 `reduce.py` 中实现有回退的选择、通量基线和冻结协议。每次实验的候选前沿只覆盖实际生成并测量的机理。

[第三方机理来源及引用](docs/THIRD_PARTY.md)

项目维护者为 `prooflog553`。[科研展示、AI 辅助与再使用说明](NOTICE.md)。
