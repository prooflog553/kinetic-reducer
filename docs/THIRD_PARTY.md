# Third-party sources / 第三方来源

- GRI-Mech 3.0 is the natural-gas oxidation reference, obtained locally from the distributed [Cantera 3.2.0 `gri30.yaml`](https://cantera.org/3.2/examples/input/gri30.html). The source SHA-256 used for the reported run is recorded in the [research report](../REPORT.md).
- The hydrogen example uses the ideal-gas `ohmech` phase of Cantera's [`h2o2.yaml`](https://www.cantera.org/stable/examples/input/h2o2.html), an H₂/O₂ submechanism extracted from GRI-Mech 3.0 and modified to include nitrogen. Cantera's [YAML-to-Chemkin utility](https://cantera.org/stable/yaml/yaml2ck.html) exports the example files locally.
- The published benchmark tables and figures report numerical observations and performance measurements. The [reproduction guide](REPRODUCTION.md) generates the mechanism and other run files from a separately installed Cantera environment.
- DRGEP follows [Pepiot-Desjardins and Pitsch, 2008](https://doi.org/10.1016/j.combustflame.2007.10.020). [pyMARS](https://github.com/Niemeyer-Research-Group/pyMARS) is related prior software.
- Cantera, NumPy, Matplotlib and ruamel.yaml are separately installed dependencies under their respective terms.

完整 GRI-Mech 3.0、简化机理和氢氧 Chemkin 输入均可根据[复现指南](REPRODUCTION.md)在本地生成。归档表格及图展示使用这些输入得出的计算结果。
