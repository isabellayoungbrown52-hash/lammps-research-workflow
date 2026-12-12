---
name: lammps-research-workflow
description: Build, run, debug and continue LAMMPS molecular dynamics. Use for liquid water, crystalline solids, linear bead chains, interfaces, custom force fields, restart recovery, thermo logs and trajectory analysis including RDF, coordination, MSD, gyration, end-to-end distance, density, residence and hydrogen bonds. 适用于分子动力学建模、LAMMPS 运行与续算、晶体配位、聚合物构象、界面和轨迹分析。
---

# LAMMPS 分子动力学

先读项目约定，找到现有输入、拓扑、势文件、日志、轨迹和检查点。按用户要回答的问题选择下面一条路径。命令中的 `scripts/` 相对本 Skill 目录，执行时用脚本绝对路径，输出留在项目的新目录。

## 从现有进度继续

| 已经有什么 | 下一步 |
| --- | --- |
| 可用的轨迹 | 从输入确认单位、步长、周期方向与标记原子。用 `md.py audit-dump` 检查首尾步、帧间隔和 ID，然后按下表分析 |
| 正在运行的任务 | 查作业 ID、日志增长、末个完整步与计划终步，沿用原调度方式跟踪 |
| 已通过验证的内置算例 | `md.py resume <旧目录> --steps <新增步数> --out <新目录>`，再执行 `run`。用 `continuity` 和 `post_run0` 区分读回差值与约束初始化的影响 |
| 意外中断或已有输入 | 读[运行与恢复](references/execution.md)，从能读回的检查点恢复原有积分器和输出。按原终步执行 `run ... upto`，共享帧计一次 |
| 新模型 | 读[建模](references/modeling.md)，查力场出处、拓扑、边界和对照。内置模型用 `build`，自定义模型按项目输入和资源运行 |

## 按观测量选工具

| 要回答的问题 | 工具和输入 | 交付 |
| --- | --- | --- |
| 液体或晶体中有多少近邻 | `bulk.py`，三维周期固定正交盒，指定 `--type` 和 `--dt-fs` | `rdf.csv`，写明分箱、峰位、积分上限与配位数 |
| 粒子移动多快 | `bulk.py`，连续的周期像 `ix iy iz` | `msd.csv`，报告分量、时间起点数、漂移与可用线性区 |
| 线性链是否弯曲 | `chains.py`，full 拓扑、质量、键表和周期像 | `chains.csv` 和 `means.csv`，同时给回转半径和端到端距 |
| 壁边有多少粒子，停留多久 | `analyze.py`，平面位置、标记类型、步长与事件阈值 | 分层密度、逐粒子事件、暴露时间和删失生存曲线 |
| 溶剂是否更换 | `bridges.py`，按拓扑与最近像几何生成逐帧边表 | 各种路径的计数、分母和同一分子再次连接的比例 |

[分析说明](references/analysis.md)列出输入格式及多段拼接方法。[实算案例](references/examples.md)给出可执行命令和数量级。实际体系的参数与阈值从输入、力场文献和观测量确定。

## 执行与交付

需要计算时先运行 `python scripts/md.py doctor`。检查可执行文件、所需样式和项目资源。已有输入先核对 `include`、外部命令和输出位置。新体系从 `run 0` 和短积分检查初始力、约束、温度、能量与帧格式。典型调用如下。

```bash
python scripts/md.py build fcc --steps 2000 --stride 100 --out work/fcc
python scripts/md.py run work/fcc
python scripts/md.py verify work/fcc
python scripts/bulk.py work/fcc/traj.dump --type 1 --dt-fs 2 --bins 162 --out work/order
```

`run` 前台执行并自动核验。若 `numerics` 为 `review_warnings`，先从日志找到触发警告的步骤。失败时保留输入、首个错误及最后有效状态。只要求审查或分析时保持原计算不变。

先回答用户要测的量，附单位、原始样本量、使用窗口和独立重复。给出实际终步与时长，预热单列，再附输入、日志、轨迹、重启文件、结果表与复算命令。需要估计扩散系数、自由能或误差时，按[统计方法](references/05-inference.md)检查采样。
