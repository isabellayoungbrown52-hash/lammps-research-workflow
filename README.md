# LAMMPS Research Workflow

让 Agent 在本机搭模型、跑 LAMMPS、从检查点续算，再把轨迹变成带单位的结果表。已有输入、日志或轨迹也可以直接交给它。

[English](README.en.md) · [下载 Skill](https://github.com/isabellayoungbrown52-hash/lammps-research-workflow/releases/latest/download/lammps-research-workflow.zip) · [Agent 指令](SKILL.md) · [四个实算案例](references/examples.md) · [中文视频](https://isabellayoungbrown52-hash.github.io/lammps-research-workflow/#movie) · [交互实验](https://isabellayoungbrown52-hash.github.io/lammps-research-workflow/)

[![水盒、面心立方晶体、线性珠簧链和限域流体的轨迹快照与实算曲线](assets/models.png)](references/examples.md)

## 从一句话开始

> 用 $lammps-research-workflow 建一个含 864 个粒子的面心立方晶体，在 40 K 下热化，再采样 4 ps。算出径向分布，找第一层近邻。把晶格常数推算的距离和轨迹里读到的峰位放在一起。

这次实算用 5.40 Å 的晶格常数，理想最近邻间距为 **3.82 Å**。轨迹的首峰落在 3.7–3.8 Å 这一格。把半径累加到第一处谷底附近的 4.6 Å，每个中心平均有 **12.00 个近邻**。用峰的位置读距离，用累计配位数读邻居数。[查看输入和计算过程](references/examples.md#fcc)

## 安装

在 Codex 的终端执行以下命令，或把[轻量包](https://github.com/isabellayoungbrown52-hash/lammps-research-workflow/releases/latest/download/lammps-research-workflow.zip)解压到 skills 目录。安装后应能看到 `lammps-research-workflow/SKILL.md`。其他支持 Agent Skills 的客户端可使用各自的技能目录。

```bash
git clone https://github.com/isabellayoungbrown52-hash/lammps-research-workflow.git "$HOME/.codex/skills/lammps-research-workflow"
```

分析随包轨迹只需 Python 3.10+。新计算需要 [LAMMPS](https://docs.lammps.org/Install.html)，将 `lmp` 加入 PATH 或设置 `LAMMPS_EXE`。下面的命令从仓库根目录执行，输出写入新目录。

| 要做的事 | 命令 | 先看哪个结果 |
| --- | --- | --- |
| 直接分析随包轨迹 | `python scripts/analyze.py --out results` | `results/events.csv` 中的 3 号粒子 |
| 检查本机计算环境 | `python scripts/md.py doctor` | 可执行文件、版本、可用样式 |
| 跑水盒并续算 | `python scripts/demo.py --out run/water` | `run/water/report.svg` |
| 复算下图四个案例 | `python scripts/gallery.py --out run/gallery` | [数值表与重画命令](references/examples.md) |

## 给 Agent 的任务

| 场景 | 可以直接接在 `$lammps-research-workflow` 后面的话 |
| --- | --- |
| 液体 | 建 216 个 SPC/E 水分子，300 K。检查约束，给出氧氧径向分布和氧的均方位移。选一个时间延迟，说明平均了多少个起点。 |
| 线性短链 | 建 36 条六珠链，从直链开始跑 4 ps。分别给出每条链的回转半径、端到端距和全体均值，找到末帧首尾最近的那一条。 |
| 固液界面 | 读取随包狭缝轨迹。找出 3 号粒子离开近壁层的时刻，解释它为什么只完成了一次界面访问。 |
| 已有项目 | 查看当前目录的输入、日志和 restart。查清实际终步，接续剩余步数，比较交界处的坐标与速度，合并统计时共享帧只计一次。 |

![水的氧氧径向分布、晶体配位、短链回转半径和狭缝数密度](assets/observables.png)

A 和 B 用同一种算法。水的远处曲线逐渐接近 1，晶体在更远处仍有一系列峰。C 记录直链开始弯曲的过程。D 的两个高峰显示，粒子更常出现在两面墙附近。[从坐标到曲线](references/examples.md)给出分箱、归一化和逐步复算方法。

## 运行时会留下什么

![水盒实算轨迹，1 ps 处读回检查点并续算 0.2 ps](assets/water-run.gif)

水盒的首段采样 1 ps，橙色部分从检查点继续 0.2 ps。`demo.py` 读回每个原子的位置和速度，比较重启前后的差值。结构和位移曲线使用首段的 101 帧。

- [建模](references/modeling.md)生成 `run.in`、需要的拓扑和记录参数的 `case.json`。四个内置模型可直接运行。其他体系可接入已有力场、拓扑和输入文件。
- [运行与续算](references/execution.md)保存 `native.log`、`traj.dump`、`final.restart` 和 `verified.json`，可按终步与文件校验值复查。
- [轨迹分析](references/analysis.md)输出逐帧、逐链或逐事件的 CSV 和汇总 JSON。每种分析都列出所需轨迹列、周期边界和时间单位。

## 跟着 3 号粒子看一遍

[![粒子高度曲线，上下拖动时间轴可查看两次离开](docs/trajectory.png)](https://isabellayoungbrown52-hash.github.io/lammps-research-workflow/)

3 号粒子在 4.50 和 10.50 ps 两次离开近壁层，直到 17.60 ps 才走出更宽的界面区。打开[交互轨迹](https://isabellayoungbrown52-hash.github.io/lammps-research-workflow/)，把核心层上限从 4.5 Å 调成 4.0 Å，看看为什么离开次数少了，单位时间内的离开频次却升高了。

[六课图文教程](references/tutorial.md) · [中文视频 · 2 分 24 秒](https://isabellayoungbrown52-hash.github.io/lammps-research-workflow/#movie) · [字幕](docs/lesson.srt) · [含视频的完整包](https://github.com/isabellayoungbrown52-hash/lammps-research-workflow/archive/refs/heads/main.zip)
