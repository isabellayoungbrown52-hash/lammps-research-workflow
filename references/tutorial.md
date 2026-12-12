# 分子动力学实操

[四个模型的实算与读图](examples.md)　·　[Agent 执行入口](../SKILL.md)　·　[模型参数](modeling.md)　·　[轨迹分析](analysis.md)

[![液体、晶体、短链与狭缝的实算构型及曲线](../assets/models.png)](examples.md)

要从液体结构、晶体配位或短链构象入手，可以先跑[四个小实验](examples.md)。下面六课围绕一条狭缝轨迹展开，适合练习如何从粒子坐标定义事件。

## 沿一条轨迹追踪粒子

**为什么同一个粒子离开了两次，却只算一次界面访问？** 跟随 3 号粒子的 20 ps 轨迹，从牛顿方程走到可以逐帧复查的分子事件。

[打开交互实验](https://isabellayoungbrown52-hash.github.io/lammps-research-workflow/)　·　[观看中文视频 · 2 分 24 秒](https://isabellayoungbrown52-hash.github.io/lammps-research-workflow/#movie)　·　[第一课](01-model.md)　·　[安装用的 SKILL.md](../SKILL.md)　·　[下载完整包](https://github.com/isabellayoungbrown52-hash/lammps-research-workflow/archive/refs/heads/main.zip)

[![3 号粒子的 x–z 投影和高度曲线，两次离开核心层，一次界面访问](../docs/trajectory.png)](https://isabellayoungbrown52-hash.github.io/lammps-research-workflow/)

在 4.50 ps 和 10.50 ps，粒子先后两次从贴壁区走到 6 Å 以外。直到 17.60 ps，它才首次走到 10 Å 以外。两只计数器问的是不同的问题。**看局部交换，数离开。看一次界面访问有多久，量进入到远离之间的时间**。

## 选一个起点

- **先看现象**。打开[交互实验](https://isabellayoungbrown52-hash.github.io/lammps-research-workflow/)，点两个橙色时刻，看看访问是否已经结束。再把核心层上限从 4.5 Å 改成 4 Å，留意离开次数和频次如何变化。也可以下载后离线打开 `docs/index.html`。
- **自己算一次**。用 Python 3.10+ 直接读随包轨迹。无需安装 LAMMPS 或第三方 Python 包。
- **从零运行**。有 LAMMPS 的读者从[第二课](02-run.md)开始，拿[完整输入](../examples/slit.in)重新建盒、热化、检查能量并输出轨迹。
- **处理自己的体系**。先查[文件要求与分析边界](06-workbench.md)，或把本仓库作为 Agent Skill 使用。

```bash
git clone https://github.com/isabellayoungbrown52-hash/lammps-research-workflow.git
cd lammps-research-workflow
python scripts/analyze.py --out results
python scripts/bridges.py
python -m unittest discover -s tests -v
```

`results/` 里有分箱密度、逐粒子事件、生存曲线和汇总。重跑时请换一个输出目录。随包轨迹应得到下列结果。

| 你要核对的量 | 结果 | 去哪里找 |
| --- | ---: | --- |
| 轨迹长度 | 401 帧，180 个粒子，20 ps | `summary.json` |
| 3 号粒子的访问 | 0.80–17.60 ps | `events.csv` |
| 全部粒子的核心层离开 | 47 次 / 465.40 粒子·ps | `summary.json` |
| 纳入驻留分析的访问 | 18 次结束，32 次右删失 | `km.csv` |
| 截至 10 ps 的限制平均驻留时间 | 8.84 ps | `summary.json` |

## 六课图文教程

| 课程 | 核心问题 | 动手验证 |
| --- | --- | --- |
| [01　力场与对照](01-model.md) | 势能最低处的粒子为什么还能动 | 手算速度 Verlet 的一个时间步 |
| [02　LAMMPS 实验](02-run.md) | 墙、热浴和时间步分别控制什么 | 生成轨迹，读日志，复核周期边界 |
| [03　占据、离开与驻留](03-events.md) | 为什么离开次数变少，频次反而上升 | 改阈值，重算暴露和删失生存曲线 |
| [04　氢键与水桥](04-bridges.md) | 两端都有水桥，中间是否断过 | 用七帧氢键图追踪水的身份 |
| [05　从轨迹估计物性](05-inference.md) | 密度如何换成自由能，怎样挑选扩散拟合区间 | 检查伞形采样重叠、参考区和时间相关性 |
| [06　迁移到自己的数据](06-workbench.md) | 哪些列能安全复用，哪些情况要改算法 | 反查原始帧、复画图、定位异常 |

### 追踪溶剂分子的身份

两帧里都能看到溶剂搭桥。把参与连接的分子编号写下来，就能发现中间换过一颗水。下图来自单独构造的七帧边表。用 `python scripts/bridges.py` 可逐项复核。

![用水的永久编号区分连接再现和同一水持续连接](../assets/water.png)

网页和视频使用 [Lennard–Jones 狭缝输入](../examples/slit.in)生成的 20 ps 轨迹。要在本机重画图，可按[图件复现步骤](06-workbench.md)操作。
