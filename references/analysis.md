# 按轨迹选择分析程序

脚本在算例目录之外运行时，用绝对路径指向脚本和数据。只读取已有文件即可完成下列操作。

## 先核验数据

```bash
python scripts/md.py audit-data model.data --style full
python scripts/md.py audit-dump examples/slit.dump.gz --start 0 --end 10000 --stride 25 --atoms 180
```

`audit-data` 接受常规 LAMMPS atomic 或 full 格式，检查原子编号、类型计数、full 的电荷和、键角等条目总数与引用。不会判定力场参数来源或化学合理性。`audit-dump` 接受文本或 gzip 压缩的固定正交 pp pp pp / pp pp ff custom dump，坐标用真实长度值。指定预期步数可以捕获完整帧缺失在首尾的情况。若未知时间单位，从原输入恢复，不能默认 1 fs。

## 体相水或小型周期盒

```bash
python scripts/bulk.py run/water/traj.dump --type 1 --dt-fs 1 --skip-frames 0 --bins 100 --max-lag 5 --out run/water-analysis
```

先确认所选 type 每个分子只有一个标记。`bulk.py` 要求固定正交 pp pp pp，`x y z ix iy iz` 齐全，序列中没有人为重置周期像。`--skip-frames` 为舍弃的起始帧数，`--max-lag` 是最大间隔帧数。仅做算法测试时才直接使用未平衡段。

- `rdf.csv` 使用同一帧的最近像距离，半径小于最短盒边的一半。每对记两次，归一化为有序对数除以 帧数 × N × (N−1) × 球壳体积 / 盒体积。`coordination` 为到本箱上边缘为止每个中心的累计邻居数。该方法适用于均匀体相，不做分子内排除。靠墙时球壳有一部分落在固体里，不能直接用这个分母。
- `msd.csv` 用周期像展开坐标，按同一个原子 ID 对多个时间起点和粒子求位移平方的平均值。保留 x、y、z 三个分量和总量，`origins` 给出各延迟的时间起点数。未去除共同漂移。拟合扩散系数前检查是否存在线性区间、漂移与足够的独立时间块。
- 该标准库实现按粒子对遍历并保留选中轨迹。大盒子应使用邻居表和分块处理。不要自动对全原子长轨迹做二次复杂度的遍历。

## 线性分子的构象

```bash
python scripts/chains.py run/chain/chain.data run/chain/traj.dump --dt-fs 1 --out run/shape
```

输入为含 `Masses`、`Atoms # full` 与 `Bonds` 的 data 和固定正交三维周期轨迹。每个正分子编号对应一条独立的无支链开放链，整个文件都按这种方式解释。若含游离溶剂，先生成只含目标链且 ID 一致的拓扑与轨迹。程序从键表的两个端点确定次序，沿 `ix iy iz` 复原坐标。邻接珠子在每个方向的间距均应小于半个盒长。

`chains.csv` 保存每条链的珠数、回转半径 `rg_A` 和端到端距离 `ree_A`。`means.csv` 对各链的长度读数取算术平均，每条链权重相同。`--skip-frames` 可跳过开头几帧，时间原点保持在输入首帧。详见[短链计算](examples.md)。

## 平面固液界面

```bash
python scripts/analyze.py examples/slit.dump.gz --type 1 --dt-fs 2 --side upper --plane 24 --core 4.5 --exit 6 --far 10 --rate-start-ps 2 --tau 10 --out run/interface
```

`--rate-start-ps` 相对首帧，只截取离开计数、累计暴露、占据分数及相应频次的时间区间。由首帧开始恢复进入状态，事件在起算点之后结束才计数，避免抛弃跨过起算点的缓冲状态。`events.csv` 的 `in_rate` 标明计入频次的离开。密度、访问和 KM 保持完整观察窗。若需要舍弃所有指标的预热段，应先按帧裁出完整生产轨迹，重新处理首帧删失。

`core_marker_ps` 只数真正处在核心层的时间，`buffered_marker_ps` 还包括已进入但尚未到达外线的时间。分母与计数始终配套报告。确认参考平面位于材料本体而非外侧真空边缘。见[事件实例](03-events.md)和[字段说明](06-workbench.md)。

连续段可在首个文件后重复传入 `--next seg2.dump --next seg3.dump`。只接受按时间排列、首尾恰好共享一步的片段。多段文件须额外保存 `x y vx vy vz`。先核对盒子、帧间隔、全体 ID 与类型，再以 x、y 最近像核对交界处位置和速度。单分量容差分别为 10⁻⁵ Å 和 10⁻⁸ Å/fs。共享帧只保留前段的一份，跨段访问继续计时。`summary.json` 中的 `joins` 保存各接缝实测差值。这项检查不验证长程历史、周期像累计或热浴状态。

## 界面氢键与水桥

从拓扑列出供受体与成键氢，逐帧构建候选邻居表，调用 `bridges.hbond` 检查最近像几何。按单个溶质和一侧壁分别生成等间隔边表，再用 `python scripts/bridges.py graph.json --lag 2`。lag 是帧数。它不会从任意拓扑自动猜测供受体。见[边表格式与分母](04-bridges.md)。

## 选择对照

晶体比较同一晶格与温度下的配位，液体报告拟合窗口与时间起点，链体系分别保留链长和初态，界面事件给出计数与累计时间。[如何估计物性与不确定性](05-inference.md)
