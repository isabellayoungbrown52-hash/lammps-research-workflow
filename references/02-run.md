# 02　跑通一个可以复核的狭缝

这一课做两件事。先复算一份已保存的轨迹，再从零生成自己的轨迹。两者分开存放，便于找到差异来自输入还是分析。

## 先复算，确认读取方式

在仓库根目录、Python 3.10 或更新环境执行。Windows 若找不到 `python`，可试 `py -3`。这部分仅用标准库。

```bash
python scripts/analyze.py --out results-demo
python scripts/bridges.py
python -m unittest discover -s tests -v
```

第一条命令应读到 401 帧、180 个粒子、20 ps。第二条使用独立构造的氢键图，详见[第 4 课](04-bridges.md)。目录存在时换新名字，保留每次运行结果。

## 从输入文件生成轨迹

安装含 `wall/lj93` 的 [LAMMPS](https://docs.lammps.org/Install.html)，确认 `lmp -h` 能输出版本和支持的命令。可执行程序名可能是 `lmp_serial` 或带完整路径的 `lmp.exe`。一个进程就能运行这个小例子。以下命令从仓库根目录开始。

```bash
mkdir run
cd run
lmp -in ../examples/slit.in
python ../scripts/analyze.py slit.dump --type 1 --dt-fs 2 --out measured
cd ..
```

[打开完整输入文件](../examples/slit.in)。这里把模拟分成建盒、施力、热化、检查能量和采样五步。

### A　定义空间和初始构型

`units real` 采用 Å、fs、kcal/mol 和 K，见 [单位表](https://docs.lammps.org/units.html)。`boundary p p f` 表示横向周期，法向为固定非周期边界。固定盒边本身没有排斥力，必须另外定义墙。

横向边长 25.2 Å，壁间距 24 Å。用 4.2 Å 间隔的简单立方点阵，在 x、y 各排 6 个位置。z 方向平移点阵原点，再只填充 3 到 21 Å 的区域。五层初始位置约为 3.6、7.8、12.0、16.2、20.4 Å。共 $6\times6\times5=180$ 个粒子。这样做可以避免在墙面势能发散处放置粒子。规则点阵只是起点，读取早期密度时要警惕它留下的分层。

### B　分别给粒子对和墙赋予相互作用

```text
pair_style lj/cut 8.5
pair_coeff 1 1 0.238 3.4
pair_modify shift yes
fix walls all wall/lj93 zlo EDGE 0.40 3.4 8.5 zhi EDGE 0.40 3.4 8.5 units box
fix_modify walls energy yes
```

粒子间是 12–6 势。连续墙的 9–3 势取决于距壁距离 $z$，未加截断平移的形式是 $\epsilon_w[(2/15)(\sigma_w/z)^9-(\sigma_w/z)^3]$。把均匀半空间内的 12–6 相互作用积分后，各幂次下降 3。平滑墙没有横向位点，也没有氢键供受体。`fix_modify walls energy yes` 将墙的势能计入能量账目。见 [wall/lj93](https://docs.lammps.org/fix_wall.html)。

### C　分开热化、数值检查和取样

| 阶段 | 设置 | 目的 |
| --- | --- | --- |
| 赋速与热化 | 随机种子 842771，NVT 目标 150 K，阻尼时间 200 fs，4,000 步 | 打散初始规则点阵，使系统与热浴交换能量 |
| 关闭热浴 | `unfix heat` 后 `fix free all nve`，1,000 步 | 检查固定保守墙下的总能量变化 |
| 生产记录 | 重置步号，继续无热浴积分 10,000 步，2 fs/步 | 观察 20 ps 内的局部运动，每 25 步记录一帧 |

[NVT 的阻尼参数](https://docs.lammps.org/fix_nh.html)用时间单位。两个积分器同时推进同一批原子会重复更新。热浴目标也不要求每一帧都等于 150 K，关闭热浴后温度自由波动。这个小例子的 8 ps 热化没有证明所有慢变量已平衡。

**读日志**。随包样本用 LAMMPS 4 Jul 2026 版本、一个 MPI 进程生成。无热浴检查的 `TotEng` 从 −52.424081 到 −52.423861 kcal/mol，生产末值 −52.422191。生产起始和末尾瞬时温度分别约 161.38 和 155.41 K。检查更长的能量序列是否单向漂移，比较半步长同物理时长的结果。仅看端点会漏掉中间尖峰。

### D　读懂一帧

```text
ITEM: TIMESTEP
0
ITEM: NUMBER OF ATOMS
180
ITEM: BOX BOUNDS pp pp ff
...
ITEM: ATOMS id type x y z ix iy iz
```

`id` 才是跟踪身份的键。`type` 是力场类型，分子体系还应保留 `mol` 与键连。坐标列 `x y z` 是长度坐标，`xs ys zs` 是缩放坐标。周期像标记 `ix iy iz` 记录盒子穿越。见 [dump 字段定义](https://docs.lammps.org/dump.html)。

相邻帧间隔 $25\times2/1000=0.05$ ps。包含起点和终点时，10,000 步产生 401 帧、400 个时间区间。若把输出间隔 50 fs 又填到 `--dt-fs`，脚本会再乘 25，所有时间放大 25 倍。

**两个容易混淆的周期操作**。对固定正交盒中的瞬时接触，周期方向将差向量映到最近像，$\Delta x\leftarrow\Delta x-L_x\,\mathrm{round}(\Delta x/L_x)$。若盒长为 25.2 Å，两个位置为 0.2 和 25.0 Å，最近距离为 0.4 Å。跟踪长位移则应保留穿越次数，$x_\mathrm{u}=x+i_xL_x$。先把跨界分子按键连拼完整再算质心。不要对非周期 z 取最近像，也不要用此固定盒公式直接处理变胞轨迹。

### E　确认运行完成

生产段单独确认步号 0 到 10000、每帧 180 个 ID、没有漏帧或非有限值。检查 `log.lammps` 的警告和 `final.restart`，核对重启能否读回相同步号、坐标、速度、边界与所需的 fix。续算不重新赋速。不同构建和处理器会带来舍入差异，长轨迹的逐帧数值可分离。[官方续算说明](https://docs.lammps.org/Howto_restart.html)列出了脚本需要恢复的内容。

**练习**　将输入文件复制到新目录，把步长从 2 改成 1 fs。要保持时间安排，三个 run 应改为 8000、2000、20000，dump 每 50 步一次，分析时改成 `--dt-fs 1`。200 fs 的热浴阻尼保持不变。把生产段的总能量随时间画出来，比较相同时间区间内的漂移和振幅。若想只隔离积分步长的影响，应从同一组坐标和速度出发，关闭热浴做成对检查。

[下一课　从 401 帧数出离开事件 →](03-events.md) · [返回目录](../README.md)
