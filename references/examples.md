# 四个模型，四种读法

[水的近邻](#water) · [晶体配位](#fcc) · [链的尺寸](#chain) · [界面停留](#slit) · [重画两张图](#render)

![水盒、晶体、短链与狭缝的局部构型和对应曲线](../assets/models.png)

**先看构型**。水和晶体截取盒内局部。晶体中央用金色标出参考原子，移去遮挡它的部分前景。三条短链按质心平移后分开展示，保留各自的内部坐标。狭缝显示 4.50 ps 的全部 180 个粒子，橙色的是 3 号粒子。球的显示半径用于区分粒子。下方小曲线分别对应下图 A–D，数值来自全体样本。

## 一次跑完

在仓库根目录执行。需要 Python 3.10+ 和支持分子拓扑、SHAKE、PPPM 的 LAMMPS。`--threads` 可按本机配置指定。工作目录用一个新路径。

```bash
python scripts/md.py doctor
python scripts/gallery.py --out run/gallery
```

命令依次运行水盒和续算、晶体、短链，再读取仓库中的狭缝轨迹。每一节也有单独的命令，使用另一组输出目录。所有模型都采用 `units real`，距离为 Å，时间步为 fs，温度为 K。正文的数字来自默认种子 842771 的一次单进程运行。程序版本和计算精度会影响轨迹细节。

![A 氧氧径向分布，B 晶体配位，C 平均回转半径，D 两壁间的数密度](../assets/observables.png)

| 图 | `run/gallery/` 下的文件 | 取哪些列 |
| --- | --- | --- |
| A | `demo/oxygen/rdf.csv` | 横坐标取 `lo_A` 与 `hi_A` 的中点，纵坐标取 `g_r` |
| B | `crystal/rdf.csv` | 画 `g_r`，按 `hi_A` 查询 `coordination` |
| C | `size/means.csv` | `time_ps` 和 `mean_rg_A`。逐链明细在 `size/chains.csv` |
| D | `wall/density.csv` | 横坐标为高度区间，`rho_per_A3` 乘 1,000 得到 nm⁻³ |

<a id="water"></a>
## A　水分子最常在多远的地方找到另一个氧

```bash
python scripts/demo.py --out run/liquid
```

水盒包含 216 个氧、432 个氢。先用 0.5 fs 积分 2,000 步，接着用 1 fs 采样 1,000 步，每 10 步存一帧。首尾两帧都保留，共 101 帧。另从检查点继续 200 步，单独检查读回的坐标和速度。

### 为什么要除以球壳体积

以一个氧为中心，统计距离落入 $[r_1,r_2)$ 的其他氧。半径越大，等宽球壳包含的空间就越多。把实测计数除以均匀分布时的预期计数，才可以比较不同距离。

$$
V_j=\frac{4\pi}{3}(r_2^3-r_1^3), \qquad
g_j=\frac{C_j V}{M N(N-1)V_j}
$$

$V$ 为盒体积，$M$ 为帧数，$N$ 为每帧的氧数，$C_j$ 为全部帧的有序对数。两个氧互为邻居，所以每对计两次。程序只统计最短盒边一半以内的距离。读取 `rdf.csv` 中 `g_r` 最大的一行，本次区间是 2.703–2.797 Å，有序对数 19,068，箱中心约 **2.75 Å**，峰高约 **2.97**。

### 同一条轨迹为什么用两套坐标

看结构时找最近的周期像。看移动时沿着同一个原子连续展开。举例，盒长 10 Å，一个原子从 9.8 Å 穿过右边界到 0.2 Å，沿正方向只走了 0.4 Å。把末坐标按周期像还原成 10.2 Å 才能得到正确位移。

$$
\mathrm{MSD}(k)=\frac{1}{(M-k)N}
\sum_{t=0}^{M-k-1}\sum_{i=1}^{N}
|\mathbf r_i(t+k)-\mathbf r_i(t)|^2
$$

输出间隔 0.01 ps，延迟 0.5 ps 对应 $k=50$，可用起点为 $101-50=51$。在 `msd.csv` 末行，三个方向分别约为 0.348、0.471、0.396 Å²，未取整时总和为 **1.214 Å²**。起点之间有重叠。估计扩散系数时需另找稳定的线性区间，见[扩散与误差](05-inference.md)。

![水盒温度、氧氧径向分布和氧的均方位移](../assets/water-report.svg)

<a id="fcc"></a>
## B　为什么晶体首峰的高度只有约 5.66，却有 12 个近邻

```bash
python scripts/md.py build fcc --cells 6 --steps 2000 --stride 100 --out run/solid
python scripts/md.py run run/solid
python scripts/md.py verify run/solid
python scripts/bulk.py run/solid/traj.dump --type 1 --dt-fs 2 --bins 162 --out run/neighbours
```

面心立方常规晶胞的八个顶点各贡献 1/8 个粒子，六个面心各贡献 1/2 个粒子。每个晶胞总计 4 个，$6^3\times4=864$。取晶格常数 $a=5.40$ Å，盒长 32.4 Å。最大统计半径 16.2 Å，分成 162 箱，箱宽正好为 0.1 Å。

以一个顶点为中心，同一平面内有四个最近的面心，上下各有四个。理想最近邻距离为 $a/\sqrt{2}=3.818$ Å。刚初始化时原子都在格点上，热化后会偏离格点。先看 `warmup.log` 中的温度，再看首段 21 帧的分布。

| 半径上限 | 当前一格的 g(r) | 每个中心累计近邻数 |
| ---: | ---: | ---: |
| 3.8 Å | 5.657 | 5.581 |
| 4.0 Å | 3.692 | 9.840 |
| 4.4 Å | 0.180 | 11.956 |
| 4.6 Å | 0.015 | 11.998 |
| 4.8 Å | 0.027 | 12.026 |

首峰高度描述这一格相对均匀分布有多密。配位数则把半径以内的有序对数全部加起来，再除以帧数和中心数。第一谷附近从 4.4 Å 改到 4.8 Å，读数仍接近 12。换一个温度或材料时，可重新在相邻两层之间找谷底。

**试一遍**。对同一轨迹再运行一次 `bulk.py`，把 `--bins` 改成 81，输出目录换成 `run/coarse`。两种箱宽都在 4.6 Å 处有一个边界。比较那里的累计数，再比较两幅图的首峰高度。

<a id="chain"></a>
## C　弯的是链端，还是整条链

```bash
python scripts/md.py build chain --cells 6 --steps 4000 --stride 100 --out run/chains
python scripts/md.py run run/chains
python scripts/chains.py run/chains/chain.data run/chains/traj.dump --dt-fs 1 --out run/shape
```

用拓扑的分子编号分组，沿键表寻找两端。每个端点只连一个珠子，中间各连两个。展开周期坐标后，端到端距离 $R_{ee}$ 只看首尾，回转半径 $R_g$ 则用每个珠子到整条链质心的距离。

$$
R_{ee}=|\mathbf r_N-\mathbf r_1|,\qquad
R_g^2=\frac{\sum_i m_i|\mathbf r_i-\mathbf r_{\rm cm}|^2}{\sum_i m_i}
$$

对间距 $b=3.8$ Å 的六颗等质量直链珠子，端到端距离为 $5b=19$ Å。相对质心的位置为 $\pm0.5b$、$\pm1.5b$、$\pm2.5b$。代入可得 $R_g=b\sqrt{35/12}=6.490$ Å。这两个数字都能用 `means.csv` 首行复核。

| 时刻 | 平均回转半径 | 平均端到端距离 |
| ---: | ---: | ---: |
| 0 ps | 6.490 Å | 19.000 Å |
| 1 ps | 5.924 Å | 17.197 Å |
| 4 ps | 5.800 Å | 16.459 Å |

在 `chains.csv` 中选 `step = 4000`，按 `ree_A` 升序排列。14 号链首尾最近，约 13.16 Å。36 号链末端相隔约 14.02 Å，但它的回转半径更小，约 4.85 Å，对比 14 号的 5.01 Å。**首尾靠得更近，也可能有更多珠子分布在质心远处**。图 C 对 36 条链逐条开方后求平均，记录的是从直线初态开始的弯曲。

这里采用柔性、无支链的珠簧模型。键势见[力场推导](01-model.md)，质量加权和跨边界处理可查 [LAMMPS 回转半径定义](https://docs.lammps.org/compute_gyration.html)。

<a id="slit"></a>
## D　靠墙的粒子多，每个粒子也会待得更久吗

```bash
python scripts/analyze.py --out run/lower
python scripts/analyze.py --side upper --out run/upper
```

[随包输入](../examples/slit.in)先热化和检查能量，再用无热浴积分生成 20 ps 轨迹。这里读的是这份固定样本。`md.py build slit` 则提供可编辑的 NVT 模型，适合另做参数对照。

每 0.5 Å 分一层，层体积为 $25.2^2\times0.5=317.52$ Å³。401 帧围成 400 个等长区间。每段取左端一帧，末帧只标记时间边界。下壁上方 2.5–3.0 Å 这一层累计计到 2,893 个粒子记录，除以 400 和层体积，得到约 0.02278 Å⁻³，图中为 **22.78 nm⁻³**。同一个粒子连续停留与许多粒子轮流访问，都可能产生这个读数。

要区分这两种情形，打开 `events.csv`，按 `id = 3` 筛选。

| 记录 | 起点 | 终点 | 时长 |
| --- | ---: | ---: | ---: |
| 第一次从 4.5 Å 内走到 6 Å 外 | 1.90 ps | 4.50 ps | 2.60 ps |
| 第二次从 4.5 Å 内走到 6 Å 外 | 7.65 ps | 10.50 ps | 2.85 ps |
| 从进入 6 Å 内到走出 10 Å | 0.80 ps | 17.60 ps | 16.80 ps |

两次局部离开都发生在同一次较宽的访问里。把所有粒子合起来，下壁共 47 次离开，累计核心层时间 465.40 粒子·ps。每 100 粒子·ps 的频次是 $100\times47/465.40=10.10$。上壁同样计算为 $100\times53/519.10=10.21$。尚未走出的访问在[驻留曲线](03-events.md)里按右删失处理。

[拖动时间轴逐帧查看](https://isabellayoungbrown52-hash.github.io/lammps-research-workflow/) · [中文视频](https://isabellayoungbrown52-hash.github.io/lammps-research-workflow/#movie)

<a id="render"></a>
## 重画两张图

在本页开头的 `gallery.py` 执行完毕后，从仓库根目录运行下面两条命令。制图使用 Node.js，模拟和数据分析仍可单独运行。

```bash
npm install --no-save --package-lock=false @napi-rs/canvas@0.1.80
node scripts/gallery.cjs run/gallery
```

输出 `run/gallery/models.png` 和 `run/gallery/observables.png`。第一张从水盒与晶体主段末帧、短链末帧和狭缝第 90 个时间间隔末端取坐标。展示的链编号为 14、24、36。第二张直接读四张 CSV，图中各点按原始分箱或帧间隔绘制。

[返回首页](../README.md) · [六课图文教程](tutorial.md) · [接入自定义输入](execution.md)
