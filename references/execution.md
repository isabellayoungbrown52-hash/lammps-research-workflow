# 运行、状态与续算

脚本采用单个本机 LAMMPS 进程。`--threads` 控制 OpenMP 环境，默认 1。BLAS 线程设为 1。是否实际使用多线程还取决于 LAMMPS 编译、加速包和所选计算样式。MPI、GPU 和调度器按项目原有配置启动。

## 已有输入

```bash
python scripts/md.py doctor
python scripts/md.py audit-data source/model.data --style full
python scripts/md.py stage --source source --input run.in --file model.data --file force.inc --start 0 --end 10000 --stride 25 --atoms 180 --dump all.lammpstrj --restart final.restart --out run/case01
python scripts/md.py run run/case01 --threads 4
python scripts/md.py status run/case01
python scripts/md.py verify run/case01
```

文件名、步号和原子数从实际输入读取。`stage` 仅复制指定文件，`--file` 可重复使用。输入文件本身不需要再列入 `--file`。所有路径相对源目录，保留子目录。`case.json` 登记参数和 SHA-256。运行前再检查输入内容，变更后重新准备独立目录。`stage` 不会解析、改写或隔离 LAMMPS 命令。审阅依赖、绝对路径、输出覆盖、shell、python 和动态 include，只执行可信且在任务范围内的输入。

通用运行器要求单个连续主段。指定的 `--start`、`--end` 均为绝对步号。起止步均须有 dump 帧和对应 thermo 行。运行器读取 `native.log`，若需另存热化日志，进入主段前切回该文件。运行统计应有 `Step` 和 `Atoms` 列，逐帧文本为固定正交盒 `pp pp pp` 或 `pp pp ff`，含 `id type x y z`。每帧写出全体原子。主段输入可按下列方式设置，替换成实际步号与文件名。

```text
thermo_style custom step atoms temp pe ke etotal press vol
thermo_modify lost error flush yes
thermo 25
dump trj all custom 25 all.lammpstrj id type x y z ix iy iz vx vy vz
dump_modify trj sort id format float %.16g
restart 2500 a.restart b.restart
run 10000 upto
write_restart final.restart
```

输出没有上述列、动力学中原子增删、三斜盒、变胞或多段重置步号时，要针对原有协议检查。不要为适配脚本擅改已冻结模型。

## 在运行中

`run` 前台阻塞。另一个终端或 Agent 调用 `status` 可看最后记录的 PID、热力学步号和目标。核对启动时刻、进程命令与日志增长，不能仅凭 `running` 字段判断进程存活。模拟仍在继续时不要再次启动。长算例用独立作业服务或调度器，跟踪作业 ID、当前段、最后完整帧与最近可读检查点。用实际步速更新预计结束时间，计算成本按各段真实耗时累加。

`run` 在退出后自动检查步号、原子计数、帧间隔、ID、类型、非有限值、重启文件及警告，生成 `verified.json`。`verify` 只读复查并比对输出校验值。`review_warnings` 需先查警告。`verification_failed` 表示进程可能已退出 0，但有验收项未满足。此时先查日志与输出，区分验收器错误和原生错误，不直接重跑。

## 完成段的续算

```bash
python scripts/md.py resume run/water --steps 500 --out run/water-next
python scripts/md.py run run/water-next
python scripts/md.py verify run/water-next
```

适用于本工具生成并通过核验的 `spce`、`fcc`、`chain` 和 `slit`。`resume` 只准备输入，`--steps` 是**增加量**，沿用前段帧间隔。原段结束于 1000 时，本段会从 1000 到 1500。读取二进制 restart，恢复原有积分器 ID、墙或约束及 KSpace，保留速度。拼接轨迹时交界帧只保留一份。

检查 `continuity` 中原段末态与新段刚读回时的坐标和速度差异。`restored.dump` 在积分器初始化前写出，仅记录已有原子属性。相应提示保存在 `pre_init_snapshot_notice`。再检查 `post_run0` 中初始化引起的变化。水分子重施约束可能产生很小的坐标投影。示例对原始位置差使用 10⁻⁷ Å，对水的投影差使用 10⁻⁵ Å，速度差上限 10⁻¹⁰ Å/fs。其余模型需根据输出精度与算法另定。

## 中断与自定义任务

1. 先确认没有旧进程继续写入。保留失败目录、stderr、最后完整日志、尾段和两份轮换检查点。用原版程序在独立目录尝试读取最新检查点，记录真实步号。若不完整，按时间顺序检查上一份；文件存在或大小非零不能证明可恢复。
2. 读原输入，逐项恢复需要重设的 `fix`、`compute`、力场、约束、邻居、热浴和输出。全局状态依赖 fix 的 ID 与样式。不要同时运行 `velocity create`，不要私自重置步号。检查使用相同的 LAMMPS 版本、精度和二进制格式。参见 [read_restart](https://docs.lammps.org/read_restart.html)。
3. 对恢复点做 `run 0` 和独立短分支，比较步号、ID、坐标、速度、能量与约束。若检查点与末个 dump 不同步，应找同一步的记录或验证重叠片段。
4. 使用 [run ... upto](https://docs.lammps.org/run.html) 指向原终步。自定义算例使用 `stage`，以检查点真实步号作 `--start`，并把所需 restart 列在 `--file` 中。重合的帧只计一次。
