# RMCDHF 单节点 MPI：全程 D 状态诊断与优化候选

**Cd I 沿用 48 个计算 rank 各读自己的 MCP 分片，同一轮内复用密度收缩结果。** 截至 2026-12-01，专核预读和轨道索引均停在诊断实验阶段。SETLAG 已按需构造变分侧势，密度收缩已按变分轨道筛选；2026-12-02 先通过本机 Zn I 小算例，再通过 Cd I 作业 53 的 48-rank 一轮对照。与作业 50 首轮相比，完整 SCF 从 2,450.33 秒降至 1,999.09 秒（−18.42%）。[作业 53 的数值与计时](../reviews/evidence-0040-cd-rmcdhf-d-state.md#作业-53-的冻结侧势)凡本计划涉及计算流程的改动，须先在本机 XFS 完成 Zn I 小算例并通过原始归档数值对照，方可启动大算例。Cd I 性能验收比较势系数和整轮 SCF 的最慢 rank 墙钟，并用 D 快照、进程读盘字节、整盘队列和 I/O 压力（PSI）解释等待。[小算例验收安排](#冻结侧势的验收安排) · [作业 51 的预读对照](../reviews/evidence-0040-cd-rmcdhf-d-state.md#作业-51-的专核预读) · [作业 52 的轨道索引](../reviews/evidence-0040-cd-rmcdhf-d-state.md#作业-52-的轨道索引)

2026-12-01，作业 49–51 将 Cd I 大算例中计算 rank 的主要 D 状态定位到 MCP 分片的并发读取。作业 49、50 的四次直接读取运行中，98.1% 的 D 线程观测落在矩阵组装和势系数计算。整盘读量和队列在 D 区间升高，改由专核读取后，D 观测随之转移到预读线程。具体文件偏移和内核等待条件仍未确定。[跨作业归因与适用范围](../reviews/evidence-0040-cd-rmcdhf-d-state.md#cd-i-原始读取方式的-d-状态主因)

作业 50 在固定版本 `b4ca4e49` 上完成了 Cd I 的首对 1/4 MiB 读取实验。两轮科学输出和 payload 读取调用数一致。第三轮因 PSM3 共享内存连接失败中断，反序配对尚缺。[作业 50 的首对结果](../reviews/evidence-0040-cd-rmcdhf-d-state.md#作业-50-的首对结果)

以下源码分析以 2026-11-09 的版本为基准。其旧自旋角系数扫描路径保留作对照。

日期：2026-11-09。源码核查基线：`b8d6faf9c7097a50eb61096fa5934c27dfeec607`。
范围：`rmcdhf_mpi` 的单服务器大规模 CSF 计算。
2026-11-09 的初始记录仅完成源码分析；当时尚无全程采样。
首次现场反馈所用的服务器可执行文件版本未核实。后续 Cd I 对照的版本、输入和采样范围见各作业记录。

## 1. 现象与已知条件

下表保留首次现场反馈。后续 48-rank Cd I 测量见上方实测记录。

| 项目 | 已知情况 / 尚缺信息 |
| --- | --- |
| 程序 | `rmcdhf_mpi` 运行中出现停顿 |
| 规模 | CSF 超过 200 万时经常发生；总 CSF 数还是最大对称性 block 大小待核实 |
| 运行方式 | 通常单服务器；使用全部 48 个 CPU 核，实际 MPI rank 数、每 rank 线程数和绑定方式待记录 |
| 内存 | 512G 以上，用户确认容量足够；尚无作业 RSS、MemAvailable、swap 和作业限额的时间序列 |
| 存储 | 数据及 `MPI_TMP` 位于 NVMe；实际打开的文件和挂载信息待采样关联 |
| 表现 | 少数核心在运行，其他进程在 top 中呈 D；交替出现，可持续数分钟甚至数小时 |
| 轨道设置 | 内层轨道冻结，只优化新增外层轨道，例如 9s |
| 发生阶段 | **整个计算过程均会出现。** 曾在 `Lagrange multipliers:` 输出附近观察到，但用户没有持续监视，不能据此定位到 SETLAG |

最初把 Davidson 重复工作区和内存压力列为优先假设；结合后续硬件信息，
**不能继续把内存不足当作既定原因**。重复分配是源码事实，是否产生回收、换页或等待须由现场证据判断。
同样，NVMe 不等于已经排除所有内核 I/O 等待；设备类型本身也不能证明磁盘就是瓶颈。

Linux 的 D 表示不可中断等待，常见于 I/O 路径；仅看此状态不能区分文件读取、
回写、页等待或其他内核等待。普通 MPI 等待、负载不均、内存带宽饱和或线程超订阅，
本身都不足以解释持续的大量 D。应同时采集 D 与正在运行的任务，关联其内核等待位置和程序阶段。
依据：[proc_pid_stat](https://man7.org/linux/man-pages/man5/proc_pid_stat.5.html)、
[wchan](https://man7.org/linux/man-pages/man5/proc_pid_wchan.5.html)、
[内核栈](https://man7.org/linux/man-pages/man5/proc_pid_stack.5.html)。

## 2. 源码确认的工作量与并行边界

### 2.1 诊断必须覆盖完整计算链

[SCFmpi](../../src/apps/mcdhf_mpi/run_scf_iterations_mpi.f90) 在 EOL 路径先执行 MATRIX/NEWCO，
每轮再执行 SETLAG、按顺序更新未冻结轨道、输出轨道，随后重新构造矩阵和更新 CI。
[IMPROVmpi](../../src/apps/mcdhf_mpi/improve_orbital_mpi.f90) 包含系数/势构造、系数收集及径向求解。
因此应覆盖加载自旋角系数、矩阵构造、初猜/对角化、SETLAG、轨道更新和输出，
不能把最后一行 stdout 当作所有 rank 的当前执行位置，也不能仅围绕一次观察加计时。

### 2.2 SETLAG 的冻结侧势构造

改动前的 [SETLAGmpi](../../src/apps/mcdhf_mpi/calculate_lagrange_multipliers_mpi.f90) 先为轨道对 J、M
执行 `SETCOF → YPOT → XPOT → DACON`，保存两侧势，再根据 `LFIX` 选择公式。

- 当 J 冻结、M 可变时，最终分支只使用 M 侧势；J 侧势已经构造，但不参与该分支的最终表达式。
- 当 M 冻结、J 可变时，对应只使用 J 侧势。
- 两侧均可变时需要两侧势。
- 对连续的 `1s–9s、2s–9s、3s–9s…`，现有 `MLAST` 已缓存相邻重复的 9s。
  这里的候选浪费是每次更换的冻结 J 侧构造，不能描述成每行都重新构造 9s。

作业 47 的 12 轮均有 64 对一侧冻结、一侧变分的约束。按现有相邻轨道复用和轨道更新顺序推算，每个 rank 每轮的势系数构造可由 87 次降至 23 次，仍求全部 64 个乘子。作业 52 的逐 rank 记录中，这 64 次冻结侧调用仅从收缩表构造势系数的部分就累计用时 351.39–363.72 秒。作业 53 验证了每 rank 的 23 次构造，并测得完整 SCF 比作业 50 首轮少用 451.24 秒。[调用计数与计时范围](../reviews/evidence-0040-cd-rmcdhf-d-state.md#冻结侧势的调用和读盘范围)

现行普通 MPI 路径仅构造公式所需侧的势，保留冻结轨道的波函数、单电子积分、占据因子、正交约束和各乘子归约。`prepare_contractions` 只读取含变分轨道的积分组正文。直接势或交换势调试输出需要展示冻结侧时，仍构造乘子两侧势并读入相应组。按作业 46 的目录推算，本例密度收缩每轮至少可跳过 81,225,304 组的系数正文（31.99%），矩阵组装仍需要全部相应贡献。作业 53 实测密度收缩阶段少调用 117,778,669 次正文读取，完整 SCF 的进程读盘量减少 3.75%。[密度收缩筛选](../../src/apps/mcdhf_mpi/mcp_density_contractions.f90) · [乘子分支分析](../reviews/evidence-0011-rmcdhf-mcp-precontraction.md#对-setlag-的精确限制)

每对乘子先完成一个标量 `MPI_Allreduce`，再由 rank 0 输出数值。
因此该行只证明 rank 0 已返回这次归约，不等于所有进程已经离开调用，也不定位下一次等待。
本机已逐位核对有效径向势、相邻轨道复用后的乘子和调试输出。[Zn I 数值与分支验收](../reviews/evidence-0041-zn-frozen-multiplier-potentials.md) 现有 D 采样定位到并发读取阶段，缺少把单次等待归到某个冻结积分组的证据。

<a id="23-mcp-扫描与系数收缩"></a>

### 2.3 自旋角系数扫描与系数收缩

在上述源码基线，SETCOF 反复扫描自旋角系数记录，按轨道筛选贡献并收缩。在当前
[`rmcdhf_mpi`](../../src/apps/mcdhf_mpi/assemble_orbital_potential_coefficients.f90) 中，
应分别记录索引分片读取、收缩表重建及复用阶段的耗时，并与出现 D 状态的时间对齐。

### 2.4 Davidson 与重复工作

| 源码事实 | 含义及待验证边界 |
| --- | --- |
| [MANEIGmpi](../../src/apps/mcdhf_mpi/diagonalize_hamiltonian_block_mpi.f90) 每 rank 分配 `LWORK = 2*NCF*LIM + 2*LIM*LIM + 11*LIM + NVECT`，`LIM=min(NCF,2*NVECT+80)` | 工作区不随 rank 数自动均分；NCF 是当前 block 的规模，NVECT 是该 block 所选根的最高编号。不能把总 CSF 数和根数量直接代入 |
| [MATRIXmpi](../../src/apps/mcdhf_mpi/solve_hamiltonian_blocks_mpi.f90) 的 EMT/IROW 按本 rank 的 NELMNT 分配 | 不能说每个 rank 都保存完整稀疏 Hamiltonian；向量/工作区复制和矩阵分片是两回事 |
| [SPICMVmpi](../../src/lib/mpi/mpi_sparse_matrix_product.f90) 按列轮转分工，但每次清零完整结果并归约 `N*M` 个 double | N=200 万、M=1 时应用缓冲区为 16 MB；这不是实际互连传输总量。列数相近也不保证非零元/计算量相近 |
| [gdsummpi](../../src/lib/mpi/mpi_utilities.f90) 分配临时 y、初始化、Allreduce 后复制回 x | 可测量临时缓冲与拷贝开销；原位归约等改写需独立回归，不能预先承诺收益 |
| [INIESTmpi](../../src/lib/mpi/mpi_initial_eigenvectors.f90) 合并初猜矩阵后各 rank 分别调用 DSPEVX；调用方上限为 4000 | 有重复求解候选，可评估单 rank 求解后广播，保留状态/错误传播；只解释相关初猜阶段，不能外推全程 |

量级示例：若**单个 block** 恰为 200 万 CSF、NVECT=1、double 为 8 字节，
上述 WORK 约为每 rank 2.44 GiB；假设启动 48 ranks，仅此项约 117.3 GiB。
这是分配公式估算，未包含自旋角系数、矩阵及其他数组，也不是实测驻留内存或内存不足结论。

## 3. MPI 优化与 OpenMP 的判断

全程采样已定位 Cd I 的集中读取阶段。冻结侧势和收缩筛选已通过固定一轮的节点对照。跨 rank 数扩展性和后续线程化仍需独立的分阶段测量。
单节点 MPI 可以使用共享内存通信，但应用自己的数组不会因此自动变为共享。
Open MPI 的具体 transport 依版本与构建配置而异，不能直接套用某版参数；参见
[共享内存通信](https://docs.open-mpi.org/en/v5.0.x/tuning-apps/networking/shared-memory.html)。

先记录实际 BLAS/LAPACK 和线程设置，核实是否存在 48 ranks 叠加数学库线程。
线程总数本身不能证明这些线程同时活跃。若有多个 NUMA 域，再评估绑定和内存放置，
不要仅根据 48 核推定插槽拓扑。参见
[OpenBLAS 运行变量](https://www.openmathlib.org/OpenBLAS/docs/runtime_variables/) 与
[Open MPI affinity](https://docs.open-mpi.org/en/v5.0.x/tuning-apps/affinity.html)。

直接把全程序改成 OpenMP 需要重做状态所有权和并发写入，不能只加编译开关：
[TA/TB 工作区](../../src/lib/grasp_shared/radial_quadrature_workspace.f90) 等模块状态共享，
[DMERGE](../../src/lib/core/sparse_dot_and_scatter.f90) 会累加 `DC(IDY(I))`，直接并行外层列循环存在写冲突。
轨道更新顺序、归约顺序和 MPI 调用线程约束也须保留或明确重新验收。
未来可选择局部线程内核、减少 rank 并共享 Davidson 工作区等方案；
只有实测表明相应阶段占主导、设计解决线程安全后才开展。
设置 `OMP_NUM_THREADS` 不会自动把现有求解器变为混合并行版本，也不能保证消除 D。

## 4. 待实施的诊断与对照

### D0：无人值守的全程外部采样

目的：捕获同一时刻的程序阶段、运行 rank 与 D 状态任务，回答“在等什么、由谁触发、出现在哪些阶段”。
由于问题间歇出现且用户不持续监视，应先提供自动记录设施，而非依赖人工看到停顿后执行命令。
外部采样器与离线关联工具均已实现。作业 49 已取得两轮完整的 SCF rank 覆盖。

采样器应具备以下边界：

1. 按本次作业的启动器、进程树或 cgroup 限定对象，记录 PID/TID 与 rank 映射及进程起始时间，
   避免误采同用户的其他任务或 PID 重用；MPI 映射无法取得时显式标记未知。
2. 周期记录状态、CPU、驻留内存/缺页、I/O 计数、线程和绑定；同时记录设备延迟/队列、
   MemAvailable、swap 活动及 CPU/memory/io PSI。1–5 秒可作初始可配置周期，实际开销须验证。
3. 检测到 D 后对对应 `/proc/PID/task/TID/wchan` 和 `stack` 作限频采样，
   同时保留正在运行的 rank 样本。内核配置或权限不足时记录缺失，不自动提权。
4. 记录墙钟和单调时间，关联应用日志；仅凭外部日志不足以确定阶段时保持“未知”。
   采集实际输入/临时文件的路径和挂载关联用于现场诊断；原始机器路径和运行输出不提交仓库。
5. 日志有容量上限，任务结束后清理采样子进程；不修改计算输入，不主动清缓存或改变内核/MPI 参数。
   先做启用/关闭采样的对照，核查采样开销及是否扰动现象。

实现可使用 `/proc`、`ps -L`、pidstat、vmstat 和 iostat；缺少工具须降级并记录。
[pidstat](https://man7.org/linux/man-pages/man1/pidstat.1.html) 和
[iostat](https://man7.org/linux/man-pages/man1/iostat.1.html) 的时间序列应与等待栈一起解读，
不能只用 NVMe 的 `%util` 判断是否饱和。
[PSI](https://docs.kernel.org/accounting/psi.html) 用于关联资源等待；主机容量不能替代
[cgroup 作业限额](https://www.kernel.org/doc/html/latest/admin-guide/cgroup-v2.html) 的检查。

### D1：可关闭的每 rank 阶段计时

先将普通 MPI 的 `mcp.io.csv` 与 D0 时间序列对齐。按现场缺口再补充加载、INIEST/DVDSON、SETLAG 和输出等阶段标记。
热点内部再按需拆出 SETCOF、YPOT/XPOT/DACON、局部矩阵乘和 collective。
记录调用次数、累计/最大耗时及实际工作量，在自然阶段边界汇总 rank 分布。
collective 内的时间包含等待慢 rank 的可能性，不能全记成通信传输成本。
不为测量额外插入 barrier，不在系数内循环逐条写日志；采用低频缓冲记录并验收诊断开销。

### D2：固定输入的单节点扩展性对照

先选能复现问题的输入与对应较小回归夹具，为 `rmcdhf_mpi` 建立基线。
记录源提交/二进制 hash、GNU Fortran 具体版本、MPI/BLAS、编译配置、硬件拓扑、
每 block CSF 数、目标根、冻结集合、轨道顺序、迭代设置及科学开关。
在核实实际线程控制后，可比较 12/24/48 ranks 或先做 24/48 ranks；该矩阵尚未执行。

**每个 rank 配置须重新生成或使用经验证的工具重新分片自旋角系数，并核对内容。**
[SETMCP](../../src/apps/mcdhf_mpi/connect_mcp_files.f90) 检查文件头的 MYID/NPROCS，
不能直接复用 48-rank 文件测试 24 ranks。
固定输入与初始轨道，记录初次读取和缓存已热的运行条件，分别报告，避免靠清系统缓存制造对照。

检查总墙钟、分阶段耗时、rank 工作量/等待分布、D 持续时间与等待栈、设备 I/O、内存和 PSI。
待检验的假设是：较少 ranks 或针对性的优化可能降低资源争用/冗余，改善总耗时。
结果可能不支持该假设；不能预设“满核最慢”或承诺加速倍数。
跨 rank 的归约舍入变化按事先登记的数值门槛验收，不能看到差异后放宽阈值。

### D3：按证据选择优化，分别回归

| 现场证据 / 独立源码候选 | 后续行动 |
| --- | --- |
| D 等待栈与设备读取、回写或页等待同期出现 | 定位具体文件/内核路径及诱因，核对同一作业各阶段的 I/O 与等待栈；不先重写并行模型 |
| 工作量分布明显偏斜，慢 rank 与 collective 等待相关 | 按非零元/贡献数分析分工；先区分计算偏斜与 I/O/调度造成的慢 rank |
| 活跃数学库线程超订阅、绑定或 NUMA 放置问题得到证实 | 固定线程与绑定做单变量对照；比较科学输出和墙钟 |
| SETLAG 冻结侧冗余 | 作业 53 已验证按需构造势和收缩筛选。后续多轮收益须另作对照。 |
| Davidson 复制/归约或 INIEST 重复求解占主要耗时 | 评估缓冲复用、归约改写或初猜单 rank 求解；涉及共享库时扩展回归范围 |
| 经上述优化仍由可并行内核或工作区复制主导 | 再设计局部 OpenMP / MPI+OpenMP，明确线程私有状态、冲突写入及 MPI 线程级别 |

SETLAG 至少覆盖冻结左侧、冻结右侧、两侧可变和重复轨道对，核对各分支的势和乘子；
覆盖适用的 EOL/EAL 路径、调试行为、1/2/4 ranks 及完整一轮 SCF。
保持运算顺序的改写按同 rank、同工具链基线要求精确一致；改变归约顺序的方案预先登记容差。
检查能量、目标态/本征残差、乘子、径向输出、正交性和停止状态，遵循
[F2018 验收记录](../archive/plan-0004-f2018-follow-up-validation.md)。

## 5. 实施状态与后续交付

| 项目 | 2026-12-02 状态 |
| --- | --- |
| D0 自动采样 | 两次开采样的公共 SCF 区间共 2,467 份快照，全部匹配 48 ranks。两组配对的耗时变化方向相反。 |
| D1 阶段计时 | 诊断构建已将线程事件与各 rank 的单调时钟区间对齐。该固定版本的 `--mcp-trace` 另有通道读取调用计数。 |
| D2 扩展性 | 本机 Zn I 75-CSF 小例的 1/2/4-rank 分片已核对全局稀疏结构及全部角系数。Cd I 的 24/48-rank 扩展性仍待实测。 |
| D3 根因与 I/O 对照 | 作业 50 在有 D 的区间测得 NVMe 整盘读取约 5.2 GiB/s、平均队列深度约 60。作业 51 完成单次专核预读，计算 rank 仅采到一次 D，预读线程仍有 D，整轮 SCF 比历史首轮慢 68.30%。 |
| D3 内存轨道索引 | 作业 52 额外使用 3.65 GiB，含建表少做 92.45% 的组检查。势系数阶段比作业 50 首轮慢 8.90%，整轮慢 4.13%。 |
| D3 冻结侧势与收缩筛选 | 源码分支、12 轮调用分布及目录下界已核对。已实现。本机 Zn I 在 1、2、4 ranks 均通过原始归档与同布局逐位对照，每轮每 rank 势系数构造由 16 次减至 10 次。Cd I 作业 53 的一轮数值及逐 rank 对照已通过，势系数构造由 87 次减至 23 次，势系数阶段墙钟减少 56.41%。 |

### 冻结侧势的验收安排

**本机 Zn I 小算例已通过。** 执行步骤及判据如下，实测差值和读取计数见 [Zn I 验收记录](../reviews/evidence-0041-zn-frozen-multiplier-potentials.md)。在本机 XFS 的 `~/xfs_caltmp/` 下新建本次计算目录，输入副本、MPI 分片和输出均放在该目录中。原始数据取自父工作区 `cal-data/Zn_and_Cd/Zn_I/`，只读使用。首选 `822_e1_cv/` 中的 `e1_cv_as1`，该例只有一个 J=0 偶宇称块、75 个 CSF 和一个目标态。原日志每轮列出六个冻结轨道与变分轨道间的乘子，包括连续复用 4p 的两对。另用分支夹具覆盖冻结在左、冻结在右、两侧均变分及连续复用，逐项核对有效势与乘子。

1. 从同一归档目录取 `isodata`、`e1_cv_as1.c` 和该层的初猜 `e1_cv_as1.rwfn.inp`。按归档日志复现径向网格、目标根、变分轨道及更新顺序、SCF 停止设置。归档可能来自 GRASP 或旧 Suite，记录能查到的程序版本，来源未知时注明。旧格式在工作副本中转换，核对 CSF 顺序和初猜径向数组，再按本次 rank 数生成 MCP。
2. 用改动前的 Suite 和候选版从同一初猜分别跑完小算例，固定工具链、rank 数和 MCP 分片。两版均与归档比较，按相同的角动量、宇称和根核对总能量及混合系数，按轨道对核对各轮乘子，并核对停止状态及最终径向函数。原始参考为 `e1_cv_as1.sum`、`log/as1.3_rmcdhf_mpi.stdout` 和最终 `.w`、`.m`。旧格式按解码后的数值比较，比较轨道或本征矢时先对齐整体符号。
3. 运行前按各量的单位、归档输出精度和原 SCF 精度登记数值容差。完成后报告参考值、实测差值及最大偏差所在的目标态、轨道或乘子。只有小算例完整结束、改动前后两版与原始归档的差异均在预定容差内，且两版之间满足第 4 节的精确一致要求，才开始大算例。若任一对照超差，先在本机定位并复验。

**Cd I 大算例的一轮对照已通过。** 作业 53 复用作业 46 的分片与作业 50 首轮的初始轨道，核对了 7 个目标根、64 个乘子、停止状态和最终文件哈希。服务器完成了逐 rank 通道核对。本次回传了 `report.json`；逐 rank 逻辑读量与节省字节的汇总、整盘队列与 PSI 的数值分别保存在服务器的 `comparison.json`、`io-correlation.json`。完整收敛收益仍需多轮对照。[作业 53 的结果](../reviews/evidence-0040-cd-rmcdhf-d-state.md#作业-53-的冻结侧势) · [作业 50 的 I/O 观测口径](../reviews/evidence-0040-cd-rmcdhf-d-state.md#作业-50-的-d-状态与-io-压力)

复验时沿用作业 50 的诊断构建、启动器、线程绑定、1 MiB 读取批量及采样设置，在新目录从原始初猜运行一次求解器，SCF 上限为 1。作业 50 的 `report.json` 中，`trials["01-default"]["xfs_work"]` 指向存放初猜、最终文件与每 rank CSV 的 XFS 目录；`results/diag-50/01-default` 存放标准输出、错误日志与采样。离线完整核对时，`baseline_work`、`candidate_work` 取两次的 XFS 目录，`baseline_logs`、`candidate_logs` 取各自的日志目录。脚本默认核对 48 ranks、1 轮、64 对乘子及每 rank 的 87/23 次势系数构造。

```fish
python3 scripts/compare_frozen_multiplier_runs.py "$baseline_work" "$candidate_work" \
    --state "$state" --baseline-logs "$baseline_logs" --candidate-logs "$candidate_logs" > frozen-side-comparison.json
```

输出列出各 rank 的组数、逻辑字节和势系数耗时。`scf_iteration` 只计 SCF 循环体；全体 rank 均保留 `d0-phases.csv` 时，`scf` 给出包含初始矩阵和对角化的完整区间。进程实际读盘量、设备队列、D 观测和 PSI 使用同一作业的外部采样记录。[数值与计数对照脚本](../../scripts/compare_frozen_multiplier_runs.py) · [外部采样关联](../implemented/design-0021-rmcdhf-mpi-diagnostics.md#已有采样的离线分析)

### 48-rank 完整收敛对照（服务器待运行）

在同一独占节点内依次运行冻结侧候选版（作业 53 的程序）与改动前的对照版（作业 50 的程序）。沿用相同诊断构建的 1 MiB 批量、48 个计算 rank、单线程数学库、作业 46 的分片及原始初猜。每版均从头求解并独立判断停止，迭代上限取作业 47 的 24 轮。作业 47 在另一源码版本下第 12 轮停止，其历史轨迹只作参照。此次两版均使用内置阶段计时及全 SCF 进程 I/O 计数，页缓存自然演变；本次配对只给出该次运行的墙钟差值。[作业 47 收敛记录](../reviews/evidence-0039-cd-rmcdhf-c-convergence.md)

验收要求两边均正常收敛且轮数相同，逐轮核对七个目标根的能量和权重、64 个乘子、加权能量及最终 `.mix`、`.wfn` 哈希。保留逐轮势构造次数、循环体最慢 rank 耗时和包含初始对角化的完整 SCF 墙钟。使用 `--converged` 从实际日志判定停止，任一侧触及上限时报告失败。

```fish
python3 scripts/compare_frozen_multiplier_runs.py "$baseline_work" "$candidate_work" \
    --state "$state" --baseline-logs "$baseline_logs" --candidate-logs "$candidate_logs" --converged
```

2026-12-02，本机 XFS 上用 `b4ca4e49` 的改动前后程序、两份相同的 Zn I 分片以及相同初猜复跑 75-CSF 小例，上限 24。两版均在第 13 轮自然停止，78 个乘子的输出值及最终文件分别一致，收缩少读 572 个本地组、43,680 个逻辑字节。另将同一基组分别生成的 2、4-rank 分片与 1-rank 分片按全局 CSF 对比较，零容差下 1,458 个稀疏位置、4,020 项贡献全部匹配。跨布局复核得到相同的最终根能量，混合系数及径向分量的最大差分别为 1.26e-13 和 1.02e-13。该项验证覆盖小例的分片与数值可比性，Cd I 的 24-rank 生成、核对与求解仍待执行。[分片比较方法](../implemented/design-0024-mcp-compare.md)
