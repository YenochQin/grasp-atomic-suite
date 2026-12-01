# 角缓存、RCI 重启和自旋角系数文件命名

依据 [Suite 文件依赖核查](../reviews/evidence-0033-output-file-formats.md#后续迁移顺序) 的第 3 项实施。
下表中 `S` 是状态名，`A`、`B` 是按输入顺序排列的初末态。`RRR` 是至少三位的全局 MPI rank 编号。

| 用途 | 原文件名 | 现行文件名 | 复用和恢复条件 |
| --- | --- | --- | --- |
| 双正交一体角系数 | `S.TB` | `S.biorth.angular.cache` | 校验该侧的描述符摘要、基组尺寸、κ 分组、J 筛选和 rank 布局。 |
| 辐射跃迁角系数 | `A.B.±nT` | `L.A.B.rtransition.eN.angular.cache` 或 `L.A.B.rtransition.mN.angular.cache` | 保留原路径中的初态名字节数 `L`，例如 `4.left.right.rtransition.e1.angular.cache`。校验有序的基组摘要、电或磁多极算符、J 筛选、现有块头及 rank 布局。 |
| 同位素位移角系数 | `S.IOB`、`S.ITB` | `S.isotope.one-body.angular.cache`、`S.isotope.two-body.angular.cache` | 校验基组摘要、一体或二体算符、轨道标签基数和筛选阈值。串行和 MPI 共用完整缓存。 |
| jj–LSJ 变换 | `S.lsj.T` | `S.lsj.transform.cache` | 顺序回读，校验 V3 描述符 SHA-256、d 壳层约定、块元数据、每块实际保留的 jj-CSF 行和完成记录。重新生成旧缓存。 |
| 串行 RCI 重启 | `rci.res` | `S.rci.restart` | 核对 `R92RS3` 的基组计数和 V3 描述符 SHA-256 后，恢复保存的自能截断、核模型、Hamiltonian 选项、径向网格与轨道、稀疏矩阵及 Breit 位移。 |
| MPI RCI 重启 | `rciRRR.res` | `S.rci.rankRRR.restart` | 所有 `R92RS3` 分片均核对基组身份和同一冷启动运行标识，并要求相同的 rank 数和分片布局。rank 编号至少三位。 |
| 串行自旋角系数 | `S.spin-angular.NN`、`S.mcp.NN` | `spin-angular.30`、`spin-angular.31`、`spin-angular.(32+k)` | 每个工作目录复用同一组文件。`spin-angular` 写出稀疏结构及 T/V 通道，`mcdhf` 核对基组后读取整组通道。 |
| MPI 自旋角系数 | `RRR/S.mpi.spin-angular-index`、`RRR/S.mpi.mcpidx` | `mpi_tmp/mpi_RRR.spin-angular-index` | 各 rank 在配置的临时根目录发布自己的完成分片。`mcdhf_mpi` 核对分片的基组摘要、写出批次和 rank 布局。 |

自旋角系数（spin-angular coefficients）是组态态函数之间用于构造哈密顿矩阵的一体和二体角系数。旧版 GRASP 使用程序名 `MCP` 指代这组数据。串行求解器读取工作目录中 `spin-angular.30` 所属的整套通道。MPI 求解器从各 rank 的临时根目录读取 `mpi_RRR.spin-angular-index`。缺少必需通道或分片时计算终止。

在同一目录接着计算另一个基组时，先运行对应的角系数生成器。并行运行的作业各自使用独立的工作目录和 MPI 临时根目录。MPI 编号子目录仍用于排序临时文件、诊断日志和 RCI 续算文件。诊断选项为 `--spin-angular-trace`、`--spin-angular-verify` 和 `--spin-angular-read-batch=`。

旧角缓存缺席时，双正交、跃迁和 RIS4 走原有重算路径。基于相同记录格式、匹配输入和运行条件的缓存，
也可按表复制到新路径，让现有校验决定能否复用。旧跃迁名中，符号是算符宇称，
电多极为 `(-1)^N`，磁多极为 `(-1)^(N+1)`。

旧 `R92RES` 文件缺少基组摘要，`R92RS2` 文件缺少自能截断和运行标识。这两种文件都需要以原有输入冷启动 RCI，生成 `R92RS3` 文件。
第二条顺序无格式记录依次保存四个计数字段、自能截断、16 字节运行标识及 64 字符基组摘要。续算要求原 V3 描述符、
相同的顺序记录 ABI 和完整的 MPI 分片集合。[RCI 续算记录](../../src/lib/csfs-interact_common/rci_restart_records.f90)

串行自旋角系数的每个通道均使用 `MC2` 公共头，记录自身通道号和已验证的 V3 Parquet SHA-256。
旧 `MCP` 公共头缺少身份字段，升级后须用原描述符和相互作用选项运行 `spin-angular` 重新生成整套通道。
已有 `GMCPIDX1` 文件按原进程布局整套迁移；旧 MPI 顺序通道由当前 `spin-angular_mpi` 重新生成。
比较时为每套数据指定独立的通道或分片目录。 [自旋角系数比较工具](design-0024-mcp-compare.md)

JJ2LSJ 的 `LSJTRN02` 文件先写基组身份和块头，再按计算顺序写块编号、保留行掩码及原有
`(jj 行, LS 行, 系数)` 记录，末尾写 `LSJDONE1`。回读要求相同的块序列和保留行。
变换系数可用于同一基组中满足这些条件的混合向量。带目录的随机读取仍由 MPI 自旋角系数提供。

`mcdhf_mpi --spin-angular-trace` 和 `--spin-angular-verify` 分别写出 `S.spin-angular.io.csv`、`S.spin-angular.bits`。
[MPI 自旋角系数格式和诊断](design-0020-rmcdhf-mcp-io.md)
