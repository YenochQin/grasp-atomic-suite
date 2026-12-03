# 普通 Fortran 变量语义重命名

**状态：应用目标已核定 18 项，另有 6 项待完整核定。全库计划仍在进行。** 2026-12-04 更新。

现行范围以 Suite `14face69` 及当前工作树为基线，含 `wfn-estimator` 和 `nucleus`。
本次核对依据顶层与各应用的 CMake 清单，以及开启串行、MPI 和 jj2lsj OpenMP 的新配置所生成的 `f2018-targets.txt`。
[Suite 构建入口](../../CMakeLists.txt)

## 原计划及已完成范围

原计划 `docs/plans/variable_renaming_followup_2026-11-16.md` 的最后版本可在 Git 提交 `79f15cb^` 中查看。
该版本仍将状态记为“第一批完成，全库未完成”。`79f15cb` 整理文档时移除了该文件和索引入口。
同一历史版本中的 `docs/plans/non_csfg_variable_inventory_2026-11-16.md` 保留逐作用域清单。

首批处理了 529 项明确候选，其中 528 项重命名，`pi` 核定保留。原始清单另有 19,579 个作用域实体待核实。
这是第一批结束时的历史数量。后续的重命名、源码退役、合并和新增都需要与当前源码对齐，才能得出现存待核实数量。
`a2ce6c6` 的提交标题写了 “finish naming audit”，该批的说明和差异记录了应用入口、部分共享符号和构建引用的修改，
全库逐项核定仍无完成记录。[第一批映射](../reference/non_csfg_variable_renames_2026-11-16.json) · [已实施的命名批次](../implemented/design-0005-program-naming.md)

## 现行应用与历史名称

以下 24 个应用目标由 19 个源码目录提供。“历史名称”用于查找原清单和提交。现行 CMake 目标与可执行文件同名，源码目录可以包含多个目标。

| 历史名称 | 现行 CMake 目标和可执行文件 | 源码目录 |
| --- | --- | --- |
| 上游 `rnucleus` 的核参数生成职责 | `nucleus` | [`nucleus`](../../src/apps/nucleus/CMakeLists.txt) |
| `rwfnestimate90`、`rwfnestimate`、`wfn-estimate` | `wfn-estimator` | [`wfn-estimator`](../../src/apps/wfn-estimator/CMakeLists.txt) |
| `rangular90`、`rangular90_mpi`，后为 `rangular`、`rangular_mpi` | `spin-angular`、`spin-angular_mpi` | [串行](../../src/apps/spin-angular/CMakeLists.txt) · [MPI](../../src/apps/spin-angular_mpi/CMakeLists.txt) |
| `rmcdhf`、`rmcdhf_mpi` | `mcdhf`、`mcdhf_mpi` | [串行](../../src/apps/mcdhf/CMakeLists.txt) · [MPI](../../src/apps/mcdhf_mpi/CMakeLists.txt) |
| `rci90`、`rci90_mpi`，后为 `rci`、`rci_mpi` 及 `csfs-interact`、`csfs-interact_mpi` | `ci-solver`、`ci-solver_mpi` | [串行](../../src/apps/ci-solver/CMakeLists.txt) · [MPI](../../src/apps/ci-solver_mpi/CMakeLists.txt) |
| `rbiotransform90`、`rbiotransform90_mpi`，后为 `rbiotransform`、`rbiotransform_mpi` | `biorthtransform`、`biorthtransform_mpi` | [串行](../../src/apps/biorthtransform/CMakeLists.txt) · [MPI](../../src/apps/biorthtransform_mpi/CMakeLists.txt) |
| `rtransition`、`rtransition_phase`、`rtransition_mpi` 及其带 `90` 的早期名称 | `transition`、`transition_phase`、`transition_mpi` | [串行](../../src/apps/transition/CMakeLists.txt) · [phase](../../src/apps/transition_phase/CMakeLists.txt) · [MPI](../../src/apps/transition_mpi/CMakeLists.txt) |
| `gj90`、`gj90_mpi` | `gj`、`gj_mpi` | [`gj`](../../src/apps/gj/CMakeLists.txt) |
| `rhfs90`，后为 `rhfs`、`rhfs_mpi` | `hyperfine`、`hyperfine_mpi` | [`hyperfine`](../../src/apps/hyperfine/CMakeLists.txt) |
| `ris4`、`ris4_mpi` 及旧目录中的 `fical` | `isotope`、`isotope_mpi`、`fical` | [`isotope`](../../src/apps/isotope/CMakeLists.txt) |
| `rdensity`，MPI 版为后续新增 | `rdensity`、`rdensity_mpi` | [`rdensity`](../../src/apps/rdensity/CMakeLists.txt) |
| `jj2lsj90`、`jj2lsj` | `jj2lsj_omp` | [`jj2lsj`](../../src/apps/jj2lsj/CMakeLists.txt) |
| `rlevels` | `rlevels` | [`rlevels`](../../src/apps/rlevels/CMakeLists.txt) |

- `nucleus`、`rlevels`、`fical` 和 `jj2lsj_omp` 独立于普通串行和 MPI 构建开关。`GRASP_JJ2LSJ_OPENMP=OFF` 时，`jj2lsj_omp` 仍以同名目标提供串行计算路径。
- `GRASP_BUILD_SERIAL_APPS=ON` 启用表中其余 11 个串行目标，包括 `wfn-estimator` 和 `transition_phase`。配置出 `grasp_mpi` 时启用其余 9 个 MPI 目标。应用局部修改按受影响的目标验证，共享代码修改按实际链接的所有受影响目标验证。
- `nucleus` 生成现行核输入 `nucleus.nml`。涉及核输入的变量清单按现行 NAMELIST 字段和读取器对齐。[核输入生成器](../../src/apps/nucleus/README.md)
- `rmcdhf_mem` 和 `rmcdhf_mem_mpi` 的源码在 `archive/apps/`，退出普通构建。历史 `rmcdhf_orbopt*`、strict/diag 变体、`rangular_omp` 和 CSFG 专用目标均已退役。相关历史条目标记为退役。[RMCDHF 退役范围](../implemented/adr-0002-retire-strict-and-diagnostic-rmcdhf.md) · [应用迁移记录](../implemented/design-0005-program-naming.md)

### 应用核定进度

| 进度 | 应用目标 |
| --- | --- |
| 已完成直接编译源码的逐作用域核定（18 项） | `wfn-estimator`、`spin-angular`、`spin-angular_mpi`、`mcdhf`、`mcdhf_mpi`、`ci-solver`、`ci-solver_mpi`、`biorthtransform`、`biorthtransform_mpi`、`transition`、`transition_phase`、`transition_mpi`、`gj`、`gj_mpi`、`hyperfine`、`hyperfine_mpi`、`isotope`、`isotope_mpi` |
| 待补齐逐作用域清单和前后对照（6 项） | `nucleus`、`fical`、`rdensity`、`rdensity_mpi`、`jj2lsj_omp`、`rlevels` |

进度以各目标的逐作用域清单和验证记录为准。已有的局部重命名随相关目标复核，共享库按定义作用域另行跟踪。

## 共享库及后续批次

原清单中的基础库按现行目录对齐，再核对每个过程的实际归属。

| 历史源码目录 | 现行主要源码目录 | 现行 CMake 链接目标 |
| --- | --- | --- |
| `libmod` | [`src/lib/grasp_shared`](../../src/lib/grasp_shared/CMakeLists.txt) | `grasp_shared` |
| `lib9290` | [`src/lib/core`](../../src/lib/core/CMakeLists.txt) | `core` |
| `libdvd90` | [`src/lib/davidson_eigensolver`](../../src/lib/davidson_eigensolver/CMakeLists.txt) | `davidson_eigensolver` |
| `libmcp90` | [`src/lib/breit_angular_support`](../../src/lib/breit_angular_support/CMakeLists.txt) | `breit_angular_support` |
| `librang90` | [`src/lib/spin_angular`](../../src/lib/spin_angular/CMakeLists.txt) | `spin_angular` |
| `mpi90` | [`src/lib/mpi`](../../src/lib/mpi/CMakeLists.txt) | `grasp_mpi` |

历史应用副本迁入共享库后，按现行定义作用域登记一次，再列出各变体的消费关系。
角系数、CI、MCDHF 的共享目录分别为 [`spin-angular_support`](../../src/lib/spin-angular_support/CMakeLists.txt)、
[`ci-solver_common`](../../src/lib/ci-solver_common/CMakeLists.txt) 和 [`mcdhf_common`](../../src/lib/mcdhf_common/CMakeLists.txt)，
链接目标仍分别为 `rangular_support`、`rci_common` 和 `rmcdhf_common`。
双正交与跃迁分别核对 [`biorthogonal_common`](../../src/lib/biorthogonal_common/CMakeLists.txt)、
[`transition_common`](../../src/lib/transition_common/CMakeLists.txt) 和 [`transition_serial`](../../src/lib/transition_serial/CMakeLists.txt)。
生产 CSF 输入按现行 V3 描述符和 Fortran 调用端核对，Rust 端保留现行 FFI 契约。[共用过程迁库记录](../archive/plan-0007-shared-application-procedures.md) · [现行 CSF 输入](../implemented/design-0001-native-csf-descriptors.md)

原计划列出的四份 RMCDHF `setcof.f90` 对应现行的
[`mcdhf` 轨道势组装](../../src/apps/mcdhf/assemble_orbital_potential_coefficients.f90) 和
[`mcdhf_mpi` 轨道势组装](../../src/apps/mcdhf_mpi/assemble_orbital_potential_coefficients.f90)，两份实现已随应用批次核定。
留存但未列入现行 CMake 构建的普通源码另行标注其使用状态。

## wfn-estimator 批次

`045f36c` 在径向递推例程中将四个分量采样权重 `b1` 至 `b4` 改名。
文档整理提交 `79f15cb` 的源码仍保留 `tbh`、`pjm1`、`c1` 等局部变量。
2026-12-03 已按分量、变换坐标导数、径向网格偏移及矩阵求解角色改名 71 个标识符。
同配置下，点核、有限核及 Ni/Zn 高角动量夹具生成的四份初猜波函数逐字节一致。7 项定向 CTest 通过。
[当年的抽查记录](../reviews/evidence-0016-fortran-source-and-readme-review.md) · [现行径向递推](../../src/apps/wfn-estimator/integrate_homogeneous_radial_segment.f90)

在上述径向递推批次基础上，2026-12-03 逐作用域复核了该应用构建所用的全部 18 份 Fortran 源码。
265 个声明实体中，本批重命名 118 个，核定保留 147 个。名称映射、保留依据和源码摘要按 23 个作用域登记。
[逐作用域命名清单](../reference/wfn_estimator_variable_names_snapshot.json)

| 位置 | 已处理的命名内容 |
| --- | --- |
| [齐次径向方程求解](../../src/apps/wfn-estimator/solve_homogeneous_radial_equation.f90) | 分别命名主量子数、目标节点数、匹配点两侧的分量、束缚能上下界和径向范数平方。 |
| [径向尾部积分](../../src/apps/wfn-estimator/integrate_radial_tail.f90) | 区分向内积分起点、相对静能的轨道能量、衰减常数、级数阶数和大小分量求和。 |
| [初猜分派](../../src/apps/wfn-estimator/generate_initial_radial_wavefunctions.f90) · [氢样初猜](../../src/apps/wfn-estimator/estimate_hydrogenic_orbitals.f90) | 区分方法编号、选中的子壳层、轨道索引和复估屏蔽常数的选择。 |
| [TOML 头文件读取](../../src/apps/wfn-estimator/wfn_estimator_input.f90) | 用途对应到头文件路径、C 接口返回的三项计数、轨道量子数表和解析状态。 |

按同配置前后对照，逐作用域核对了类型、形状、属性、初值、语句及运算顺序。GNU Fortran 16.2.1 的 Check 和 Release 各通过
8 项定向 CTest。每种配置对照 12 个算例，覆盖点核、有限核、Thomas–Fermi、屏蔽氢样、自定义核电荷、保存轨道导入、
Ni/Zn 高角动量、调试和摘要输出，以及复估屏蔽常数。24 份初猜波函数及生成的摘要和调试文件逐字节一致，控制台只排除了计时字段后对照一致。

后续按现行保留目标逐文件对照其他应用和共享库，仍需核定这些实体后才能全库结项。

## spin-angular 与 spin-angular_mpi 批次

2026-12-03 已核定两个应用目标直接编译的全部 26 份 Fortran 源码，共 52 个作用域。
原有 493 个声明实体中，重命名 200 个、核定保留 293 个。六处复用的索引或偏移拆为独立名称，分别表达各自所指的数组和记录。
串行目录中未列入当前构建的 `numeric_constants.f90` 单独登记。共享库中的声明随其定义模块核定。
[逐作用域命名清单](../reference/spin_angular_variable_names_snapshot.json)

| 位置 | 已处理的命名内容 |
| --- | --- |
| [串行角系数生成](../../src/apps/spin-angular/compute_mcp_angular_coefficients.f90) · [MPI 角系数生成](../../src/apps/spin-angular_mpi/compute_mcp_angular_coefficients_mpi.f90) | 区分 bra 列、ket 行、稀疏矩阵位置、积分标签、贡献索引和各多极秩的角系数计数。 |
| [串行内存排序](../../src/apps/spin-angular/sort_mcp_coefficients_in_memory.f90) · [MPI 分片排序](../../src/apps/spin-angular_mpi/sort_mcp_coefficients.f90) | 区分排序记录位置、同一径向积分的分组边界、轨道标签和诊断报告使用的多极秩。 |
| [串行角系数缓存](../../src/apps/spin-angular/rangular_reuse.f90) | 区分哈希桶、缓存项、键字偏移、贡献偏移、轨道映射和命中统计。 |
| [串行临时文件](../../src/apps/spin-angular/open_temporary_mcp_channels.f90) · [MPI 稀疏结构](../../src/apps/spin-angular_mpi/write_mcp_sparsity.f90) | 区分 MCP 通道号、输出前缀、对称块编号和稀疏项索引。 |

GNU Fortran 16.2.1 的 Check 和 Release 各通过 9 项定向 CTest。两种配置分别完成 11 组改名前后对照，覆盖串行和 MPI 1、2、4 ranks、
全相互作用、一阶限制、串行缓存与 LBL 复用。串行 MCP 及缓存统计文件逐字节一致。MPI 分片先通过结构和批次一致性校验，
仅将文件头与完成标记中由运行时钟生成的批次号归一化，其余字节一致。

## mcdhf 与 mcdhf_mpi 批次

2026-12-03 已核定两个应用目标直接编译的 48 份 Fortran 源码，共 76 个作用域。
原有 899 个声明实体中，重命名 396 个，核定保留 503 个。另拆出 10 个索引或编号，用于分开旧变量在不同循环中的用途。
共享库中的声明按定义模块另行核定。[逐作用域清单与来源快照](../reference/rmcdhf_app_local_names_snapshot.json)

| 位置 | 已处理的命名内容 |
| --- | --- |
| [串行轨道势组装](../../src/apps/mcdhf/assemble_orbital_potential_coefficients.f90) · [MPI 轨道势组装](../../src/apps/mcdhf_mpi/assemble_orbital_potential_coefficients.f90) | 区分当前轨道在积分标签中的出现次数、单电子伙伴轨道索引、打包势标签及按密度收缩后的系数。 |
| [串行 Hamiltonian 组装](../../src/apps/mcdhf/assemble_hamiltonian_block.f90) · [MPI Hamiltonian 组装](../../src/apps/mcdhf_mpi/assemble_hamiltonian_block.f90) | 区分 CSF 轨道占据数、积分多极秩、直接和交换径向积分、稀疏矩阵位置。 |
| [串行 Lagrange 乘子](../../src/apps/mcdhf/calculate_lagrange_multipliers.f90) · [MPI Lagrange 乘子](../../src/apps/mcdhf_mpi/calculate_lagrange_multipliers_mpi.f90) | 区分轨道更新顺序、轨道对索引、径向势分量及 MPI 归约后的乘子值。 |
| [MPI MCP 读取](../../src/apps/mcdhf_mpi/rmcdhf_mcp_io.f90) · [MPI 密度收缩](../../src/apps/mcdhf_mpi/mcp_density_contractions.f90) | 区分目录缓存索引、文件偏移、稀疏列位置、分批读取计数和收缩工作区容量。 |

逐作用域核对了声明属性、接口、初始化和运算语句。GNU Fortran 16.2.1 的 Check 和 Release 各通过 10 项定向 CTest，
覆盖串行 MCP 身份检查、MPI 收缩和乘子回归、选根权重及来源快照校验。Check 与 Audit 中的 47 个现有告警身份已按现行名称和位置核对。
改名前后用同一套初猜、MCP 和交互输入固定运行两轮 SCF。两种构建各比较 6 组运行，覆盖串行、MPI 1/2/4 ranks，
以及 2 ranks 下单条记录和最大读取批量。12 组 `.mix`、`.wfn` 和适用的 MPI 逐位验证记录全部逐字节一致。

## ci-solver 与 ci-solver_mpi 批次

2026-12-04 以 `00661c0b` 为改名前基线，核定了两个应用目标直接编译的 41 份 Fortran 源码，共 46 个含声明的作用域。
原有 605 个声明实体中，重命名 285 个，核定保留 320 个。另为复用的索引和输入选项引入 18 个名称。
早期批次已命名的变量按现行含义核对。共享库中的声明随其定义模块核定。
[逐作用域命名清单](../reference/ci_solver_variable_names_snapshot.json)

| 位置 | 已处理的命名内容 |
| --- | --- |
| [串行 Hamiltonian 组装](../../src/apps/ci-solver/assemble_hamiltonian_block.f90) · [MPI Hamiltonian 组装](../../src/apps/ci-solver_mpi/assemble_hamiltonian_block.f90) | 区分 bra/ket CSF、角系数、闭壳层 Breit 轨道、矩阵元累加值和续算记录内的稀疏项。 |
| [串行本征求解](../../src/apps/ci-solver/diagonalize_hamiltonian_block.f90) · [MPI 本征求解](../../src/apps/ci-solver_mpi/diagonalize_hamiltonian_block.f90) | 区分局部矩阵行、所选能级、主导 CSF、LAPACK 返回状态、矩阵存储量及 Davidson 工作区位置。 |
| [串行续算定位](../../src/apps/ci-solver/assemble_ci_matrix.f90) · [MPI 续算定位](../../src/apps/ci-solver_mpi/assemble_ci_matrix.f90) · [MPI 续算汇总](../../src/apps/ci-solver_mpi/assemble_ci_matrix_from_restart.f90) | 区分续算记录数、前序块各 rank 的行数、跨 rank 统计与对角能量和。 |

逐作用域反向映射了 3,388 条 Fortran 逻辑语句，核对了声明属性、位置实参、计算顺序、I/O 记录与输出字面量。
GNU Fortran 16.2.0 的 Check 和 Audit 分别复核了 28 和 29 个已有告警，更新了 CI 源码的告警身份。
使用 OpenBLAS 后端，Check 和 Release 各通过 23 项定向 CTest。两种配置各做 13 组改名前后对照，覆盖串行与 MPI 1、2、4 ranks、从头计算、续算、
QED 自能和 Breit 相互作用。混合系数、摘要与计算日志逐字节一致。串行续算文件逐字节一致，MPI 续算分片
通过逐次运行的标识一致性检查，其余记录内容相同。控制台对照归一化了计时和工作目录字段，并按行比对 MPI 输出。

## biorthtransform 与 biorthtransform_mpi 批次

2026-12-04 以 `00661c0b` 中的双正交应用源码为基线，核定了两个目标直接编译的 32 份 Fortran 源码，共 32 个含声明的作用域。
原有 503 个声明实体中，重命名 196 个，核定保留 307 个。拆分复用的索引、路径长度和交互选项时另引入 25 个名称。
串行目录的 `one_electron_occupation_allowed.f90` 未列入现行 CMake 目标，已在清单登记。共享库中的声明随其定义模块核定。
[逐作用域命名清单](../reference/biorthtransform_variable_names_snapshot.json)

| 位置 | 已处理的命名内容 |
| --- | --- |
| [串行 κ 分组](../../src/apps/biorthtransform/prepare_biorthogonal_subshells.f90) · [MPI κ 分组](../../src/apps/biorthtransform_mpi/prepare_biorthogonal_subshells.f90) | 区分排序位置、全轨道表索引、κ 组和组内轨道位置，并标明轨道顺序检查比较的是主量子数。 |
| [串行角系数写入](../../src/apps/biorthtransform/write_biorthogonal_mcp.f90) · [MPI 角系数读取](../../src/apps/biorthtransform_mpi/read_biorthogonal_mcp.f90) | 区分初末态编号、CSF 对、组内轨道对标签、角系数记录和缓存的 κ 组计数。 |
| [串行轨道变换](../../src/apps/biorthtransform/transform_orbital_sets.f90) · [MPI CI 反变换](../../src/apps/biorthtransform_mpi/transform_ci_coefficients.f90) | 将 κ 分组与总角动量对称块区分开，标明轨道旋转矩阵的位置和 MPI 归约前的局部系数。 |

逐作用域反向映射后，2,687 条逻辑语句一致。GNU Fortran 16.2.0 使用 OpenBLAS 后端，改名前后的 Check 和 Release
各通过 15 项定向 CTest。Check 和 Audit 分别核对了 32 个本机编译告警。另将 GNU Fortran 16.2.1 基线中
本机未复现的四个旋转偏移告警映射到现行语句，沿用已有告警预算。

Check 和 Release 各完成 32 组改名前后对照，覆盖串行、MPI 1、2、4 ranks、正序和逆序轨道、初态或末态多出轨道、
缓存复用、限定总角动量、CI 输入和临时缓存。变换后的径向波函数、混合系数、配对清单及适用的角系数缓存逐字节一致。
控制台按进程和输出流对照，归一化了时间、工作目录和行尾空格。

## transition、transition_phase 与 transition_mpi 批次

2026-12-04 以 `00661c0b` 和工作树已有的应用注释改动为基线，核定了三个目标直接编译的 10 份 Fortran 源码。
常规和相位串行入口调用同一共享驱动，两个入口均无本地声明。MPI 的 9 个含声明的作用域中，48 个原有声明实体
有 36 个重命名、12 个核定保留，并为原本复用的索引、字符和选项拆出 8 个变量。共享驱动和公共过程随定义库另行核定。
[逐作用域命名清单](../reference/transition_variable_names_snapshot.json)

| 位置 | 已处理的命名内容 |
| --- | --- |
| [MPI 多极输入](../../src/apps/transition_mpi/read_multipole_options.f90) · [计算设置](../../src/apps/transition_mpi/read_transition_options.f90) | 区分输入列、标记起止、E/M 类型、多极秩字符、M1/E2 的不同 J 限制以及光速和径向网格选项。 |
| [初态描述符](../../src/apps/transition_mpi/load_initial_transition_basis.f90) · [末态描述符](../../src/apps/transition_mpi/load_final_transition_basis.f90) · [基组合并](../../src/apps/transition_mpi/merge_transition_basis_records.f90) | 区分 CSF、子壳层槽位、轨道索引、闭壳层计数、路径前缀和合并状态。 |
| [MPI 入口和振幅归约](../../src/apps/transition_mpi/rtransition_mpi_main.f90) | 区分初末态名和配对文件、各进程局部振幅以及归约后的主分量和 Babushkin 分量。 |

逐作用域反向映射后，466 条 Fortran 逻辑语句一致。GNU Fortran 16.2.0 使用 OpenBLAS，改名前后的 Check 和 Release
各通过 14 项定向 CTest。两个配置各完成 50 组前后对照，覆盖常规串行、相位串行和 MPI 1、2、4 ranks，包含初末态
交换、缓存复用、小振幅、CI 输入、高阶多极、不同 J 限制、网格设置和错误的多极输入重试。跃迁 CSV 和适用的角系数
缓存逐字节一致。标准输出和错误输出按进程对照，归一化了计时、工作目录和行尾空格。
本机 Check 和 Audit 各复现一条既有的 `mpi_logical` 未使用告警，前后诊断相同。

## gj 与 gj_mpi 批次

2026-12-04 以 `00661c0b` 为改名前基线，核定了两个目标直接编译的 10 份 Fortran 源码，共 10 个作用域。
原有 136 个声明实体中，重命名 68 个，核定保留 68 个。另拆出 8 个原先复用的轨道索引、输入状态和选项。
其中 5 份源码由 `gj`、`gj_mpi`、`hyperfine` 和 `hyperfine_mpi` 共用，按定义文件登记一次。
[逐作用域命名清单](../reference/gj_variable_names_snapshot.json)

| 位置 | 已处理的命名内容 |
| --- | --- |
| [串行收缩](../../src/apps/gj/compute_gj_only.f90) · [MPI 收缩](../../src/apps/gj/compute_gj_only_mpi.f90) · [报告](../../src/apps/gj/write_lande_g_factors.f90) | 区分建表和对角贡献的轨道索引、CSF 的 `2J+1`、混合系数位置、归一化前的约化矩阵元和最终无量纲的 Landé 因子。 |
| [串行入口](../../src/apps/gj/gj.f90) · [MPI 入口](../../src/apps/gj/gj_mpi.f90) | 区分默认设置选择、CI 混合文件选择、MPI 命令行解析状态及交互式态名读入状态。 |
| [共用混合系数读取](../../src/apps/hyperfine/read_mixing_blocks.f90) · [单电子角因子](../../src/apps/hyperfine/hyperfine_one_electron_element.f90) · [径向积分](../../src/apps/hyperfine/hyperfine_radial_integral.f90) | 区分块内根编号和全局能级位置、普通与反常磁矩的角因子，以及径向积分涉及的两个轨道索引。 |

逐作用域反向映射后，641 条 Fortran 逻辑语句一致。GNU Fortran 16.2.0 的 Check 和 Audit 分别核对了 8 和 12 条已有告警，
已按现行名称和位置更新告警身份。

使用 OpenBLAS 后端，改名前后的 Check 和 Release 各通过 9 项定向 CTest。两种配置各做 23 组 Landé 因子和
9 组超精细结构的前后对照，覆盖串行、MPI 1、2、4 ranks、MCDHF 和 CI 输入、根重排与筛选，以及 MPI 命令行和串行调试输出。
Landé 因子报告、超精细报告及适用的调试文件逐字节一致。控制台按进程对照，归一化了计时、工作目录和行尾空格。
两种配置下，四个 Landé 夹具在改名前后与各 MPI 进程数分别作串行数值比较，48 组均满足现有回归公差。

## hyperfine 与 hyperfine_mpi 批次

2026-12-04 以 `00661c0b` 和 GJ 批次的共用源码为改名前基线。两个目标直接编译的 13 份 Fortran 源码中，
5 份沿用 GJ 批次的核定结果，其余 8 份在本批逐作用域核定。7 个含声明的作用域中，203 个原有声明实体有
80 个重命名、123 个核定保留，另为原先复用的索引、选项和输入状态拆出 6 个变量。
`write_input_summary` 使用导入的状态，例程内无本地声明。
[本批逐作用域命名清单](../reference/hyperfine_variable_names_snapshot.json) · [GJ 共用源码清单](../reference/gj_variable_names_snapshot.json)

| 位置 | 已处理的命名内容 |
| --- | --- |
| [串行矩阵元](../../src/apps/hyperfine/calculate_hyperfine_matrix_elements.f90) · [MPI 矩阵元](../../src/apps/hyperfine/calculate_hyperfine_matrix_elements_mpi.f90) | 区分建表、对角贡献和占据数筛选的轨道索引，明确 CSF 的 `2J+1`、能级混合系数偏移、普通与反常磁矩贡献、MPI 归约长度及以 Hartree 表示的 F 分辨矩阵元。 |
| [核因子](../../src/apps/hyperfine/hyperfine_nuclear_factors.f90) · [报告路径](../../src/apps/hyperfine/open_summary_file.f90) · [能级格式化](../../src/apps/hyperfine/write_hyperfine_energies.f90) | 区分 MHz 换算因子、约化核矩、对角与非对角报告路径，以及 Hartree、波数和 eV 的输出值。 |
| [串行入口](../../src/apps/hyperfine/hyperfine_main.f90) · [MPI 入口](../../src/apps/hyperfine/hyperfine_mpi_main.f90) | 区分默认设置与 CI 混合文件选择、命令行解析与交互态名读入状态，以及用于 MPI 最大值归约的计时缓冲区。 |

逐作用域反向映射后，883 条 Fortran 逻辑语句一致。GNU Fortran 16.2.0 的 Check 和 Audit 分别核对了 16 和 18 条已有告警，
告警身份已按现行名称和位置更新。

使用 OpenBLAS 后端，改名前后的 Check 和 Release 各通过 5 项定向 CTest。两种配置各做 31 组前后对照，覆盖串行和
MPI 1、2、4 进程、核自旋 0、1/2、1、Ni 的 MCDHF 和 CI 输入、CI 根重排及单根相位反转、MPI 命令行和串行调试。
对角与非对角报告及适用的调试文件逐字节一致。控制台按进程对照，归一化了时间戳、计时、运行目录和行尾空格。
每种配置另做 48 组同版本串行与 MPI 的 A、B 和 F 分辨矩阵元对照，均满足现有回归公差。
当前程序流程未调用的 `write_hyperfine_energies` 通过独立驱动验证，两目标在模式 0 至 3 下的两份报告均逐字节一致。

## isotope 与 isotope_mpi 批次

2026-12-04 以 `00661c0b` 和当时的工作树为改名前基线，核定两个目标直接编译的 33 份 Fortran 源码，
其中 22 份共用源码按定义文件登记一次。`fical` 对应同目录的独立目标。
37 个含声明的作用域共有 683 个原有声明实体，重命名 285 个、核定保留 398 个，另为原先复用的索引、状态、
选项和拟合中间变量拆出 13 个变量。`configure_debug_output` 无本地声明。
[逐作用域命名清单](../reference/isotope_variable_names_snapshot.json)

| 位置 | 已处理的命名内容 |
| --- | --- |
| [串行入口](../../src/apps/isotope/isotope_main.f90) · [MPI 入口](../../src/apps/isotope/isotope_mpi_main.f90) · [混合系数读取](../../src/apps/isotope/read_mixing_blocks.f90) | 区分默认设置、CI 混合文件选择、输入状态、对称块内的计数和全局混合向量偏移。 |
| [角系数缓存](../../src/apps/isotope/open_isotope_shift_angular_cache.f90) · [场移收缩](../../src/apps/isotope/calculate_field_shift_factors_mpi.f90) · [比质量移收缩](../../src/apps/isotope/calculate_specific_mass_shift_mpi.f90) | 区分缓存尾部的格式标记、基组标识和算符类型，明确 CSF 行列、占据数筛选、对角轨道和相对论反冲项。 |
| [密度拟合](../../src/apps/isotope/fit_electron_density.f90) · [正常质量移径向积分](../../src/apps/isotope/normal_mass_shift_radial_integral.f90) · [MPI 计算与报告](../../src/apps/isotope/calculate_isotope_shifts_mpi.f90) | 区分拟合半径、矩阵、残差和有效场移系数，明确径向导数与角向项、轨道积分表索引和缓存广播标志。 |

逐作用域反向映射后，2735 条 Fortran 逻辑语句一致。GNU Fortran 16.2.0 的 Check 和 Audit 分别核对了
91 和 119 条既有告警，告警预算按现行名称和位置更新。

使用 OpenBLAS 后端，改名前后的 Check 和 Release 各通过 9 项定向 CTest。每种配置另完成 44 组成功的前后对照，
涵盖串行和 MPI 1、2、4 进程、氢样接触密度、Ni 的 MCDHF 和 Breit CI 输入、CI 根重排和相位反转、高阶场移、
角系数缓存生成及复用、MPI 命令行和串行调试。报告、缓存与适用的调试文件逐字节一致。控制台按进程对照，
归一化了时间戳、计时、运行目录和行尾空格，以及运行时数组临时量诊断中的源码行号和形参名。
每种配置另做 66 组同版本串行与 MPI 数值对照，均满足现有回归公差。

只有旧 `.ris4` 文件名的缓存可在串行流程中复用。MPI 在 1、2、4 进程下均能识别这类缓存，
随后按新 `.isotope` 文件名重新打开并返回状态 2，改名前后均复现。当前流程未调用的能级格式化例程通过独立驱动
验证了模式 0 至 3 的输出。旧输入摘要例程中已存在的未初始化截断值记录在命名清单。

## 完成条件

1. 按当前保留源码重建清单，以文件、作用域和标识符区分实体。对齐已迁移、合并、退役及新增条目。
2. 为每个保留实体记录数值含义、单位或编码、调用方及核定结论。名称准确的实体可以保留，含义未核实的条目继续列为待办。
3. 分批记录改名前后对应关系。核对声明属性、接口及关键字实参、引用、运算顺序和输出契约。按现行 GNU Fortran 16 构建策略选择 Check 和 Release，固定工具链、构建参数、输入及 MPI 进程数进行前后对照。按现行目标和受影响的回归记录覆盖范围。[构建策略](../implemented/design-0002-fortran-build-profiles.md) · [F2018 验收清单](../../test/f2018/required.json)
4. 全部保留实体均有“已重命名”或“核定保留”的结论，且相关验证完成后，才结项。源码风格检查覆盖缩进和语句标签，数值回归覆盖结果一致性。语义命名的覆盖率由逐项清单核定。
[源码风格检查](../../test/f2018/check_fortran_source_style.py)

回归按当前 CTest 注册名称选择，例如 `wfn-estimator_*`、`state_workflow_*` 和 `ci-solver_restart_*`。
部分测试目录仍保留历史程序名，例如 `test/rwfnestimate` 注册的是 `wfn-estimator_*`。
[初猜测试注册](../../test/rwfnestimate/CMakeLists.txt) · [状态工作流与 CI 续算注册](../../test/CMakeLists.txt)
