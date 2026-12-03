# 普通 Fortran 变量语义重命名

**状态：全库未完成。** 2026-12-03 根据当前源码复核，恢复对普通 Fortran 变量语义重命名的跟踪。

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

后续按现行程序族分批。`wfn-estimator` 的应用源码已完成逐作用域核定，见下节。原计划列出的四份 RMCDHF `setcof.f90`，
现行工作对应 [`mcdhf` 轨道势组装](../../src/apps/mcdhf/assemble_orbital_potential_coefficients.f90) 和
[`mcdhf_mpi` 轨道势组装](../../src/apps/mcdhf_mpi/assemble_orbital_potential_coefficients.f90)。
两份实现及其关键字调用按各自计算路径核对。留存但未列入现行 CMake 构建的普通源码另行标注其使用状态。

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

## 完成条件

1. 按当前保留源码重建清单，以文件、作用域和标识符区分实体。对齐已迁移、合并、退役及新增条目。
2. 为每个保留实体记录数值含义、单位或编码、调用方及核定结论。名称准确的实体可以保留，含义未核实的条目继续列为待办。
3. 分批记录改名前后对应关系。核对声明属性、接口及关键字实参、引用、运算顺序和输出契约。按现行 GNU Fortran 16 构建策略选择 Check 和 Release，固定工具链、构建参数、输入及 MPI 进程数进行前后对照。按现行目标和受影响的回归记录覆盖范围。[构建策略](../implemented/design-0002-fortran-build-profiles.md) · [F2018 验收清单](../../test/f2018/required.json)
4. 全部保留实体均有“已重命名”或“核定保留”的结论，且相关验证完成后，才结项。源码风格检查覆盖缩进和语句标签，数值回归覆盖结果一致性。语义命名的覆盖率由逐项清单核定。
[源码风格检查](../../test/f2018/check_fortran_source_style.py)

回归按当前 CTest 注册名称选择，例如 `wfn-estimator_*`、`state_workflow_*` 和 `ci-solver_restart_*`。
部分测试目录仍保留历史程序名，例如 `test/rwfnestimate` 注册的是 `wfn-estimator_*`。
[初猜测试注册](../../test/rwfnestimate/CMakeLists.txt) · [状态工作流与 CI 续算注册](../../test/CMakeLists.txt)
