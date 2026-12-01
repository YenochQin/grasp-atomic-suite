# 候选版共享库与 Linux 部署回归

2026-11-30，Suite 候选提交 `ec4e727fe79a91affb03bc6da5dd54fc6765f0f9` 在单节点 Linux x86_64 上通过全部 72 项定向 CTest，失败和跳过均为零。GNU Fortran 和 `mpifort` 的编译器均为 16.2.1，Open MPI 为 5.0.11，三组配置均通过 OpenBLAS 的 BLAS/LAPACK LP64 运行探针。[实施计划](../archive/plan-0004-f2018-follow-up-validation.md)

| 构建 | MPI 与 jj2lsj 后端 | CTest | 额外 MPI 计数观测 |
| --- | --- | ---: | --- |
| F2018 Check | MPI 开启，OpenMP 开启 | 33/33 | 3 次正常运行，12 次预期中止 |
| F2018 Release | MPI 开启，OpenMP 开启 | 33/33 | 3 次正常运行，12 次预期中止 |
| F2018 Check | MPI 关闭，独立编译的串行后端 | 6/6 | — |

**MPI 计数、空分区与分块。** 1、2、4 ranks 均接受零计数、上界 2,147,483,647 及恰好达到上界的累计位移，并成功完成所有 rank 都为空的 `Allgatherv`。每个布局由最后一个 rank（依次为 0、1、3）分别注入负计数、上界加一、累计位移溢出和负的汇总计数。共 24 次都打印对应源诊断，由注入 rank 触发 `MPI_Abort`，启动器退出码均为 1。描述符广播覆盖逐列、跨步、末批不满和零列，另验证单 rank 错误与跨 rank 形状不一致的失败路径。索引 MCP 在 2、4 ranks 下分别读回一个有数据的分片和其余空分片。[计数实现](../../src/lib/mpi/mpi_element_counts.f90) · [描述符广播夹具](../../test/descriptor_collectives.f90) · [空分片夹具](../../test/f2018/sparse_empty_rank.f90)

**接口边界。** 目标机的 `mpi_f08` 默认整数版 `MPI_Bcast` 通过 2-rank 运行。传入 `1_MPI_COUNT_KIND` 的同一调用在编译时报告缺少匹配重载。本次签收覆盖默认整数接口、宽整数算术检查和有界分块。上界观测仅检查计数及位移算术，实际通信使用小载荷或空缓冲。[MPI 消息契约](../../test/f2018/mpi_contracts.f90)

**共享库调用链。** 两种 MPI 构建均通过数组分配与所有权、V3 描述符生命周期和第 8,192/8,193 行、混合流写出与失败传播、Davidson 近简并双根及重启、Breit 径向与错误输入回归。角系数的全相互作用和一阶限制两组夹具在 1、2、4 ranks 与串行逐 CSF 对比较，带符号系数最大绝对差均为 0。[描述符用例](../../test/test_native_descriptors.py) · [角系数对照](../../test/rangular/test_pair_coefficients.py) · [共享库回归入口](../../test/f2018/CMakeLists.txt)

**jj2lsj 转换。** 启用 OpenMP 的两组构建均以 1、2、4、4 线程对照标量结果。独立关闭 OpenMP 的构建使用串行后端。三组各通过 48 次有符号双精度系数和文件比较，并通过正交性、截断、变换缓存重放及唯一标签检查。回传的构建特性和 CTest 参数分别确认 `--openmp=1`、`1`、`0`。[线程回归](../../test/jj2lsj/check.py)

回传件位于工作区 `temp/plan-0004/deployment-results.tar.gz`，SHA-256 为 `d42cc10018935e1bcf0feb65d46317e4a8266559c9d7b6e16b3d73bc14f0f1ce`。包内清单覆盖的 74 份文件均已复核，源码及修复后的离线依赖包摘要与本地留档一致。各配置的 `ctest.xml`、`ctest.log` 和 `counts-*.log`（MPI 构建）保存逐项结果与退出诊断。本次签收范围为上述三组定向回归，候选版完整 24 配置矩阵另行签收。
