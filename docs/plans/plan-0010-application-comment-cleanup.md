# Suite 应用源码注释清理计划

2026-12-03 整理。批次状态以 Suite `6727ace0` 的本地工作树和各批已完成的验证记录为准。后续执行时重新记录实际源码基准。

## 范围

按 `src/apps/` 的程序族分批，覆盖同一目录内的所有生产入口及并列的串行、MPI、OpenMP 变体。以各目录的 CMake 源文件列表和测试注册为准，兼顾目录内仍使用的 Makefile、构建脚本和直接关联的 README 段落。共享库及归档源码另有维护范围。应用名称、历史名称和目标归属见[应用命名与目标归属](../implemented/design-0005-program-naming.md)。

| 处理 | 准则 |
| --- | --- |
| 删除 | 失效的例程名、变量名和文件格式说明，已注释掉的旧实现与调试语句，历史修订记录、普通作者署名及相关文献条目。 |
| 更新 | 仍有用途但描述过时的注释。用当前实现核实矩阵与数组布局、数值公式、输入格式、缓存或续算行为，以及各 rank 的数据所有权和归约顺序。 |
| 保留 | 版权、许可和免责声明原文，仍有效的算法依据、单位、边界条件及分组说明。Fortran 字符串、编译或预处理指令、构建参数、日志输出和交互提示均属于有效内容。 |

清理批次的交付范围为注释、直接关联的文档及确受影响的校验记录。扫描时发现的实现缺陷、接口变动或数值修正单独登记。共享过程已经迁移时，按现行定义核实应用中的说明。[共用过程迁库记录](../archive/plan-0007-shared-application-procedures.md)

## 每批执行流程

1. **建立基准。** 从 Suite 根目录记录 HEAD、目标目录的 Git 状态、CMake 目标和适用的 CTest。
   把实际工作树里的目标文件副本放进工作区的 `temp/tests/`，作为注释清理前的对照。
   核对现有差异，保留进行中的功能修改。
2. **扫描并按调用路径核实。** 查找历史署名、文献、废弃代码、旧符号和重复说明。
   对照当前调用方、输入输出及相关串行和 MPI 分支，再逐段删除或改写。
   通过 README 查找现行说明，必要时移除过时的独立署名或文献条目。
3. **验证有效源码相同。** 逐文件比较清理前后的 Fortran 有效语句，保留字符串字面量、续行和 `!$OMP` 等编译指令。
   识别字符串中的感叹号及成对引号后才能剥离普通注释。
   核对文件清单、格式字面量、条件编译和生成的目标列表。
   对构建脚本中的旧注释，比较清理前后的实际生成结果。
   复核期间出现的并行修改时，逐项确认归属并在批次记录中列出。
   运行限定路径的 `git diff --check`。
4. **同步受影响的校验记录。** 受 SHA-256 溯源保护的应用文件即使只修改注释，也要在现有哈希链后追加已核对的前后摘要，并运行溯源与防篡改测试。
   诊断基线涉及当前批次时，用实际 GNU Fortran Check/Audit 编译结果核对行号、列、消息和次数。
   注释导致的行号移动按已确认位置更新，保留原有警告预算和其他程序的记录。
   依据实测并审查后的差异更新基线。
   涉及完整配置矩阵时使用现有的候选基线流程。
   [MCDHF 溯源检查](../../test/rmcdhf/check_upstream.py) · [注释清理快照](../reference/rmcdhf_app_comment_cleanup_snapshot.json) · [警告基线说明](../../test/f2018/README.md)
5. **构建并运行定向回归。** 用 GNU Fortran 16 构建受影响的全部入口及夹具依赖。
   在 `temp/tests/` 的独立目录下运行现有串行、MPI 和适用的 OpenMP 测试。
   MPI 测试按现有用例采用对应 rank 数。
   应用修改按实际计算入口验证，共享输入输出或模块说明涉及多个消费者时，按实际构建目标核对受影响路径。
   [CTest 注册](../../test/CMakeLists.txt) · [F2018 测试注册](../../test/f2018/CMakeLists.txt)
6. **记录结果。** 列出范围、保留或改写的关键说明、有效源码对照结果、诊断差异、测试和未核定事项。
   标明源码基准及本地测试路径。
   构建与小型回归验证程序行为，物理精度、收敛及生产性能仍采用各自的验收记录。

## 运行示例

在 Suite 根目录用 `rdensity` 批次验证工作流。其他批次替换目标、夹具和 CTest 名称，沿用同一工作区目录约定。

```fish
set -l app_dirs src/apps/rdensity
mkdir -p ../temp/tests
set -l batch_dir (mktemp -d (realpath ../temp/tests)/rdensity-comments.XXXXXX)
or exit 1
set -l build_dir "$batch_dir/build"
git rev-parse --short=8 HEAD
git status --short -- $app_dirs
cp -a $app_dirs "$batch_dir"

# 完成注释清理与有效源码对照后，检查差异并构建
git diff --check -- $app_dirs

set -gx FC (command -v gfortran)
set -gx OMPI_FC $FC
$FC -dumpfullversion
mpifort -dumpfullversion
set -l tools_dir (realpath ../graspkit-tools)
./configure.sh --build-dir "$build_dir" -DGRASP_BUILD_SERIAL_APPS=ON \
    "-DPython3_EXECUTABLE=$tools_dir/.venv/bin/python" "-DRCSFS_TEST_CLI=$tools_dir/.venv/bin/rcsfs"
cmake --build "$build_dir" --target rdensity rdensity_mpi test.rdensity_natural_orbitals --parallel 4

set -l fixture_dir (mktemp -d (realpath ../temp/tests)/rd.XXXXXX)
or exit 1
env TMPDIR="$fixture_dir" PYTHONDONTWRITEBYTECODE=1 ctest --test-dir "$build_dir" \
    -R '^rdensity_' --output-on-failure --no-tests=error
```

## 已处理批次与后续顺序

下表记录已执行的批次。各批有效语句对照和定向回归在当时的工作树上通过，复跑时以当前的构建与测试注册为准。

| 已处理目录 | 已执行的代表性回归 |
| --- | --- |
| `biorthtransform`、`biorthtransform_mpi` | 串行与双进程双正交态回归。 |
| `ci-solver`、`ci-solver_mpi` | 串行与 1、2、4 进程续算，MPI Breit 回归。 |
| `gj`、`hyperfine`、`isotope` | Landé 因子、超精细常数、同位素移位的串行与 MPI 回归，角缓存及 FICAL 单位处理。 |
| `mcdhf`、`mcdhf_mpi` | 串行与 MPI 状态工作流、MCP 路径及身份、CI 阻尼、零范数和源码防篡改。 |
| `rdensity` | 自然轨道单元测试、串行回归及 1、2、4 进程 MPI 回归。 |

本计划整理时，`rdensity` 的源码摘要与登记的警告基线一致。其他已处理程序族中部分文件的当前摘要与登记值不同，包含清理之后的并行源码变更。后续诊断构建应按实际文件与目标核对警告位置、消息及次数。

后续仍按程序族推进。可先扫描 `nucleus`、`wfn-estimator` 的输入与初猜说明，再检查 `spin-angular`、`spin-angular_mpi` 的角系数与 MCP 格式，对齐 `transition`、`transition_mpi`、`transition_phase` 的跃迁接口，最后检查 `jj2lsj` 与 `rlevels` 的后处理说明。
