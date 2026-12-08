# 储能设备热扩散试验复核

热工试验人员可以离线回放储能设备平面截面在充能、稳态负载和卸载冷却期间的温度分布。每个阶段结束后可查看热点、局部超温和各条热量路径，保存运行断点，也可以用同一份计划继续已完成部分。示例使用合成材料与工况，供台架软件验证。

## 构建与运行

需要 Linux 上的 Clang 14、CMake、Make 和 C++17 标准库。ASan 构建需要 Clang 14 AddressSanitizer 运行库。

```sh
cmake -S . -B build -DCMAKE_CXX_COMPILER=clang++-14 -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure
mkdir -p run-output
build/thermal-replay fixtures/rack.plan --output run-output/ramp --stop-after ramp
build/thermal-replay fixtures/rack.plan --output run-output/full --resume run-output/ramp/checkpoint.txt
```

`--stop-after` 接受阶段名，并在该阶段结束后保存结果。恢复时要使用与断点对应的原计划文件。输出目录必须是新目录，父目录必须存在。多个进程写同一目录会争用同一个暂存位置，先持有者负责发布，后到者会报错。进程被强制终止后，若留下同名 `.pending` 目录，确认没有进程再写入后可清理该暂存目录或另选输出位置。同一套二进制、输入和执行环境下，逐阶段恢复与完整运行生成相同的结果。校验和用于发现截断和意外损坏。

## 计划格式

计划为本地纯文本，记录按空白分词，`#` 起为注释。几何声明在第一个阶段之前。名称区分大小写，可用 ASCII 字母、数字、点、下划线与连字符，最多 48 字符。绝对温度用 K。下表中的起止坐标为左闭右开区间，索引从 0 开始。

| 记录 | 字段（按顺序） |
|---|---|
| `thermal-plan` | 版本号 1 |
| `mesh` | x、y 方向单元数，宽、高、厚度（m） |
| `step` | 每个阶段内的步长（整数 ms） |
| `zone` | 名称，x 起止、y 起止，两个方向的导热率（W/m/K），体积热容（J/m³/K），初始温度及超温阈值（K） |
| `patch` | 名称，面向 `west`、`east`、`south` 或 `north`，面段起止索引 |
| `phase` | 名称，持续时间（整数 ms） |
| `power` | 分区名，体积发热率（W/m³） |
| `edge` | 面段名，边界类型及参数 |
| `end` | 结束当前阶段 |

矩形材料区必须无重叠地覆盖全网格。边界面段须覆盖四边，东西边按 y 索引，南北边按 x 索引。角单元有两个不同的外露面。每个阶段必须给每个分区和面段各分配一次条件。边界支持 `insulated`、`temperature K`、`flux W/m²` 和 `convection K W/m²/K`，正热流进入试件。阶段结束处可能产生短步，下一阶段从这个时点启用新的输入。计划最多 262,144 个单元、7 天及十亿单元步，分区、面段与阶段各最多 256 个。输入校验或求解失败时命令退出并保留已有输出。

## 结果解释

- `summary.csv` 记录每阶段每材料区的相对 273.15 K 热库存、发热量、边界净入热、来自相邻区的净入热及平衡残差。全域统计时，分区交换项应相消。热点包含起始和每步步末样本，同温时取最早时点及行优先排列的第一个单元。
- `first_over_ms` 是阶段内温度严格高于阈值的首个样本时刻，空值表示没有超温样本。`cell_s_over` 把每步步末超温单元数乘以该步时长后求和，含义与旧版完全一致（只认步末样本）。
- `dose_K_cell_s` 是按分区（材料区）积分的超温剂量，单位 **K·单元·秒**：对每个单元取 `max(T(t)-limit, 0)` 随时间积分，再把区内所有单元相加。每个时步用新旧两个步端点温度做分段线性插值，正差值的截尾积分有精确闭式（两端都超限为梯形；跨限时为三角形），因此既不是峰值乘整个阶段，也不依赖步末是否恰好超限。它与 `cell_s_over` 并列保留：后者是“超温单元·秒”的计数指标，前者还计量超出限温的幅度。
- `patches.csv` 按阶段和物理面段拆解热流。材料区净边界热等于所属外露面上的累计能量，总边界热与面段汇总一致。
- `field.csv` 包含末时刻的单元中心位置和温度。`checkpoint.txt` 同时保存末场和已完成阶段的台账（含每阶段每区的剂量累加值，断点续算后 `summary.csv` 与不间断运行逐字节一致）。
- `dose.csv` 给出每个阶段×分区的剂量及其可信状态；`dose_ladder.csv` 给出时间加密阶梯上的逐档剂量与相邻档差值。未指定预算时所有行状态为 `not_checked`。

求解器采用守恒的面通量、相邻半单元串联热阻，以及后向欧拉推进。在同一个离散时步上核对计算出的库存增量与发热、散热和区域交换。粒度应由空间和时间收敛试验确定，避免用粗步长解读短热脉冲。

## 超温剂量的误差预算与确认

粗步长可能漏掉常规步内部的短时超限（例如短高功率脉冲，或邻区传热使某单元在一步内先超后落）。剂量的时间离散误差通过**只加密时间、不改变空间网格**的 refinement 阶梯估计：以计划步长为第 0 档（factor=1，直接采用台账剂量），随后把每个宏观步等分为 2、4、8… 个后向欧拉子步重新独立回放，得到各档剂量 `D_k`。对一阶时间格式， finest 档的剩余误差用相邻档差 `|D_k-D_{k-1}|` 估计（二分加密时一阶格式的细档误差与该差值同量级）。

```sh
build/thermal-replay fixtures/dose_pulse.plan --output run-output/pulse \
    --dose-budget 0.35 --dose-compute-cap 200
```

- `--dose-budget B`：每个阶段×分区剂量的绝对误差预算，单位 K·单元·秒（非负）。给出后才执行确认分析。
- `--dose-compute-cap C`：剂量加密试算允许消耗的最大**单元步**数（单元数 × 加密后总步数；与计划校验的“十亿单元步”同一单位）。第 0 档就是主回放本身，不占试算预算；每一加密档要么整档运行，要么不启动，不会留下被舍弃的半个试算步。
- `--dose-refine-levels L`：最高加密指数（factor 最大 `2^L`，默认 4，允许 0..8）。也接受别名 `--dose-error-budget`、`--dose-cap`、`--compute-cap`、`--dose-max-level`。

`dose.csv` 每行的 `status` 取值：

- `confirmed`：最细已完成档的误差估计不超过预算，`best_dose_K_cell_s`（最细档剂量）才可作为确认值使用；`reason=within-budget`。
- `unconfirmed`：单次回放/已完成加密档不足以证明误差在预算内。`reason` 给出原因码：`compute-cap-too-small`（连第一档加密都装不进计算上限，只有计划步剂量）、`error-above-budget-cap-reached`（计算上限截断了加密，最新估计仍超预算）、`error-above-budget-refine-limit`（达到加密档数上限仍超预算）。此类行的 `best_dose_K_cell_s` 为空或仅为候选值，绝不与已确认值混用；`summary.csv` 中的 `dose_K_cell_s` 始终是计划步台账值，任何加密试算都只在独立的 scratch 回放中进行，不会把试算时步重复计入阶段热量或剂量，也不修改断点。
- `not_checked`：未提供预算（或未启用分析）。

进程在回放成功时退出码为 0，即使存在 `unconfirmed` 行——确认结论写在 `dose.csv` 和标准输出的 `dose_verdict=` 汇总行中，未确认行的明细同时打到 stderr。试验员应把 `unconfirmed` 视为“该剂量不能按预算验收”，加大 `--dose-compute-cap`/`--dose-refine-levels` 或改用更细的计划 `step` 后重跑。阶段切换按日历逐段归属剂量；断点续算从检查点恢复已完成阶段的剂量台账，再对剩余阶段回放，整段日历的确认分析只依赖计划与已提交状态，因此两种路径的报告一致。

`fixtures/dose_pulse.plan` 是单单元短脉冲（解析指数参考剂量约 16.04 K·单元·秒，粗步台账约 14.35，factor 32 加密约 15.98），`fixtures/dose_noover.plan` 是同几何的无超温工况（所有档剂量严格为 0）。`tests/dose_tests.cpp` 内含独立解析对照、收敛比、预算/上限两种回放的取值与状态、试算只读性、断点一致性，以及邻区传热造成步内隐藏超限的回归用例；`tools/dose_reference.py` 用独立的解析积分和 CSV 解析端到端复核（可对 ASan 二进制运行）：

```sh
python3 -I tools/dose_reference.py
THERMAL_REPLAY="$PWD/build-asan/thermal-replay" \
  ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 python3 -I tools/dose_reference.py
cmake -DPROGRAM="$PWD/build/thermal-replay" \
  -DPULSE="$PWD/fixtures/dose_pulse.plan" -DNOOVER="$PWD/fixtures/dose_noover.plan" \
  -DROOT="$PWD/run-output/dose-accept" -P tools/dose_acceptance.cmake
```

## 参考解与内存验收

CTest 包含解析衰减、稳态制造解、混合边界、非均匀界面、中断恢复，以及超温剂量的独立解析对照（`dose-reference`）和预算/上限 CLI 场景（`dose-cli-budget`，含两次有限计算预算回放的取值与确认状态、无超温零剂量和预算化断点续算一致性）。用 ASan 单独编译并运行同一套测试，然后在最大支持网格分别回放普通构建和 ASan 构建。普通构建通过进程的 Linux `VmHWM` 读取峰值常驻内存，上限定为这个夹具下的 96 MiB。

```sh
cmake -S . -B build-asan -DCMAKE_CXX_COMPILER=clang++-14 -DCMAKE_BUILD_TYPE=Debug -DTHERMAL_ASAN=ON
cmake --build build-asan --parallel 4
ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 ctest --test-dir build-asan --output-on-failure -V
ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 cmake \
  -DRELEASE="$PWD/build/thermal-replay" -DSANITIZED="$PWD/build-asan/thermal-replay" \
  -DCASE="$PWD/fixtures/memory.plan" -DOUTPUT_ROOT="$PWD/run-output/memory" \
  -P tools/acceptance.cmake
# 剂量预算场景同样在 ASan 二进制下跑一遍阶段边界：
ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 cmake \
  -DPROGRAM="$PWD/build-asan/thermal-replay" \
  -DPULSE="$PWD/fixtures/dose_pulse.plan" -DNOOVER="$PWD/fixtures/dose_noover.plan" \
  -DROOT="$PWD/run-output/dose-accept-asan" -P tools/dose_acceptance.cmake
```
