<!-- SPDX-License-Identifier: Apache-2.0 -->
# 用同一份物理输入新建燃烧算例

准备一个自包含的 Cantera 理想气体 YAML，提供 NASA7、反应和混合平均输运数据。构建时启用 `HUNDUN_ENABLE_REACTING_CANTERA=ON` 并配置相应的 [Cantera 依赖](build.md)。准备和运行均使用同一份 CPU 可执行程序。

## 快速运行

将下列输入保存为 `setup.json`，与 `hydrogen.yaml` 放在同一目录。示例采用 Cantera 的 `h2o2.yaml`，复制时将文件名改为 `hydrogen.yaml` 即可。小流道仅验证启动、反应与读写。

```json
{
  "units": "SI",
  "solver": "pressure",
  "mechanism": {
    "file": "hydrogen.yaml",
    "phase": "ohmech",
    "closure": "N2"
  },
  "mesh": {
    "cells": [8, 4, 4],
    "length_m": [0.008, 0.004, 0.004]
  },
  "streams": {
    "premix": {
      "basis": "mole",
      "composition": {
        "H2": 2.0,
        "O2": 1.0,
        "N2": 3.76
      },
      "combustibles": [
        "H2"
      ]
    },
    "air": {
      "basis": "mass",
      "composition": {
        "O2": 23.2,
        "N2": 76.8
      }
    }
  },
  "initial": {
    "stream": "premix",
    "pressure_pa": 101325.0,
    "temperature_k": 1450.0,
    "velocity_m_s": [12.0, 0.0, 0.0]
  },
  "boundaries": {
    "x-": {
      "type": "inlet",
      "state": {
        "stream": "premix",
        "pressure_pa": 101325.0,
        "temperature_k": 1450.0,
        "velocity_m_s": [12.0, 0.0, 0.0]
      }
    },
    "x+": {
      "type": "pressure_outlet",
      "backflow": {
        "stream": "air",
        "pressure_pa": 101325.0,
        "temperature_k": 750.0,
        "velocity_m_s": [-2.0, 0.0, 0.0]
      }
    },
    "y-": {
      "type": "periodic"
    },
    "y+": {
      "type": "periodic"
    },
    "z-": {
      "type": "periodic"
    },
    "z+": {
      "type": "periodic"
    }
  },
  "transport": {
    "model": "mixture",
    "species_diffusion": "constant_schmidt",
    "molecular_schmidt": 0.71,
    "turbulent_schmidt": 0.9
  },
  "run": {
    "output": {"pressure": "../pressure-out", "density": "../density-out"},
    "steps": 2,
    "max_dt": 1e-07,
    "restart_interval": 1,
    "output_interval": 1
  }
}
```

```bash
mpiexec -n 2 hundun start setup.json --case pressure
```

准备目录必须是新目录。输出路径按生成的 `run.json` 所在目录解析。上面的 `solver` 指定默认求解器。用同一份输入建密度基算例时，加 `--solver density` 并使用独立目录。

```bash
mpiexec -n 2 hundun start setup.json --solver density --case density
```

建例时 `--solver pressure` 或 `--solver density` 优先于输入文件中的 `solver`。每次都在命令中显式选择时，可以省略文件中的 `solver`。`run.output` 可继续使用单一路径字符串，或同时给出两个算法各自的路径。已准备目录、运行目录和检查点绑定原数值方法，不能通过该选项切换。两条路径共用输入、机理、几何和模型参数，保留各自的压力处理与反应器约束。联用时建议使用公共 `transport` 设置，并核对该算法对网格和模型的支持范围。

若想先检查入口流量和初态库存，可分开准备和启动。下面两条命令与第一种启动方法任选其一。

```bash
hundun prepare setup.json --output pressure
mpiexec -n 2 hundun start pressure
```

`start` 读取准备目录内的 `run.json`，可用 `--steps N` 单独指定本次步数上限。准备和启动时请选用新目录，避免覆盖已有算例和输出。已准备的目录仍可使用 `hundun run pressure --config pressure/run.json`。外部 VTK 网格需先使用[导入工具](#从-vtk-直角网格新建算例)。

<a id="run-input"></a>

## 用同一条命令启动新算例

如果项目使用不同来源的网格，在 Linux 工作目录执行一次[启动工具](../tools/combustor_run.py)。例如 `setup.json` 把 `run.output` 设为 `../hot-out`，以下命令会创建 `hot` 准备目录及与其并列的 `hot-out`。

```bash
python3 -B "$HF/tools/combustor_run.py" setup.json --case hot --hundun "$EXE" --ranks 2
```

`HF` 为源码根目录，`EXE` 为可执行文件的绝对路径。可在 `--ranks` 或 `--launcher` 之前加 `--solver pressure` 或 `--solver density`。省略时程序读取 JSON 中的 `solver`。内置网格和坐标表直接进入 C++，无需 Python VTK。外部 `mesh.file` 由单个 Python 进程调用[体网格适配](#从-vtk-直角网格新建算例)，需要 NumPy 和 VTK。在启动 MPI 前完成几何检查和建例。曲面近似仍建议先[预览几何](#cartesian-geometry)。旧的准备和运行命令继续可用。

- 新建算例使用尚不存在的准备和输出目录。输出路径相对于准备目录，输入网格和机理相对于输入文件。
- 只准备时把 `--ranks 2` 换成 `--prepare-only`，确认状态后用 `mpiexec -n 2 "$EXE" start hot`。
- `--ranks N` 用 `mpiexec -n N` 启动。需要进程绑定或使用批处理环境时，以 `--launcher srun -n 2` 等实际启动命令替换 `--ranks N`，并将其置于末尾。省略两者时直接启动单进程。整个 Python 命令只执行一次。
- 短测在启动参数前加 `--steps 1`。从检查点接续时，使用原生 `"$EXE" resume hot --from hot-out --output continued --steps 1` 并按原进程布局启动。无需重新导入或生成输入。

### 调整限步和输出而不改物理配置

`start`、`resume` 可直接覆盖 `--max-dt`（s）、`--monitor-interval`、`--diagnostics-interval`、`--output-interval`、`--restart-interval`（步），指定 `--visit-format legacy|xml`，或加 `--trace-stages` 请求当前求解器已有的观测。`combustor_run.py` 启动时接受同样的参数。启动时可另给 `--output`，恢复时必须给出。这个命令行路径以执行命令时的工作目录为基准。省略的选项沿用 `run.json`。控制项只作用于本次运行。下一段若仍需覆盖，请再次指定。

```bash
mpiexec -n 2 "$EXE" start hot --steps 2 --output first --restart-interval 2
mpiexec -n 2 "$EXE" resume hot --from first --output next --steps 1 \
  --max-dt 4e-8 --output-interval 1 --trace-stages
```

运行和后处理使用同一份准备目录。这两种命令会写入[物理输入记录](#运行结果对应哪套燃料和网格)。需要核对面区、物种或更换运行时长时，优先用上述方式。底层 `run --config` 也可用于独立配置，但不会生成此记录。不能事后将准备目录的记录拷入未登记的结果目录。

### 起算前核对准备目录

对一份 SI 文件，用下面的命令单独建例和检查。检查工具只使用 Python 标准库。`--json` 输出结构化记录，省略时直接列出主要物理量。

```bash
method=pressure
python3 -B "$HF/tools/combustor_run.py" setup.json --case "$method" --solver "$method" --hundun "$EXE" --prepare-only
python3 -B "$HF/tools/combustor_check.py" "$method"
python3 -B "$HF/tools/combustor_check.py" "$method" --json > "$method-setup.json"
```

[建例检查](../tools/combustor_check.py)读取准备后的 `material.json`，按 `case_inputs.json` 核对实际物理文件。对外部几何，同时读取 `source_mesh.json`，若生成了计算格，还核对 `computational.vti`。使用带开口的网格时，先看体积、各开口与壁温区的面积误差，再核对区域、流股、壁温及液体蒸气物种。多窗口的供气量按实际分区汇总，基本面总量不重复加到窗口。

`metered_in` 为气相指定质量流量，`velocity_reference_in` 为按速度入口参考状态估计的进流量，`initial_outlet` 为初场的出流估计，`liquid_feed` 为液体喷入设定，单位均为 kg/s。液体喷入量与当步蒸发量分开。实际接受步的流量及气液交换使用 `combustor_fields.py` 的 `--ports-run` 和 `--exchange-run` 读取。启动程序还负责检查初态、运行计划和恢复历史。

## 按物理时间运行

在 `run` 内用 `"end_time_s":7.5e-8` 代替 `"steps":2`，表示推进到绝对时间 75 ns。两项同时给出时先达到者生效。`max_dt` 仍是步长上限，单位 s。用 `resume CASE --from RUN --output NEXT --until 7.5e-8` 可从较早的检查点继续到同一时刻。

上限为 50 ns 且稳定性允许时，两端都先走 50 ns，再走 25 ns。输出与反应积分使用实际接受的步长。压力基自适应推进会在末尾尽量避免产生小于最小步长的余量。若剩余时间已小于允许值，需另选可达的终止时间或调整时间步配置。原有固定步长输入仍按完整时间步推进。

## 密度基入口与高阶格式

通常从默认的 `all_speed` 和 MUSCL 起算。在均匀直角网格上研究高速气流与横向燃料射流时，可在工程输入顶层增加 `"density":{"scheme":"teno"}`。压力基算例仍按自己的离散推进。密度基准备目录的 `supersonic.json` 将使用 `solver=supersonic` 和 `scheme=teno`，启动行及 `material.json` 记录这一选择。切换格式请新建目录。省略此项或显式选 `muscl` 保持原有密度基配置和恢复标识。

- TENO 使用真实声速的特征通量分裂。MUSCL 的全速域 HLLC 低马赫数修正不参与此分裂。比较两者时同时改变了重构和通量。
- 这里的 TENO 仅用于固定网格 CPU 气相，三个方向各至少六格。可用整格障碍物、分辨壁面、壁温、Vreman 和化学反应。坐标表、喷雾和工程输入的 AMR 不能与该选项并用。固定网格的体标记按与盒状障碍相同的固体标签处理。
- 质量入口可以占整面，也可以开在绝热壁面上。物理开口直接使用边界通量，规定质量流量的面须满足[法向亚声速条件](schemes.md#amrex)。上游超声速主流可使用完整的速度、静温、压力和组分。法向模板不能穿壁，横向积分还要求足够的邻域。
- 固定网格输出 `teno.csv`。将 `smooth`、`selected`、`edge`、`compression`、`material`、`outflow`、`invalid`、`replay` 相加得到当前接受步各级面求值总数。用 `(smooth + selected) / 总数` 统计法向使用率，`integrated / 总数` 统计同时应用横向积分的比例。`shared` 为跨分区子集。`invalid` 指局部候选未通过检查，是否重做还要查看 `replay` 和时间步记录。

[横向喷注示例](../tests/integration/combustor_jet.py)在两道定温肋前供氢，入口流量 160 mg/s。用 CPU 气相构建和 Cantera 的 `h2o2.yaml` 在新目录中运行下列短测。脚本保留可编辑的 `setup.json`、几何标记、准备目录和运行输出。六步只检查起算、孔口流量、收支与离散选择。

```bash
python3 tests/integration/combustor_jet.py /path/to/hundun jet-work /path/to/h2o2.yaml
```

## 控制气相化学积分

两端默认按 `"chemistry":{"model":"finite_rate"}` 处理化学反应。只计算流动、混合与蒸发时，改为

```json
"chemistry": {"model": "none"}
```

保留同一份气相机理、分子量、焓基准、比热、组分输运和扩散配置。喷雾仍会向气相传递质量、动量和能量。关闭反应后 `material.json` 中 `chemistry_solver` 为 `null`，积分控制量不参与推进。`species_step.csv` 继续记录各物种的输运和蒸发量，`reaction_kg` 为零。短窗中如无初始液滴、液相流出或沉积，可用[输运核对](../tests/integration/combustor_transport.py)比较累计喷入量、在域液滴包总质量和气相蒸气源。两种固定网格喷雾当前最多 252 个气相组分，须为同一组交换的压力、焓和速度留出位置。

CPU 总能方程的气相反应默认在 **800 K ≤ T < 3200 K** 时开启。共点块、直角网格和 AMReX 的单场与随机场使用相同的[判定](../include/chem_activation.hpp)。每次进入反应器时逐场判断，平均温度低于下限的单元仍可能有反应中的随机场。温区外本次化学增量为零，温度和焓仍由原热物性模型求得。输运、混合和相变各自保留原适用条件。

低温着火或其他机理可分别给出正的下限和上限，下限须小于上限，单位是 K。例如仅覆盖下限时，上限仍为 3200 K。

```json
"chemistry": {"model":"finite_rate", "temperature_min_k":740}
```

两个参数名分别为 `temperature_min_k`、`temperature_max_k`。原生总能输入沿用原来的 `constant_volume` 或 `pasr_algebraic_v1` 模型名。可从启动日志 `GAS chemistry` 读取实际端点、是否含上限、输入覆盖项和恢复来源。[续算](restart.md#gas-activation)沿用存档时的物理配置。切换反应模型或更改筛选区间时应新建算例，跨工况使用气相场取初值的限制仍然适用。

定容气相采用连续 NASA7 焓和原生理想气体时，若机理与已支持的 JL4 反应结构、方向、级数和低浓度延拓全部匹配，程序在工作区预先建立反应通道，日志记录 `GAS rate_kernel=linked_orders`。速率和完整热化学查询共用同一份逆反应平衡数据，每次按当前浓度求反应进度。机理参数从输入读取，反应激活温区、化学积分与热物性范围均保持原设定。其他机理沿用各自的求值路径。

此路径在 Cantera 3.2.0 上按当前温度与压力调用速率时，先由焓查询刷新本工作区的参考态数组，再按当前组分计算比热和标准化学势。各工作区分别持有气相。原生续算重建通道和参考态访问，不保存指针或旧热表值。比焓反演、完整热化学查询和其他版本继续调用原物性接口。

共点块定容反应可以试用 `"chemistry":{"model":"finite_rate","integrator":"jl4_progress"}`，也可将 `integrator` 设为 `jl4_substeps`。原生总能算例在 `chemistry` 中使用 `"model":"constant_volume"`，其余选项相同。省略 `integrator` 时沿用 CVODE BDF。这两项均要求七组分 JL4、N₂ 闭合、上述反应通道、相同的热表分段温度及原默认积分控制量，不与 PaSR 联用。准备后的 `material.json` 记录 `chemistry_integrator`，启动行按所选名称输出 `integrator`。改变积分器属于新配置，须重新准备输入。原生续算校验原配置和机理。

当甲烷处于低浓度延拓区且氢氧反应变化缓慢时，求解器以甲烷的对数衰减量及另外两个摩尔反应进度推进一个定容子步。每级均由同一总能和组分反演温度并调用原反应源。对数变量不用于严格为零的甲烷。刚性、活性温区、分段热表或嵌入误差检查未通过时，从同一初态调用 BDF。两条路径共用终点校验。加 `--trace-stages` 后，`GAS block_work` 按半步报告筛选数 `progress_checked`、接受数 `progress_accepted`、已计算内部级又回退的次数 `progress_retry` 和由此增加的求源次数 `progress_extra_rhs`。最后一项已经计入 `rhs`。

`jl4_progress` 每个定容区间只尝试一步。`jl4_substeps` 根据区间入口的反应速率和定温下氢气反应速率对氢气浓度的导数幅值，选择满足筛选条件的最少等长子步，最多四步。相邻子步共用同一高阶端点的导数。每段的嵌入误差按绝对值累加，整个区间共用一个误差预算。任一段失败时，舍弃区间内全部预测，恢复到区间入口再以 BDF 积分。子步仅改变定容反应的推进过程，输运、混合和随机场历史仍按原时层更新。

这两种算法仍在试验。甲烷接近耗尽时，两种积分方法给出的质量分数都可能远小于 BDF 的绝对容差，但瞬时源项仍可能分列 TCR 弱反应阈值两侧。对照随机场时应同时检查根、实际方差削减、热释放和流场。不可用平均耗燃量接近来推定根历史一致。

固定共点块的四步煤油模型可试用 `"chemistry":{"model":"finite_rate","integrator":"kerosene_short"}`。原生配置使用 `"model":"constant_volume"`。需要七个指定物种、N₂ 闭合、连续 NASA7 热表和相同的分段温度、原生四步速率以及默认积分控制量。不能与 PaSR 联用。仅物种名称相同的外部机理不满足条件。省略 `integrator` 仍使用 CVODE BDF。切换积分器需重新准备输入并从新配置起算，原生恢复须沿用存档的策略和气相机理。

每个活跃分场先检查本次求得的六个单向速率和痕量组分，再决定是否尝试一次 Dormand–Prince 5(4) 积分。试探限于输入温区与 800 K ≤ T < 3200 K 的交集。热力学反演、蒸发和用户指定的化学激活范围不变。要求试探阶段不跨热表或速率分段，高低两解的每个质量分数差不超过该分量误差尺度的 5%。若不满足条件，就从原状态按原时长走 BDF。与直接 BDF 的化学误差和混合模型的分支变化要分别核对。

在 `--trace-stages` 的压力基或显式共点块逐秩记录中，`progress_checked` 计入评估过的区间，`progress_accepted` 只计最终采用的试算。`progress_retry` 统计已产生额外求源再回退的区间，`progress_extra_rhs` 为这些试探及入口恢复的求源量，已包括在相应的求源总数中。入口直接转 BDF 的区间不会增加试探重算次数。

本地新积分的有限端点若未通过质量或组分有界性检查，求解器从该格该场的原状态重算同一段时间。质量超限且负值未超舍入预算时，先用原相对和绝对容差的 0.1 倍。仍有有限偏差或组分越界时分别用原值的 0.01 和 0.001 倍，必要时再用 0.001 和 0.0001 倍。端点元素检查失败而尚未进入这一重算分支时，也从原状态加严。内部步数上限不变，未达到原验收要求仍拒步。`GAS chemistry_refine` 中的 `intervals` 统计发生局部重算的积分区间数，同一区间内多次尝试只计一次。

### 共点块的反应任务分配

共点块的压力基和显式密度基默认由各进程积分本地气体。热区集中在少数分区时，可以在定容反应的 `chemistry` 对象中增加 `"distribution":"striped"`。准备后的 `material.json` 会记录 `chemistry_distribution`。每个化学半步按活跃格分发定容状态、体积和局部涡黏度，按原格序收回组分密度及物种增量。输运、喷雾和存档所有权不变。准备后的调度配置随输入绑定，默认续算沿用该配置。

已启用反应的固定共点块可在 `start`、`resume`、`run` 或 `tools/combustor_run.py` 中指定 `--chemistry-distribution striped` 或 `--chemistry-distribution native`，仅改变本次运行的反应器分配。`native` 表示在原分区积分。各进程须选择相同策略。运行日志中 `chemistry_distribution` 记录实际分配，`configured` 记录输入配置，`source` 标明来源。原输入、机理、温区和重启动身份仍完整校验。下次续算若省略该选项，程序重新使用输入中记录的策略。全局统计量的归约次序可能随调度改变。

开启 `--trace-stages` 后，按步汇总所有进程 `GAS block_work` 的 `rhs0` 与 `rhs1` 可得到两个化学半步实际执行的速率求值数，含退步重试时已做的工作。`chemistry.csv` 保留接受步的记录。`striped` 分发时，首次筛选或积分拒绝的 `GAS chemistry_reject` 行给出失败类别、执行秩 `worker` 和网格所属秩 `owner`。`row` 是该分区从 0 开始的流体格序号，`field` 是从 0 开始的场号，−1 表示尚未选定场。多个执行秩同时失败时，在各秩首次失败的位置中按所属秩和格序选一个代表。`half_rhs` 统计本次失败半步所有进程已做的工作，其中当前批次占 `batch_rhs`。失败尝试的化学源和热量不计入接受步。

若同时配置 `pdf`，每个单元的所有随机场作为一组调度。按各场温度检查，任意一场进入反应温区就送出整组。沿用每场体积 V/N 和原场序，各场独立积分。组分回填、质量增量累计、扰动、混合和根历史由原分区负责。分批交换按记录宽度分段，无活跃格的进程也参与接收和计算。

对比两种分配方式时，在相同物理时段比较接受场与整步耗时。开启 `--trace-stages` 后，`active` 和 `rhs` 按实际积分进程统计，`below` 按原网格进程统计，单个进程的两类计数之和可能大于本地格数。`chem0_s` 和 `chem1_s` 含往返交换及内部等待。任务次序会改变等值端点复用机会和全局浮点求和次序。热区均匀、批量很小或局部重复状态很多时，宜先使用默认调度。

<a id="block-pdf"></a>

### 固定曲面块的随机场

两种求解器都能在 `mesh.blocks_file` 或 `mesh.decomp` 算例中选用顶层 `pdf`。下例使用分子输运、定容反应和四个等质量场。指定的燃料和氧化剂按机理名称查找。若选 IEM，将 `model` 改为 `iem`，删除 `weak_kg_m3_s` 和 `initial_branch`。不指定 `pdf` 时沿用单场输入。

```json
{
  "chemistry": {"model": "finite_rate"},
  "transport": {"model": "mixture", "species_diffusion": "mixture_averaged", "turbulent_schmidt": 0.7},
  "turbulence": {"model": "vreman", "turbulent_prandtl": 0.85},
  "pdf": {
    "model": "reactant_root_v1", "fields": 4, "seed": 1677729,
    "fuel": "H2", "oxidizer": "O2", "pair_spread": 0.10, "c_phi": 2,
    "initial_branch": "upper", "weak_kg_m3_s": 1e-12
  }
}
```

`fields` 为 2～64 的偶数。`pair_spread` 为两物种较小质量分数的成对扰动比例，范围为 [0,1)，默认 0。新建时先载入气相均值，再生成扰动。原生续算保留各场的分密度、总能密度偏差和根历史。随机增量用种子和下一接受步号寻址，同步退步复用相同的随机方向。此路径要求正的常数 `c_phi`、输运物性和计数器种子，目前排除 PaSR、热力学矩与从原生档另起新场。TCR 的 `weak_kg_m3_s` 为反应率判弱阈值。弱反应或未解根取 κ=1，另记次数；`PdfRootValid=0` 时其余根历史列不作已解析结果。

各场共有密度和动量，独立积分两个定容半步，反应产量按 V/N 累计。压力校正只在本级收敛后计入两侧物质流。显式端用同一 RK 权重和实际波通量，跨区通量只求一次。场偏差在整步使用一阶供体和有向面扩散，单独检查显式流出量。载体高阶重构不代表场偏差也达到高阶。LES 随机项先扣除集合均值。分子输运作用于载体和小尺度混合，场偏差另计 SGS 扩散。

`HeatReleaseRate` 是样本末态反应率对应的集合平均净释热率，`MeanStateHeatReleaseRate` 是用载体均值单独计算的参照，两者单位均为 W/m³。瞬态值的时间积分与实际步内反应增量应分开。燃料质量分数和比总能的方差分别为 `PdfFuelVariance` 和 `PdfEnergyVariance`。诊断 `samples.csv` 按气体质量加权累加燃料方差，依次记录扰动前、扰动后、混合后和第二个反应半步后。`variance_loss_kg` 累计各次实现性修正带来的正损失，已含 `noise_loss_kg`。随机项受约束时也可能提高方差，另见 `noise_gain_kg`。单看整步方差变化不能判断混合模型的作用。

对共点块运行 `combustor_fields.py` 时，`endpoint` 给出当前帧在所有湿格上的积分。各项 `*_w` 用体积积分，`heat_release_w` 取实际模型，`mean_state_heat_release_w` 取随机场载体均态，PaSR 的 `finite_rate_w` 取施加反应比例前的值。三者都不替代步内化学账。燃料方差质量积分 `fuel_variance_kg` 对应同一接受步的 `samples.csv` 中的 `reacted_kg`。比总能方差质量积分 `energy_variance_j2_kg` 的单位为 J²/kg。两者分别除以 `mass_kg` 得到质量平均方差。

TCR 有效根数量和质量单列。仅在 `valid_root_mass_kg` 大于零时，以 `valid_kappa_mass_kg` 除以它计算有根区质量平均 κ。无有效根时输出的 κ 零值是存档占位，弱反应与未决根的数量由 `samples.csv` 区分。分区回调可按 `root_valid` 选取实际样本，再使用 `root_branch`、`signed_root` 和 `kappa`。

当痕量物种越界时，曲面块优先在该物种的各样本中按同一比例限制扰动，并选所有场都有余量的组分逐场配平。这样保留各物种的集合均值和每个样本的总质量，不会仅因痕量物种越界就同时削减能量扰动。没有可配平组分时仍采用共同收缩，热力学反演不通过时进一步收缩或拒步。诊断中的 `balanced`、`contracted` 分别计配平和共同收缩次数，两者可能重叠。 `max_transfer_Y` 是配平阶段各样本单组分最大质量分数改变量。

固定曲面块可同时配置 `spray` 和 `pdf`。液滴由输运完成后的载体物性驱动，每个液滴包仅演化一次。各场加相同的质量、动量、总能和蒸气分密度增量，故各场相对载体的守恒密度偏差不变。实现性检查、交换后气相恢复、涡黏度刷新、随机项和混合、第二个反应半步按顺序执行，拒步时回滚。单一蒸气按机理名称映射，能量含热化学焓和动能，闭合种蒸气由质量补足。`samples.csv` 的 `source_cells` 计实际落源湿格，`gas_kg` 至 `vapor_kg` 从气相及样本更新重构当步交换量，可与 `exchange*.csv` 的 `gas` 行对照。该闭合没有为每个样本重复求解液滴气膜。

<a id="volume-pasr"></a>

固定共点曲面块和 CPU 直角 AMR 的压力基、密度基求解器共用定容 PaSR 闭合。将顶层化学配置改为

```json
"chemistry": {"model": "pasr_algebraic_v1", "c_z": 1.0}
```

这里的 `c_z` 是正的无量纲输入参数。它和常数施密特数或混合平均分子扩散配合使用。每个反应半步按当前状态求混合时间 $C_z V^{2/3}/[2(D+\nu_t/Sc_t)]$，混合平均时 $D=\sum_k Y_k D_k$。有 LES 时用该半步的速度梯度求涡黏度。化学时间为净消耗组分的分密度之和与对应消耗率之和的比值。比例 $\kappa=\tau_{chem}/(\tau_{chem}+\tau_{mix})$ 调节完整定容积分得到的组分增量。质量、动量和总能保持不变，两个端态分别检验元素、组分及热力学状态。初始净源全零的单元直接保留原状态。

当流动大步跨过反应比例的快速变化时，可在 `chemistry` 中同时给出 `"model":"pasr_algebraic_v1"`、`"c_z":1.0` 和 `"max_mixing_step_s":3.3333333333333334e-8`。最后一项是可选的正数，单位 s。省略时沿用每个化学半步一次更新。指定后，按上限将每个化学半步均分，每段重算分子扩散、化学时间和反应比例，并检验定容端点和回混端点。段间保持体积、密度、动量、总能与本半步的涡黏度，流动方程与网格时钟不随之推进。CVODE 内部步长仍按积分容差控制。此选项随原生输入绑定，继续原档时保持不变。可用 [三孔口示例](../tests/integration/combustor_apertures.py) 的 `--modes pressure_amr_pasr --mixing-step 3.3333333333333334e-8` 核查。

`chemistry.csv` 中 `complete_heat_estimate_J` 和 `heat_estimate_J` 分别按完整增量与实际增量、半步初始物种焓计算，负号表示净吸热。两者都不另加到总能。若指定上限，则按各段起始焓和实际分段增量累加热量估计。`sampled_mass_kg` 和 `reacting_mass_kg` 对非零源的两次半步分别累加质量和比例加权质量，每个半步内分段时按持续时间加权。`active_half_steps` 仍按物理半步计数。VisIt 的 `FiniteRateHeatReleaseRate`、`PaSRFraction` 和 `HeatReleaseRate` 给出输出时刻的完整速率热率、比例和乘积。温区外或全部源恰为零时三者记零。用[同格热场示例](../tests/integration/combustor_block_field.py)生成的 `pasr.json` 可对读两种求解器。

分层算例按本层实际叶格体积求混合时间。第一个化学半步复用步首的黏度，第二个半步按输运和喷雾交换后的速度梯度重算。重划后重新计算各叶格的涡黏度，写入绘图文件的 `eddy_viscosity_Pa_s`。网格中的状态、分区和历史仍按原生档恢复。此组合适用于单温直角气体。Vreman 可与 TAB 喷雾或二值气固标记分别联用。后者只在流体叶格计算化学源，读回时 `eddy_viscosity_Pa_s` 与 `fluid_volume_fraction` 分列。可用 [三孔口示例](../tests/integration/combustor_apertures.py) 的 `--modes pressure_amr_pasr` 检查两次采样质量。独立子格几何、内置孔板、随机场与热力学矩暂不接 PaSR。

用 `amr_view CASE VIEW --finest --rates H2 PLOT` 读取瞬时反应源项。这里的 `H2` 可改为机理中的物种名。在最细输出网格上，完整热率与局部反应比例的乘积等于实际热率。默认输出到基础层时各量按体积独立平均，平均量的乘积一般不等于平均热率。[动态层级用例](../tests/integration/combustor_adapt.py) 的 `--pasr --tab` 可配合 `--solver pressure` 或 `--solver density`。

启用反应时，顶层 `chemistry` 可指定一项或多项积分控制量。以下示例把两种误差容限都缩小到默认值的十分之一。

```json
"chemistry": {
  "relative_tolerance": 1e-10,
  "absolute_tolerance": 1e-16,
  "maximum_internal_steps": 8000
}
```

相对、绝对容限均须大于 0 且小于 1，默认为 `1e-9` 和 `1e-15`。单次化学积分允许的最大内部步数为正整数，默认 5000。`material.json` 的 `chemistry_solver` 记录所用值。保留默认值可沿用原生配置文件和已兼容的重启动设置。

此处控制气相反应器的积分误差。直角压力基采用焓和压力约束。密度基及共点分区压力基在 Strang 分裂的两个定容反应半步使用这些参数。化学内部步长由积分器选择。物理步长仍由 `run.max_dt` 和流动方程的稳定性条件控制。

CPU 定容反应器在每个半步起点用当前热力学状态计算全部组分源。若初态合法且各项净源精确等于零，定容子步保持原守恒量。存在非零源时按原误差要求积分，不使用燃料浓度或反应速率阈值。`chemistry.csv` 的 `active` 仍计入温区内的全部半步，`rhs` 统计实际计算的化学右端次数。固定网格 `--trace-stages` 的 `stationary` 计入 `active`，表示其中由精确零源直接通过的半步数。

## 更换网格、燃料与机理

- 网格尺寸按 x、y、z 顺序给出，长度和可选的 `origin_m` 用 m。每个方向的 `-` 和 `+` 面分别是坐标较小和较大的一侧。周期面成对设置。
- `basis` 可选 `mass` 或 `mole`。给相对量时要列出参与混合的所有组分，程序归一化后按物种名映射。`combustibles` 只列可燃组分。温度用 K，压力是绝对压力，单位 Pa，速度按全局坐标给出，单位 m/s。
- 速度入口须指向流体域内。已知供气量时，入口也可以[指定质量流量](#指定气体质量流量)。`slip` 和 `no_slip` 表示静止滑移壁与静止无滑移壁。无滑移壁默认绝热，可[指定外壁温度](#给燃烧室外壁指定温度)。
- 压力出口的 `backflow.pressure_pa` 是背压。外部为静止环境时，保留 `stream`、`temperature_k` 和 `pressure_pa`，省略 `velocity_m_s` 或显式给出 `[0, 0, 0]`。有外部来流时给出指向域内的速度。静止外态仍允许压差引起的回流。压力基由投影确定法向通量，回流时采用外部切向速度。密度基在反流时使用完整外态求解面通量，随意指定非零外速会在等压启动时引入额外通量。
- 改用 GRI30 时，将 `mechanism` 改为 `{"file":"gri30.yaml","phase":"gri30","closure":"N2"}`。例如摩尔比为 `{"CH4":0.7,"H2":0.3,"O2":1.55,"N2":5.828}` 的预混入口，声明 `"combustibles":["CH4","H2"]`。同步核对初温与回流温度是否位于物性区间。无需改动组分个数、物种编号或重编程序。
- `material.json` 列出所用机理的 SHA-256、输运顺序、闭合组分、分子量和各流股的质量分数。新建时生成独立的 `mechanism.yaml`。更换机理后重新准备新目录。旧档转换还需要单独确认物种、元素、能量与历史兼容性。

统一气相表的[容量](../include/case.hpp)含闭合组分，最多 254 项。压力预测场的一字节分量数包括两个固定分量，其余由独立物种和其他输运标量共用，合计最多 253 项。存档的主变量、随机场和历史速率各按实际项数保存。能够执行还取决于输入体积、网格与每个进程可用的内存。更换物种、顺序或配比后应重新建例，各自使用同一版本的准备目录恢复。

[物种顺序与续算检查](../tests/integration/combustor_catalog.py)按名称比对同一物理问题。用相同机理，增加零丰度、不参与反应的惰性标量，把燃料放到第 64 项以后。在开口流道中两条路径均验证到 68 个组分，压力基 254 个组分另做了读入和求解计划检查。此检查不涉及新增反应。

### 直接给出燃料组成和当量比

把下列三项写在同一份 `streams` 内，保留其余入口和回流所引用的流股。所有 `stream` 字段均可引用 `premix`。燃料与氧化剂必须直接给出组成，分别选择质量基或摩尔基，在文件中的先后顺序不限。

```json
"fuel": {"basis":"mole", "composition":{"CH4":0.7,"H2":0.3}, "combustibles":["CH4","H2"]},
"oxidant": {"basis":"mole", "composition":{"O2":1,"N2":3.76}},
"premix": {"fuel_stream":"fuel", "oxidizer_stream":"oxidant", "equivalence_ratio":1.0}
```

当量比 φ 为实际燃料与氧化剂质量比除以化学计量质量比。程序按机理原子数和分子量计算每千克气体的净需氧原子量 β，单位 kmol/kg。每摩尔物种按 `2 n(C) + n(H)/2 − n(O)` 计。燃料和氧化剂分别为正和负。化学计量氧化剂与燃料质量比为 `s = −β_f/β_o`，预混气中燃料流的质量份额为 `φ/(s+φ)`，包括燃料流自带的稀释剂。入口给定的是整个预混流股的温度及流量。

例中每摩尔燃料需要 1.55 mol O₂，φ 取 0.8 时需 1.9375 mol O₂。换成纯氢时只需改燃料组成和可燃组分，并确保所选机理含这些物种。燃料的 `combustibles` 列全需要氧化的组分。氧化剂流不含此类组分。适用范围为 C、H、O、N 和惰性稀有气体，按碳和氢完全氧化、氮生成氮气计算。其他元素或反应终态请直接给出配比。

`material.json` 的 `premixes` 记录每组端点、当量比、化学计量质量比和实际燃料流质量份额。`streams` 中保留两端与配好后的各物种质量分数。[对读工具](../tests/integration/combustor_mixture.py)可以将准备后的配气与手工给出的完整组成比较。

## 导入外部曲面结构块

当三个坐标不能分别写成三个一维坐标表时，可直接使用带顶点的 VTK `STRUCTURED_GRID`。每块一份 `.vtk` 或 `.vts`，只带自有单元。曲面分区适用于两种固定网格算法。将几何转换一次，后续换燃料、机理、喷雾、边界条件或算法可以沿用它。

下面用[三块弯曲通道](../tests/integration/combustor_curved.py)说明接口。分区号是 `blocks` 数组的下标。所有输入路径相对网格说明文件。每个 `faces` 值可为固定整数或格心标量数组名，只读取该侧最外一层的对应值。同一格的不同面可以分属不同区。块内的 `faces` 可以按侧覆盖全局设置。默认标号 0，连接专用编号 −100 由转换器生成。

```json
{
  "length_unit": "m",
  "blocks": [{"file":"block0.vtk"}, {"file":"block1.vtk"}, {"file":"block2.vtk"}],
  "fluid_field": "FluidMask",
  "faces": {"i-":"ZoneIM", "i+":"ZoneIP", "j-":"ZoneJM",
            "j+":"ZoneJP", "k-":"ZoneKM", "k+":"ZoneKP"},
  "interfaces": [
    [{"block":0,"side":"j-","window":[0,0,4,3]}, {"block":1,"side":"k+"}],
    [{"block":0,"side":"j-","window":[0,4,4,7]}, {"block":2,"side":"j+"}]
  ]
}
```

- `length_unit` 可取 `m`、`mm`、`cm` 或 `um`。`fluid_field` 为 1 表示气体、0 表示固体。整块域均为气体时可改用 `"all_fluid":true`。
- `window=[u0,v0,u1,v1]` 给出零起、右端不含的单元范围。切向按逻辑轴自然顺序取，i 面为 j,k，j 面为 i,k，k 面为 i,j。省略表示整侧。示例把块 0 的 j− 侧分接两块，保留 k=3 的四个入口面。
- 只对明确声明的接口核对所有原始顶点和外向绕序，自动识别切向换轴和反向。接合面必须标 0，法向至少两层单元。未声明的重合面仍有各自的边界。用户应保证没有重叠体、未声明的连通或空隙。此入口不插值非共点面，不处理周期平移、切割格或任意四面体。
- [转换工具](../tools/combustor_grid.py)复用 NumPy 和 VTK。目标目录需为新目录。原生 `grid_vv` 顶点以单精度 m 表示。`source_blocks.json` 记录每块的源文件摘要、转换前后中心雅可比下界和最大坐标分量变化。需要限制坐标舍入时在输入中指定 `max_error_m`，取 0 要求逐点精确表示。仍需用 `mesh-info` 检查实际湿格及接缝。

```sh
python3 tools/combustor_grid.py mesh.json --output Decomp
mpiexec -n 3 hundun mesh-info Decomp --cell-masks Decomp
```

在物理算例 JSON 内使用 `"mesh":{"decomp":"Decomp","cell_masks":"Decomp"}`。在 `boundaries.zones` 中将相应整数赋给流股和压力出口，余面按壁面条件处理。每个分区对应一个 MPI 进程。材料及物理边界由工程输入定义，转换工具只写几何、区域和连接。生成目录供本程序共点分区接口使用，不包含旧程序的重启动、速度历史或完整角区交换资料。

### 直接从结构块清单启动

在工程 JSON 中写 `"mesh":{"blocks_file":"mesh.json"}`。清单沿用上文格式，路径相对于工程输入，各 VTK 文件路径相对于清单。入口、点火区和机理仍在工程 JSON 中定义。给结构块内的导叶或挡板开孔时，在网格清单顶层同时提供 `fluid_field` 和 `internal_faces`。例如 `"internal_faces":{"k+":"VaneLow","k-":"VaneHigh","j+":"Jet"}` 指定每个体块内相应的有符号整型 `CELL_DATA`。值为 0 表示无标记，其他值按流体格指向固体的朝向选区。见下文的内部孔口。

[一次启动脚本](../tools/combustor_run.py)在 MPI 外执行转换和准备。以下[双分区热态输入](../tests/integration/combustor_inner.py)使用 Cantera 的 `h2o2.yaml` 和 `ohmech` 相。以新的目录启动，切换压力基与密度基只需改 `--solver` 和输出位置。

```sh
python3 tests/integration/combustor_inner.py vane /path/to/h2o2.yaml
python3 tools/combustor_run.py vane/input.json --hundun "$bin" --case vane/flow \
    --solver pressure --ranks 2 --output "$PWD/vane/result" --trace-stages
PYTHONPATH=tools python3 tests/integration/combustor_inner.py check-run vane/flow vane/result
```

准备后的 `flow/Decomp` 保存实际网格、气固标志、内孔清单和转换记录。原生重启动不再读取 VTK 输入。需要反复改工况时，直接将 `decomp`、`cell_masks` 和用到的 `internal_faces` 指向这一目录即可复用几何。手工给出这三个路径时默认沿用这些文件，也可以设置 `mesh.copy_grid=true` 将分区网格和标志复制到新的准备目录。这个选项要求逐格掩码。使用 `initial_field.case` 和 `checkpoint` 时仍需保留原供体算例及检查点。启动前请留出转换件与准备副本的空间。

可在源码根目录按下面的步骤复现开口与分区通量核对。将 `$gas` 设为包含 `gri30` 相的机理路径，将 `$bin` 设为已编译程序。第二份输入提高背压，并给出温度和组分不同的回流气体。切换到另一种算法时改 `--solver` 并使用新的输出目录。

```sh
python3 tests/integration/combustor_curved.py demo "$gas"
python3 tools/combustor_grid.py demo/mesh.json --output demo/Decomp
"$bin" prepare demo/drain.json --solver pressure --output demo/flow
mpiexec -n 3 "$bin" start demo/flow --output demo/run
PYTHONPATH=tools python3 tests/integration/combustor_curved.py check demo/flow demo/run
"$bin" prepare demo/admit.json --solver density --output demo/back
mpiexec -n 3 "$bin" start demo/back --output demo/reverse
PYTHONPATH=tools python3 tests/integration/combustor_curved.py check-reverse demo/back demo/reverse
```

### 将外部同格气相场设为零时刻

在 `mesh.blocks_file` 的每个结构体块内按原始单元顺序给出 `CELL_DATA`。在工程 JSON 中用字段名映射物理量。保留 `initial` 作为建例参考，实际湿格全部从输入场取得。与 `initial_profile`、原生供体检查点互斥。

```json
{
  "initial_field": {
    "cell_data": {
      "pressure_pa": "Pressure",
      "temperature_k": "Temperature",
      "velocity_m_s": "Velocity",
      "mass_fractions": {"O2": "Y_O2", "H2": "Y_H2", "N2": "Y_N2"}
    }
  }
}
```

- 压力取绝对静压 Pa，温度取静温 K，速度是沿全局 xyz 的三分量向量，单位 m/s。物种键为目标机理中的名称，顺序不限。未列物种取零，列出的质量分数非负且每个湿格的和须在 1 的 ±1e−12 内。闭合物种若有非零含量也须给出。没有质量分数归一化、表压换算或机理之间的组分推断。
- 供体单独存放时，在 `initial_field` 下与 `cell_data` 并列增加 `"files":["frame0.vtk","frame1.vtk"],"length_unit":"m","fluid_field":"FluidMask"`。文件相对工程 JSON，顺序与网格块一致。各块须为相同维度、相同顶点次序和相同流体标记的 VTK 结构格。物理坐标须精确对应原顶点或实际存储的单精度顶点。不做插值或点到单元平均。
- 如果供体有同一能量基准，在 `cell_data` 中同时增加 `"density_kg_m3":"Density","total_energy_j_m3":"TotalEnergyDensity"`。目标机理计算的密度和含动能、生成焓的体积总能须与这两列相符。容差与直角网格相同，分别为 1e−9 乘供体密度及 1e−9 乘绝对静压和总能绝对值中的较大者。省略两列时只用目标物性重建状态，不能据此声称跨机理能量守恒。
- 准备目录保存 `Decomp/gas.NNN` 和各区摘要。文件按 i 最快的流体格顺序保存小端双精度的静压、静温、三向速度、可选的密度与体积总能以及列出的全部质量分数。每个进程仅在新算例启动时装入本区物理状态，日志 `INITIAL_GAS` 给出实际库存。保存准备目录和本次运行目录即可用 `resume` 继续。该入口不导入时间、液滴或统计历史。
- [两区热场示例](../tests/integration/combustor_block_field.py)使用一份旋流气相瞬时帧同时准备外置字段和内嵌字段。旧分区格心的 `POINT_DATA` 不能直接用作这里的有限体积单元状态。

## 读入原分区的曲线网格

对已有 `Decomp/config` 和逐块 `grid_vv.000` 等顶点文件，用与分区数相同的 MPI 进程读取。顶点单位为 m。已有与原生纵向扫描约定相符的二进制 STL 时，表面坐标用 mm，内部为流体。没有浸入固体时可显式指定 `--all-fluid`。

```sh
mpiexec -n "$ranks" hundun mesh-info Decomp --stl-z-mm Geometry/chamber.stl
mpiexec -n "$ranks" hundun mesh-info Decomp --cell-masks Cells
mpiexec -n "$ranks" hundun mesh-info Decomp --cell-masks Cells --internal-faces Ports
mpiexec -n "$ranks" hundun mesh-info Decomp --all-fluid
```

这一命令不写文件。它保留原生分区和有向面，要求相邻块逐面共点、反向绕序、单元互相对应。它不支持周期平移、非重合插值界面和同一分区自身连接。每个流体单元用六个双线性面的有向矩积分体积，`VOLUME` 同时列出原中心雅可比之和、逐格绝对差之和和最大的相对差。面中心为四角均值，面积取积分法向矢量的模。扭曲面上该值与曲面面积可能不同。

`PARTITION` 将流流面、流固面和固固面分开。每个连接只计一次。`FACES` 计入块内面。`CLOSURE` 给出面积矢量和相对误差及三个单位梯度在两点项与非正交项合成后的最大相对面积误差。`MARKER` 分别列出原始标签、湿侧及沿逻辑法向连续两层为流体的候选面。实际通量还依赖边界类型和供给数据。

### 在内部流固面上指定进出口

已有逐格气固标记时，给分区网格增加 `"mesh":{"decomp":"Decomp","cell_masks":"Cells","internal_faces":"Ports"}`。在 `Ports` 下按分区提供 `internal.000`、`internal.001` 等纯文本文件。无标记的分区也要提供空文件。每行按顺序填写本区流体格的 `i j k side marker` 五个整数，不含虚格，前三个下标从 0 开始。朝向 `side` 从流体指向固体，0 至 5 依次对应 −i、+i、−j、+j、−k、+k。区域号 `marker` 不能是 0 或 −100。例如以下两行给同一排固体的两个侧面指定不同流股。

```text
2 2 1 3 8
2 3 0 5 9
```

在 `boundaries.zones` 中把 8 和 9 分配给物理入口。各朝向独立，未指定条件的面按 `remainder` 处理。通流面可位于两分区的接缝，只有流体侧写入。程序交换两侧格子状态后核对干湿，拒绝流流面、外表面和重复标记。开口表示与外部气源或环境交换，跨过固体两侧的流体并不直接连通。已有空气孔和内部空气孔使用同一组标记时，总流量只分配一次。

`mesh-info` 的 `INTERNAL` 统计标记面数及其面积，是 `FACES` 中流固面的子集。实际有效面积还取决于区域与层数设置。未声明 `internal_faces` 时所有内部流固面仍按壁面处理。可参考[内部双气源示例](../tests/integration/combustor_internal_ports.py)。

液滴逆向穿过已启用的供气孔时，程序在流体侧按液相流出计量，终止该包的推进。即使相邻固体格属于另一进程，液滴也不会转交给它。其余静壁按弹性反射处理，反弹后继续推进本步剩余时间。这里按质点中心判断穿面，未模拟有限半径、挂膜或上游回收。见[同一实壁上的孔口与反弹示例](../tests/integration/combustor_block_events.py)。

### 在同一分区区分内壁、外壁和喷孔

对共点块网格，可在 `boundaries` 中增加 `walls`，与开口列表 `zones` 和缺省壁面 `remainder` 并列。下列片段指定两组静止定温壁和一组滑移壁，其余壁面静止绝热。

```json
{
  "remainder": {"type":"no_slip"},
  "walls": [
    {"name":"liner",  "markers":[41], "type":"no_slip", "temperature_k":700},
    {"name":"casing", "markers":[42], "type":"no_slip", "temperature_k":900},
    {"name":"shield", "markers":[43], "type":"slip"}
  ]
}
```

每个壁区至少覆盖一个有效湿面。开口和壁区不能重用名称或标签。`walls` 为余壁保留名，壁区标签不能取 0 或 −100。无滑移条件需要分子输运，省略温度时绝热。滑移壁不设温度。同一流体格的几个面可分别指定开口和不同温度的壁区。液滴仅在开口处逸出，具名壁区沿用静壁碰撞模型。见[喷孔和内外壁共存的例子](../tests/integration/combustor_block_walls.py)。

`ports.csv` 和 `port_exchange.csv` 先按输入顺序从 1 编号开口，再接着编号壁区。余壁单列为 `walls,0`。壁面动量包括压力载荷及黏性力，能量是进入气体的导热率。`--wall-heat` 给出各无滑移壁区的功率（W）和本步合计热量（J）。`transport.csv` 的导热率用于交叉核对。重建总账时只计一次。液滴传给静壁的冲量见液相 `exchange` 的 `wall` 项，方向以壁面获得为正。

### 将分区标记用于气相推进

分区网格可选 `solver="density"` 或 `solver="pressure"`。两者共用机理、湿格、计量口、全局速度坐标和总能状态。无黏流显式指定 `transport={"model":"inviscid"}`。初始场和流股语法沿用本章前文。以下片段中 `feed` 与 `ambient` 应在 `streams` 中定义。用自己的区号替换示例整数。

```json
{
  "mesh": {"decomp":"Decomp","stl_z_mm":"Geometry/chamber.stl"},
  "boundaries": {
    "remainder":"slip",
    "zones":[
      {"name":"supply","type":"inlet","markers":[-5,-6],"layers":2,
       "state":{"stream":"feed","temperature_k":800,
                "mass_flow_rate_kg_per_s":0.00045,"direction":"normal"}},
      {"name":"exit","type":"pressure_outlet","markers":[-7],
       "backflow":{"stream":"ambient","temperature_k":800,"pressure_pa":101325}}
    ]
  }
}
```

已知逐格材料分区时用 `"mesh":{"decomp":"Decomp","cell_masks":"Cells"}`。每一块读取 `Cells/fluid.000`、`Cells/fluid.001` 等，编号与 `grid_vv` 一致。文件无头，每个自有单元一个无符号字节，1 为气体，0 为固体。去掉全部外圈，按 `i+nx*(j+ny*k)` 排列，三个局部下标从零起。标记只指定气固，边界区号仍由原外面元给出。分区接缝上的气固邻接形成实壁。建例登记每块摘要，换标记后应重新建例。续算和同网格气相初值都要求湿格不变。可参考[含接缝固体的双分区通道](../tests/integration/combustor_block_masks.py)。

全域都参与流动时用 `"all_fluid":true`。三种选法只填一项。物理区名和整数标签必须唯一。`-100` 是分区连接，`walls` 汇总剩余外壁和内部流固面。默认 `layers=1`，仅要求相邻单元为气体。若设为 2，沿逻辑方向再向内检查一层。不满足条件的面按壁面处理。层数是选择条件，不改变入口与压力出口的物理方程。

- 给定质量流量时，程序按所选面元在全部分区上的实际面积分摊一次。`normal` 逐面取向内单位法向。指定全局三分量方向时，每张面都须有向内分量。
- 两种方法都支持给定外部气体状态。入口 `state` 用 `stream`、`temperature_k`、`pressure_pa`、`velocity_m_s`。初始静止的室内气体与来流状态通过特征边界耦合。启动日志中 `reference_kg_s` 由外态折算，实际供量查 `ports.csv`。压力基沿内外各自的等熵线匹配面压力和法向速度，再按流向选用供体的切向速度与组分。仅适用于亚声速特征开口。给定外态不同于指定流量。打开诊断后，`port_exchange.csv` 记录向内质量、全局动量、总能和组分通量的面积积分，包含壁面载荷。密度基按 RK 阶段加权，压力基取本步接受值。核算全域动量时只计一次。
- 当亚声速静压口需要分辨短时压力波时，在相应的 `pressure_outlet` 区中增加 `"response":"isentropic"`，与 `backflow` 同级。出射特征给出法向速度，`backflow.pressure_pa` 指定静压。出流沿内侧的变比热等熵线确定面温度，回流由外态提供静温、组分和切向速度。中点投影取中时刻，GKC 压力与显式密度求解逐级取值。面压力只计入一次动量通量，能量随总焓输运。要求入射和供体状态均满足局部亚声速条件。该边界可能反射压力波，不能用作无反射远场、阻塞面或超声速出口。
- 省略 `response` 时仍采用原开口。固定共点块的压力基把 `backflow.pressure_pa` 作为面静压，GKC 和 IMEX 逐级由内侧阻抗和压差校正法速，原投影和中点路径保留中心至面的修正。密度基按特征外推或回流外态求解。开口模型随物理输入绑定，恢复时沿用原选项。
- 在固定共点块的 `pressure_outlet` 上显式设置 `"response":"characteristic"`，可让两种算法共用亚声速双侧特征远场。沿用 `backflow` 的流股、温度、压力和可选的 `velocity_m_s`。省略速度表示静止，给定非零参考速度时仍须朝内。此时 `pressure_pa` 是远端参考压力，面静压与法速由内外两条等熵线共同确定。出流取内侧的组分、熵及切向速度，回流取外侧，面温度可与供体参考温度不同。任一侧入射法速或公共法速达到当地声速、状态越出热表、特征匹配或导数检查失败时，按原流程拒收。此选项不处理阻塞或跨声出口。工程 `inlet` 和原生 `type=characteristic` 的原有入口语义保持不变。
- 使用上面的三块弯曲通道核对远场时，在新目录执行 `python3 tests/integration/combustor_curved.py demo "$gas" --characteristic`，再沿用相同的转换、建例、推进和检查命令。压力基选择 IMEX，密度基按显式 RK 推进。检查包括首步法向响应、静压载荷、回流供氧、总焓和全域收支。
- 可在根对象设置下文的 `initial_profile`。与直角网格共用流股、几何和配气公式，按各区流体格心求温度和组分。初始化日志 `GAS profile` 给出全域覆盖格数、峰值权重、初始质量与总能。热区未覆盖任何湿格会停止。可用[热区跨分区的例子](../tests/integration/combustor_block_diffusion.py)生成算例，参数 `hot` 和 `hot-joined` 对应双区与单区，另给输出目录、带输运数据的甲烷机理和相名。
- 分子输运与直角网格共用 `transport`。例如 `{"model":"mixture","species_diffusion":"mixture_averaged","turbulent_schmidt":0.7}` 用实际机理输运数据、摩尔分数与压力梯度。统一 Sc 时改用 `"species_diffusion":"constant_schmidt"` 并给正数 `molecular_schmidt`。未选 LES 时 `turbulent_schmidt` 不产生涡扩散。两种选择都计入组分扩散携带的焓。
- `boundaries.remainder` 可取 `"slip"`，也可在分子输运开启时设为 `{"type":"no_slip"}`（静止绝热）或 `{"type":"no_slip","temperature_k":950}`（静止定温，单位 K）。它适用于有效开口和下述具名壁区以外的外壁和内部流固面。定温应在机理温区内。壁面不催化，无组分和质量交换。静止壁功为零。壁面导热进入气体时为正，查 `transport.csv` 的 `heat_W`。它已包含在 `port_exchange.csv` 的各壁面记录和总能账内。
- 在 `mixture` 输运的基础上，可按前文的 `turbulence` 输入选用解析壁 LES。例如 `{"model":"vreman","turbulent_prandtl":0.85}` 使用本格三个方向的对面中心差，WALE 和 Smagorinsky 使用原积分体积的立方根。梯度和涡黏度同时跨区交换。壁面采用分子输运，开口无额外涡扩散。开启诊断后可查 `kinetic.csv`，其中动能的离散余项与 `balance.csv` 中的总能余差有不同含义。
- 非正交面采用物理坐标下的三维梯度校正。流流面由一个所有者计算一次总通量。滑移壁保留法向应力，热流和所有组分通量为零。开口沿用气动通量，不另加外部扩散。每一级分别核对波速与扩散速率之和。`transport.csv` 记录限制格的分区号和分区内从零开始的坐标，`max_hJ_W_m2` 是组分焓通量绝对值的峰值。
- `chemistry.model` 支持 `none`、`finite_rate` 和 [定容 PaSR](#volume-pasr)。启用化学时在输运前后分别作一次定容反应半步。单元体积用于质量、能量、释热与组分统计。密度基气相内面采用全速域 HLLC 和原有后备通量，时间推进用 SSP-RK3。此入口限 CPU 与固定共点分区，可加入下述离散相。直角网格的 AMR 与高阶选项分别按各自入口使用。

### 在曲面分区上选择气相面重构

共点块算例可在根对象指定 `"reconstruction":"linear"`。省略或设为 `"constant"` 沿用原中心值。改变设置后要重新准备物理输入。两类算法只在线性选项下分配额外斜率。每个湿格用相邻湿格中心拟合物理坐标梯度，在真实面心限制极值。八个顶点的物种线性外推受非负约束。显式和原单级投影的所有物种及闭合余量共用一个斜率因子。GKC 的逐面做法见下文。入口、出口和壁面仍按原边界计算。黏性项另取包含壁面条件的梯度。

- 密度基每个 RK 级重建两侧的 ρ、p、速度和质量分数，由机理反演其余状态。星区失败时使用中心态 HLLE。
- 压力基每次输运由步首气体重构，投影后的法速决定上风侧。携带的密度加上沿该侧等熵线的半步压力响应，压力变化由同格的试算值减步首中心值。质量修正行对该供体取相同的响应系数。压力力及法向速度仍由原投影确定。
- 共面只由一个分区计算，两侧按相反符号接收。邻格不足以确定三维斜率或一侧热力学反演重试失败时，该面两侧一起退回中心态。低阶通道也须满足状态和守恒条件。
- `--trace-stages` 的 `GAS reconstruction` 以接受步为单位。`wet_faces` 为流体内面的计算次数，`first_order` 为回到中心态的次数，`contracted` 为成功缩小外推幅度的次数。`shared`、`shared_first` 只数跨区内面，`star_fallback` 是星区回退次数。显式步累加三次 RK 求值，压力基只取最终扫面。线性面重构不代表边界或整步都达到二阶。

分区压力基采用 `pressure_correction`，适合亚声速气相。面质量流量由无压中点速度和含非正交项的法向压力梯度计算。按同一面质量流量输运上风组分、动量和总焓，压力力沿实际法向。迭代过程中从同一步首回代全部守恒量。压力增量由 BiCGStab 求解。状态方程的相对压力偏差、中点速度和无压速度变化与声速之比均不超过 2×10⁻¹² 才接受。压力方程的线性残差单独检查。当前保留真实声速和扩散限步。

共点块的压力基可在工程输入根对象指定 `"pressure":{"time_integrator":"midpoint"}`，用于检验压力时层。程序在中点求法向压力梯度、牵引力、压力功及开口入射压力。末态绝对压力仍由实际总能和组分反演。启用后需要重新准备算例，`supersonic.json`、`material.json` 和启动行会标明算法，原生重启需保持选择。省略此项时保留原有的末压投影。切换到密度基时仍按原显式 RK 推进。这个中点选项没有改变显式输运供体，也没有放大声学时间步。

<a id="amr-pressure"></a>

### 同步层级上的守恒压力推进

CPU 版启用 AMReX 后可在原生 `supersonic.json` 中选择 `"solver":"pressure","scheme":"muscl","time_integrator":"gkc"` 和 `amr`。这是可选试验路径。网格为等距直角网格，支持完整平面对齐的粗细子面，两层共用一个时间步。暂不支持切割几何。密度基显式继续使用原入口。

层级压力的默认内面采用投影。对跨声速流动可在工程输入中选择 `"pressure":{"time_integrator":"gkc","flux":"hybrid"}`，原生输入对应 `"pressure_flux":"hybrid"`。这项试验选项按面法向马赫数、压缩速度和压差在投影与 HLLC 整份通量间过渡。星区失败时用两侧格心重算 HLLE。物理开口、静壁和扩散沿用原处理。实际波速参与整步限步及试算检查。可同时给定 `resolve_frequency_hz`，此时只叠加每周期至少 20 步的上限。物理开口、压力预测和波速判据与未指定频率的 hybrid 相同。压力预测的附加对角项由实际波通量的最大权重缩放，零权重时回到纯投影预测。该项只修正下一轮试算，不改变收敛门槛。各层输出的 `--trace-stages` 中 `AMR hybrid` 汇总每级最后一次内面求值次数，含粗层随后被细面覆盖的工作量。避免将这个计数当作复合域独立面数。其中 `two_donors` 是同一面上两股物质贡献都非零的子集。与热力学矩和随机场联用时，分别传递左右材料、扰动和根历史。净流量为零的面仍能交换物质。用 [combustor_adapt.py](../tests/integration/combustor_adapt.py) 的 `--solver pressure --hybrid --pdf --thermal` 组合核验低马赫数反应及重划。强激波仅核验了单组分气体。

[移动激波算例](../tests/integration/combustor_amr_shock.py)使用氩气和 2:1 局部加密。运行 `python3 tests/integration/combustor_amr_shock.py shock /path/to/h2o2.yaml` 得到三个输入目录和时间步上限。用相同的上限分别运行 64 步，每 32 步写出一次，并用同一脚本的 `check` 子命令读取各输出目录。核对时使用非重叠叶格体积和相同物理终点。

三个级使用[同一隐式表](#block-gkc)。压力未知量只覆盖气相叶格。紧致面压力响应消去粗细面上的线性切向压差，线性系统用体积行和预条件共轭梯度。最终验收还要检查真实气体状态方程、速度和守恒量。每次试算从本级固定基态出发，按面积限制细面真实通量，压力功由各子面单独计算。接受后不再重复做同一界面的步末回补。完整声速仍进入限步。`pressure.csv` 记录非线性迭代次数、CG 真残差、末次离散连续性缺陷和声学 CFL。重启使用本模式的原生档。

在 CPU 上，固定分区和 AMR 使用同一[定容反应器](../src/chem_volume.cpp)。同一单元、同一化学半步内，若不同随机场的密度、动量、总能及全部独立物种分密度都相同，只积分一次。每个场依旧按自身的体积权重累计消耗量和热量。每个随机场的扰动和根历史仍独立推进。

定容反应器对每个区间分别检查总质量、物种上下界、修正量总和、热力学状态和各元素质量。总质量超差且单项负量在舍入预算内时，先把积分容差收紧到输入的 1/10。仍超差、组分越界或元素单独超差时，从区间初态按相对容差的 1/100、绝对容差的 1/1000 重算。若此时总质量合格，组分仍超出舍入预算，再将这两项积分容差各收紧十倍，从区间初态重算一次。各次积分使用同一物理时长，终态验收和舍入预算始终按原设定执行。缓存或最终候选未通过检查时仍按原流程拒步。`refined` 统计触发重算的区间数，`rhs` 包括失败求值。

对同一次批量调用中的其他定容积分，保存最近 64 个完整反应终点。只有在密度、总能密度、比动能和全部独立物种分密度逐项相同，且机理、积分时长及容差不变时才复用。定容化学通过比动能感受速度，速度方向可不同。各格动量保持原值。CVODE 内部试算温度以当前反应小段的起温作初猜，温度反演区间与残差要求保持不变。

CPU AMReX 的两种求解器还共用进程内的第二级表。一次化学半步内可跨网格块和层级查询。表内保存未回混的 CVODE 终点。PaSR 在输运模型相同且消耗时标为正时，还保存起点的化学时标和分子扩散率。精确命中后可省去起点的重复速率与输运查询。混合时间和反应比例仍按每格的体积、涡黏度和模型参数重新计算。每个子区间以实际回混后的状态查表，完整终点与回混组分分别核对质量和元素收支，热量按当前格权重累计。记录区每进程最多 8 MiB，另有少量索引。重试、下一半步和恢复时重新建表。其他路径仅在当批内复用终点。

复用改变实际反应工作量，因此后续自动分配的化学进程及其累计账可能改变。打开层级 `amr.profile` 和 `--trace-stages` 后，`AMR reactors` 的 `shared_intervals` 记录这类完整积分的复用次数，按进程和化学半步分列。启用 PaSR 子步时，每次子步单独计数。

恒定分子 Schmidt 数配合机理输运时，每个进程的机理工作区可复用至多 512 份黏度、导热率和密度结果。温度、绝对压力与全部独立组分必须完全相同，索引冲突时重新计算。各面的梯度、湍流扩散和热流仍逐面求取。需要逐物种扩散系数的查询直接调用输运模型。检查点记录反应任务分配，不保存物性缓存。

用 `--trace-stages` 查看 `GAS reactions`。其中 `active` 是两个半步进入反应温区的场次数，`stationary` 是初始全部源精确为零且无需积分的次数，`reused` 是同一格内直接复用已完成积分的场次数，`rhs` 是实际速率求值次数。各场输入不同时，复用数可以为零。

CPU 层级的反应器批次可在最细层重新分配，流场归属保持不变。若两种归属不同，检查点的 `manifest` 末尾另存 `CV_OWNERS1` 和各块的反应进程。同进程数恢复时还原化学批次归属及其累计顺序。读旧档或改变进程数时，从当前网格归属重新分配，分进程生产量与全局求和末位可能变化。

动态重划后默认从新网格的进程分配开始。在 CPU 反应算例中，可在 `amr.adapt` 内增设 `"reactor_cost":{"setup":1600,"per_cell":0.25}`。这里的数值只演示格式，需用目标机器的计时换算。以一个样本或一次化学右端求值作为一个工作单位。两次化学半步合计的计划、分配和整层本地复制成本填入 `setup`，每个跨进程存储格两次往返的额外成本填入 `per_cell`。两者非负，至少一项为正。没有标定数据时省略整个对象。

程序按旧、新流体叶格的实际交叠估算两半步的负担。粗层在原进程计算。只有预测两个半步最大负担之和的下降超过搬移代价和半个平均细块的余量，且任一半步的退化不超过同一余量，才会调整细块反应器分配。覆盖不匹配时保留新网格分配。用 `--trace-stages` 查看 `AMR chemical_layout`，其中 `same/refined/coarsened` 按最细格体积计。实际进程内的精确复用次数可能变化，需对照 `profile` 判断整步效果。

若需分进程计时，在工程输入的 `amr` 对象中设 `"profile":true` 并指定正的 `run.diagnostics_interval`。查看 `profile_进程号.csv` 中的步长候选、实际接受步长、化学半步、分层样本及速率求值次数。`join1_s` 和 `join2_s` 已包含在化学计时中。通信、面求值与输运计时可能重叠。`output_s` 只覆盖检查点、绘图档和表面写出，完整输出还包括物理量统计与各表的同步写入。

两种 CPU 求解器共用[工程输入的 `pdf`](#block-pdf)。指定 `amr` 后，准备器将其写入原生 `amr.pdf`。反应流需配置输运。TCR 根模型使用 `"model":"reactant_root_v1"`，给定 `initial_branch` 与 `weak_kg_m3_s`，分层路径可取 `"c_phi":"dynamic"`。`amr.adapt.max_fuel_variance_loss` 可限制粗化时损失的燃料质量分数方差。`pdf.csv` 分开记录输运、随机扰动及混合后的质量加权方差积分，`pdf_projection.csv` 记录有界化，`pdf_remap.csv` 对读网格变化前后的统计量。带 `--solver pressure --pdf` 的 [combustor_adapt.py](../tests/integration/combustor_adapt.py) 使用四个随机场和 Vreman，检验重新划分后的分支历史与恢复。

两端可选 `amr.thermal_moment=true`，与随机场联用时限等质量四场。该组合可接层级 A–S 质量喷嘴。工程和原生输入使用同一键。总能密度始终包含有符号未解析能量 `C`。载体热力学视图扣除 `C`，单个样本只扣四场仍未表示的共同部分 `B`。压力投影在每次校正时按有符号的面体积流率重选材料供体。纯投影时仅对实际供体做材料重构限制。混合波通量需检查两侧。若一侧接触斜率不可行且两侧声学迹密度仍为正，该侧改为零接触增量，保留压力和速度，并按本格组分重新计算热力学状态。其余无效状态仍按整面降阶或拒步处理。压力梯度、扩散和接触判别仍读两侧，密度基波扇仍检查两股物质通量。开口保留物质来源。每个隐式级按同一时权构造纯物质搬运量。扩散与对流同时存在时，以实际组分查热表，按各物种相对闭合种的气体常数差和焓差处理有符号的输运增量。无黏迭代仅在 `ρ−ρY` 与本级基值对应的浮点数完全相同时沿用基值预测，最终分密度仍由全量面通量给出。本选项仍使用完整波速限制。

可对 [combustor_adapt.py](../tests/integration/combustor_adapt.py) 同时传 `--solver pressure --pdf --thermal`。独立异温接触使用 [combustor_amr_pressure.py](../tests/integration/combustor_amr_pressure.py) 的 `generate WORK --contact TABLE` 与 `check WORK --contact TABLE`，TABLE 为七组分 NASA7 文件。生成后以 4 进程运行 `hundun run WORK/contact --output WORK/contact-out --steps 24 --max-dt 1.1111111111111112e-5 --diagnostics-interval 1 --restart-interval 24 --output-interval 24`。两个等压界面起点与粗细层界重合，验收包含独立分段热表反演和两股流内能检验。

层级压力基的纯投影模式可在工程输入的 `pressure` 里指定 `resolve_frequency_hz`，原生输入则放在根对象中。支持周期、外壁、恒定整面定质量入口及给定回流外态的恒压出口，限亚声速开口。工程输入可将整个恒定入口登记为计量区。单温气体可接定容反应或代数 PaSR，第二次化学半步之后按实际更新的分密度和能量再检查所有层级的声速、输运与开口，超限时整步退回。可用 [combustor_adapt.py](../tests/integration/combustor_adapt.py) 的 `--solver pressure --pasr --band` 检查供量、收支和恢复。绝热无滑移壁和整面质量入口还可带恒定供气窗口。二值气固标记可遮挡局部孔口，步长估计、投影和端口账按邻近流体面计量。可见 [combustor_apertures.py](../tests/integration/combustor_apertures.py) 的 `--modes pressure_amr`。二值气固标记支持单温定容反应和代数 PaSR。频带选项也支持无内部固体的 Abramzon–Sirignano 喷雾。按首次交点判定外壁反射或开口逸出，气液交换回填后和第二次化学半步后分别检查各层的实际波速、输运和开口响应。液滴位移仍按出发叶格单独限步。整面开口的频带选项可与随机场及热力学矩联用。此时不与 hybrid、独立子格几何或内部喷口同用。二值掩码和壁面孔口仍有各自的模型限制。这个选项与曲面块 GKC 共用[频率上限](#block-gkc)。步首先限制目标周期的 1/20、对流扩散和对角级的真实声速。每个试算再检查物理面法速、扩散和声学级步长。打开 `--trace-stages` 可核查 `pressure_limit` 及 `pressure_transport`，实际接受的整步波速 CFL 可能大于一。未给频率时仍保留完整声速限制。频带描述需要解析的物理现象，不能用来省略突变边界。

在上述纯投影模式中，可选用分层压力校正。工程输入写为 `"pressure":{"time_integrator":"gkc","resolve_frequency_hz":200000,"coupling":"nested"}`，频率按需要分辨的物理信号设置。原生输入在根对象中设置 `"pressure_coupling":"nested"`。本段的层级实现用于 CPU AMReX 单温气相，须指定正的关注频率，可联用 Vreman、有限速率反应或 PaSR，尚不支持热力学矩、随机场、喷雾或混合波通量。省略选项时每轮重建完整物理通量，继续使用原来的输入和重启身份。

内校正沿用上一次完整计算的左右受限面值和扩散通量，按流向更新对流、压力力和压力功。紧致压力矩阵在本级惯性时间小于面滤波时间时，用均匀气体各波数下的响应近似修正系数。同组细面共用一个系数，最终物理面速仍按原公式重建。每轮都重算开口，按细面通量限制粗面，守恒更新始终从当前级的固定基态出发。最终用重新计算的完整通量核对压力、速度和守恒量变化。所有校正共用原迭代上限和声学限步。用 `--trace-stages` 查看每级的 `full` 和 `inner` 次数。步首完整评估另计，`pressure.csv` 的 `updates` 只包括两个隐式级的完整评估和内校正。面缓冲每个活动方向在每个块面元上存储两个压速值和两份物质迹，单份长度为守恒列数。内校正只交换构造压力响应所需的状态。完整 MUSCL 重构可从同进程的同层邻格复用本轮热力学结果。第二层邻格来自其他进程、粗细插值或组分修正时，仍从实际守恒量反演。工作区在步内重建，续算需使用同一份已准备输入。用 `combustor_adapt.py --solver pressure --band --pasr --nested` 检查重划与续算。

用 `combustor_adapt.py --solver pressure --pdf --band` 检查同一出口同时排气与回流。加 `--thermal --isentropic` 可在相同几何上核对等熵定压口与热力学矩。规定气源和回流外态采用零随机场偏差，内部物质携带本侧偏差和根历史。诊断按通流面区分质量入口供给与压力出口回流，即使两者都不携带内部偏差。对双供体通量，按最终 HLLC 或降阶后的 HLLE 内外贡献分别搬运。`--trace-stages` 中 `AMR pdf_opening` 记录每级最后一次物理求值的叶面流率，分别列出内部流出、外部规定供量和回流外态的质量流率。`sample_tv_kg_s` 对四场逐场汇总物种偏差通量绝对值的一半再取平均，含闭合种。拒步的级不应计入时间积分。诊断步的 `AMR pdf_fallback` 细分速率异号、负判别式、无区间内根、折点和其他原因。弱分母仍单独统计，无解时保持 IEM 回退和历史清除。

追加 `--thermal` 可检查整面出口上的热力学矩。开口按扣除有符号热力学矩后的内能反演内态，沿最终采用的波系搬运内部供体的热力学矩。已知外态按均匀气体处理。`AMR thermal_opening` 给出叶面携带功率的绝对值之和 `carried_abs_W`，以及总能通量增量与携带量逐面相减后绝对值之和 `error_abs_W`。这两项供核对材料输运使用，不应再加到开口总能或压力功上。

指定频率的开口复用固定直角声学求解器的物理面求解。各隐式级以当前守恒候选速度和迭代压力求面牵引、物种流量及含压功总能通量。压力出口反向时保留给定外态与内态之间的波解。出口正阻抗只进入体积行的线性近似，入口质量不随压力修正。该选项改变了边界压力耦合，研究时间误差时请保持频率和边界相同，仅改变步长上限。

可用 `python3 tests/integration/combustor_amr_pressure.py generate . --open /path/to/gas.d` 生成七组分回流短管。表中独立组分为 CH4、O2、CO2、CO、H2O 和 H2，闭合组分为 N2。用两个 MPI 进程执行 `hundun run duct --output duct-out --steps 8 --max-dt 2e-6 --diagnostics-interval 1 --restart-interval 4 --output-interval 8`。将生成命令中的 `generate` 改为 `check`，即可独立核对同一时刻两层气相库存、回流组分、各步端口通量及压力残差。

以下短测使用 Cantera 自带的 `h2o2.yaml`。在空工作目录中放入该文件，设置 `test` 为 [combustor_amr_pressure.py](../tests/integration/combustor_amr_pressure.py) 的绝对路径，并设置 `exe` 为已构建的 `hundun`。脚本独立从末帧守恒量反演温度和压力，核对两层波形、全域收支和第 12 步续算。

```bash
dt=$(python3 "$test" generate .)
for input in wave ref; do
  mpiexec -n 4 "$exe" run "$input" --output "out-$input" --steps 24 --max-dt "$dt" \
    --restart-interval 12 --output-interval 24 --diagnostics-interval 1 --monitor-interval 1 --trace-stages
done
mpiexec -n 4 "$exe" run wave --restart out-wave/Restart/s12 --output tail \
  --steps 12 --max-dt "$dt" --restart-interval 12 --output-interval 24 \
  --diagnostics-interval 1 --monitor-interval 1 --trace-stages
python3 "$test" check .
# Use a fresh sibling with its own copy of h2o2.yaml.
mkdir resolved
cp h2o2.yaml resolved/
python3 "$test" generate resolved --band
mpiexec -n 4 "$exe" run resolved/wave --output resolved/wave-out --steps 8 --max-dt 1.5e-6 \
  --restart-interval 4 --output-interval 8 --diagnostics-interval 1 --monitor-interval 1 --trace-stages
python3 "$test" check resolved --band
```

<a id="block-imex"></a>

### 共点块的隐显分裂试验

在固定共点块的压力基输入中选择 `"pressure":{"time_integrator":"imex","coupling":"nested"}`，原生输入用 `"time_integrator":"imex","pressure_coupling":"nested"`。内校正 `nested` 只用于启用分子输运的气相，省略时每轮重算物理通量。需要保留某个声学频带时可加 `resolve_frequency_hz`，时间上限为该频率对应周期的 1/20。工程上还应当按所关心的非定常现象指定 `run.max_dt`，用更小时间步检查相位和振幅。

IMEX 默认使用下节 GKC 的显式和隐式两张表。内面共用当级面速与压力，格心供体的质量、动量、总能和分质量对流、压力载荷、压力功、开口和扩散进入隐式项。高阶输运与格心输运之差进入显式项，故常值重构时该差为零。每级接受的实际完整面通量按两张表的公共末权重记一次，保存的是加权重组的守恒态。在默认表下，若组分或物性不合格，可在相邻面共同降阶后从同一步首重做各级，仍不合格则同步退步。

低马赫数下，相邻格压强相近，温度和组分差异仍可使密度相差很大。可在工程输入中选用 `"pressure":{"time_integrator":"imex","coupling":"receiver","nonlinear_tolerance":1e-6,"linear_relative_tolerance":1e-4}`。原生输入用 `"pressure_coupling":"receiver"`，容差放在 `pressure_tolerances`。该试验选项沿用 `nested` 的气相分子输运要求，限固定共点块、纯压力投影和非默认压力控制。示例容差仅用于说明输入位置，须按目标工况核实误差。更换耦合方式须重新准备算例，原生续算保留存档中的配置身份。

在湿格之间，近似压力方程用接收格的密度估计流入面声学响应，保留供体随压力变化的质量流率项。近似仅用于求压力校正。实际供体、面通量和压力功仍由同一面两侧共用。发生降阶重放或面系数退化时使用原压力行。有级首预测且首轮已校正时，第 2 轮更新扩散和完整通量。每级仍须通过完整通量的状态方程、速度与守恒态检查。启动时打印 `GAS pressure_response=receiver`。强压差或强物性变化的单气相算例可在同一初态下与 `nested` 比较实际压力、通量及总成本。

采用逐物种扩散和二阶重构的共点块，如使用 `receiver` 与 `characteristic` 开口，压力内校正可以提前刷新扩散。仅当 IMEX 的非默认压力控制采用固定容差、有级首预测、全波保护状态为 `unclassified` 且上一轮完整评估需要继续校正时，第 3 轮才使用当前格心状态重算梯度、黏性、导热及组分扩散。设置统一分子 Schmidt 数的算例仍沿用原顺序。此轮不发布随机场面通量，下一轮仍按完整面通量检查。降阶重放或减半重试时保留原流程。启用 `--trace-stages` 后，`GAS predictor_diffusion` 标出本次刷新，它已计入 `inner`。原生 `type="characteristic"` 与 `pressure_outlet` 的 `response="characteristic"` 都会转换为这一类开口。

固定共点块的 IMEX 压力求解可在 `spray.grid="fixed"` 时试用 `receiver`。喷雾仅在气相输运通过检查后施加一次相间交换，压力内校正不会重复推进液滴。保留喷雾输入并省略 `coupling` 可回到逐轮完整更新。独立的 `nested` 和 `local_opening_step="passive"` 仍不支持喷雾。核对求解成本时，请在 `--trace-stages` 输出中统计所有预测和校正的压力系统，包括拒步。`updates` 也包含无需线性求解的状态重评。

低速区按输运和扩散、给定时间上限及指定声学频带共同选步。波速仍取真实声速。检测到较强压缩、压差、较高法向马赫数、开口反向流动或不能分类的开口时，恢复全波保护。级内、重组后和有源更新后再核限步。该试验仅针对低速固定块。混合波通量和 CPU 分层压力路径保留原有 `gkc` 选项。

固定共点块的纯投影 IMEX 可在工程输入中试用 `"pressure":{"time_integrator":"imex","wall_trace":"acoustic"}`。原生 `supersonic.json` 将 `"wall_trace":"acoustic"` 放在根对象。默认仍从单元压力及梯度外推壁压。该选项仅改变静止实壁的无黏压力载荷，与同一面的黏性应力和导热分别计算。开口按实际面标识沿用各自流量条件。

启用后，法向与背侧湿格共线时，每次隐式级装配都用当前级同步后的两格法向速度差，按壁距与中心间距之比估计已分辨的壁邻剖面。初值与步末检查使用对应时刻同步后的气相速度。对入射法速与扣除已分辨部分后的法速，同号时取幅度较小者，异号时取零。缺少同线湿格时使用完整入射法速。静壁法向质量通量和压力功保持为零。限步和强波检查仍使用实际速度与声速。该处理可能衰减格点尺度的短波，不能据此降低指定频带的时间分辨率。重新准备算例后，须用相同选项读回原生检查点。早期试验版在整个输运步内固定壁邻速度差。其检查点没有存储这份临时差值，可以读回，后续物理步会按同级速度重新计算壁压。

固定共点块的纯投影 IMEX 可选 `"pressure":{"time_integrator":"imex","local_opening_step":true}`。默认关闭。原生 `supersonic.json` 在根对象写 `"local_opening_step":true`。该设置调整首提时间步，对部分入口组合还会复核扩步条件。当保护仅来自符合条件的特征开口或普通定压出口时，程序按这些开口及其相邻一层流体单元的波速与扩散限步，同时保留全域稳定性上限。其他保护仍按原规则执行。原频带、压力容差、各级与源后保护均保留。切换至其他算法前须移除此键，恢复时沿用原生配置。

初筛采用整域同一个时间步。设 $W$ 和 $T$ 分别为按本格体积折算的波速率和对流率，$D$ 为扩散率，$C$ 为输入的 CFL 数，$O$ 包含开口格及六面相邻的流体格。符合条件时，步长至多为 $C/\max_O(W+D)$、$1/\max(W+D)$、$C/\max(T+D)$ 三者中的最小值，还要满足用户上限和频带要求。存在其他类型开口、内面或壁面触发保护、外态响应不满足要求时，按原规则选步。所有物理级、输运和源项更新后仍执行原有检查。该选项用于短窗评估，不能据此推断压力波或回流的时间分辨率。

开启邻层限步、没有定质量入口的反应喷雾算例，若实际步长大于原全域波速所给的首提步长，程序还会在气液交换后、混合及后半步反应前，按更新后的气体组分、温度和密度复核全域限步条件。该检查不改变液滴供量或气相状态。任一分区未通过，撤销整步并缩步重试。缩步至原全域首提以内时走原检查路径。启用阶段记录后，可用 `GAS imex_check phase=spray` 查看该次检查，`GAS spray_probe` 中的 `rank0_s` 是零号进程用时，已计入推进时间。

当其他开口满足上述条件时，法向定质量入口也可参与邻层限步。入口自身不能触发扩步。伴有法向定质量入口时，初筛以 $\max_O W+\max_O D$ 代替 $\max_O(W+D)$，只缩小可扩步的范围，首提的波速上限不低于原全域限制所给的步长。两项峰值分别见 `ring_wave_hz` 和 `ring_diffusion_hz`，`ring_hz` 仍为同格速率之和的最大值。两峰重合时，分取峰值不会增加裕量。程序检查相容压力正根、法向和全速度、内侧气流方向及压力跳跃。斜射入口、共用单元的多个供气开口、供气口与其他开口共用单元，或同时启用喷雾源和化学反应时，仍用原全域首提。含定质量入口的实际时间步超过原全域首提时，每次完整压力装配、输运后和源后都要通过邻层 CFL 和独立强波检查。未通过时，各分区一起撤销本次尝试，按原规则缩步重算。可从 `GAS opening_retry` 查看原因。

当气相算例同时使用定质量入口与双侧特征远场，且没有其他开口时，可显式试用 `"local_opening_step":"passive"`。工程输入写在 `pressure` 下，原生输入写在根层。它不适用于喷雾。只有原邻层条件已允许扩步，且每张供气面和远场面的线性声功检查通过时，才可进一步增加步长。源项更新及各级完整试算均复核实际面速、压力响应和流向。已辨明的流向反转会否决这次扩步。远场持续倒流可通过检查，气体状态仍来自原边界供体。

记 $B=\max(\max W+\max D,\max(W-T,0)+\max(T+D))$。使用默认表时，进一步扩步的提议取 $1/B$ 和 $\min(0.42,C)/[\gamma(\max_O W+\max_O D)]$ 中较小者，仅在超过原邻层提议时使用，$\gamma=1-1/\sqrt{2}$。保留全域全步波速 CFL 不超过 1、实际对流加扩散 CFL 不超过 $C$，并保留原频带和用户上限。首提与复核记录在 `GAS opening_audit`。该声功条件针对局部冻结的声学扰动。改变步数还会改变有限随机场的抽样序列，比较反应与方差时须核对相同物理时段和统计不确定性。

启用 `--trace-stages` 时，`GAS opening_step` 的 `eligible` 等于 1 仅说明初筛允许使用开口区域的上限。触发及否决字段表示是否出现该类情形。实际接受步长和减半次数见 `GAS block_limit` 的 `accepted_s` 与 `retries`。用 `python3 -B tests/integration/combustor_pressure_trace.py <原生输入目录> <运行日志>` 可复核步长提议、减半记录及各隐式级压力收敛。

**可选的三段 IMEX。** 在固定共点块上求解反应气体时，若已启用随机场 PDF 和固定分子 Sc，可在工程输入的 `pressure` 对象中加 `"imex_table":"segmented"`。保留 `time_integrator="imex"`、`coupling="receiver"`、至少一项非默认压力控制、`local_opening_step="passive"` 和 `wall_trace="acoustic"`，在根层选 `reconstruction="linear"`。开口须同时有定质量入口和特征响应出口，且仅有这两类。不能与混合波通量、喷雾、PaSR、其他体源或热力学矩联用。省略该键沿用原两级隐式更新。`prepare` 将选项写入 `supersonic.json` 根层及 `material.json` 的 `pressure` 对象。切换时重新准备算例，恢复时保留原输入。

当普通邻层限步已允许扩步且被动开口复核通过时，程序才尝试在一个物理步 $H$ 内将流动推进分为三个等长区间。各段在中点求压，隐式对角时间为 $H/6$，段末用同一套保守通量更新并复核实际状态。步首通量用于构造首段已知项。三个中点对端口收支和随机场通量各占 $1/3$。每个物理步仍只在流动推进前后各做一次半步反应，随机增量按整步抽取一次。全域保持实际声速，整步波速与扩散 CFL 上限为 1.35，同时检查开口邻层、输运、频带、压力缺陷和源项更新。未入选时沿用原 GKC 表。三段首试若拒步，撤销整步，步长减半后用 GKC 重试。比较时应对齐物理时段，并记录实际步数和随机抽样次数。

`selection=conditional` 只表示已请求该策略。打开 `--trace-stages` 后，`pressure_begin` 的 `table=segmented` 标识三段试算，`block_limit` 的 `table` 记录最终接受的表。三段接受时，三条 `imex_segment` 各自给出 $H/3$、$H/6$ 和按 $H/3$ 计算的 CFL。`imex_check` 按 $H$ 计，`stage_cfl` 按实际对角时间计，`legacy_diag_cfl` 仍以原 GKC 对角系数换算。

固定共点块的压力基 `imex` 可单独设置以下四项。示例给出一组供对照试验使用的工程输入片段，省略的项沿用表内默认值。

```json
{
  "pressure": {
    "time_integrator": "imex",
    "nonlinear_tolerance": 1e-6,
    "linear_relative_tolerance": 1e-4,
    "linear_absolute_tolerance": 1e-30,
    "linear_policy": "fixed"
  }
}
```

| 字段 | 默认值 | 含义和范围 |
|---|---|---|
| `nonlinear_tolerance` | `1e-10` | 每个隐式级的相对压力缺陷、按声速归一的速度缺陷和守恒量缺陷均须达标。取大于 0 且小于 1 的有限数。 |
| `linear_relative_tolerance` | `1e-9` | 压力线性系统的相对残差上限，取大于 0 且小于 1 的有限数。 |
| `linear_absolute_tolerance` | `1e-30` | 绝对残差上限，取非负有限数。沿用压力方程行的量纲，不能按 Pa 解读。 |
| `linear_policy` | `"fixed"` | `fixed` 使用给定的线性相对容差。`inexact` 可随外层收敛过程收紧相对容差。 |

直接编辑原生 `supersonic.json` 时，保留根字段 `"time_integrator":"imex"`，将上述四项放在根对象下的 `pressure_tolerances` 子对象中。例如，`"pressure_tolerances":{"linear_policy":"inexact"}` 只切换策略。工程输入采用全部默认值时，生成的原生文件省略该子对象。恢复已有检查点时保留原始配置文件。

每次求压后都重新计算线性系统真残差。二范数上限取绝对容差（kg/s）与本轮相对容差乘以右端二范数两者中的较大值。预测使用设置的相对上限。启用 `inexact` 时，非精确拟牛顿校正以同一隐式级的三项归一缺陷最大值 `D` 估计非线性残差。两次可比完整校正间若缺陷下降，采用 `0.9 (D / D_prev)²`，下限为 `min(1e-9, 相对上限)`，上限为配置值。缺少可比完整轮时使用本级最近有效值或配置上限。若 `D` 在非线性容差的十倍以内且仍需校正，则相对容差最多取非线性容差。预测、退步或恢复不沿用上一次尝试的收缩历史。

对使用非默认压力设置的共点块 IMEX，若单场气相嵌套路径允许中心供体刷新，程序会检查最近两次实际校正的三项缺陷。三项都在下降，且按各自收缩率估计下一轮都能达标时，可把一次中心供体刷新提前换成完整通量评估。每个隐式级至多尝试一次。预测只决定何时重装，接受仍以实际三项缺陷与物理审核为准。 若前一级的显式对流修正需要限制组分流出量，且当前级已有压力预测，程序可在首次校正后直接以新供体刷新扩散。这个判断只影响本步调度。

启用 `--trace-stages` 后，`GAS pressure_solve` 的 `eta` 是实际相对容差，`forcing` 记录其来源，`tail` 标出末段收紧。若每级只有一次完整校正，可能只有末段保护生效。压力达标后，嵌套中间轮仍需回到完整通量并检查速度与守恒态。可用 `python3 -B tests/integration/combustor_pressure_trace.py PLAN LOG` 复查完成的单次运行。参数依次为准备好的目录和包含上述记录的日志。

其他积分方法、密度基、分层和旧直角路径不接受这四项。用 `--solver density` 切换算法前也须移除这四项。线性校正按实际残差复核，每级仍需通过完整通量检查。调整压力容差不改变物性反演、化学、正性及收支检查。更换容差后，应在相同物理时段复核流场、燃烧响应和收支。

固定块线性重构的高阶对流差显式推进。三段表逐级核对段末和下一段已知项可用的分质量，步首只核对首段已知项，末级只核对最终状态。使用默认表时，若第一个隐式级收敛后发现下一级已知项存在组分透支风险，先从低阶基底算每种分质量的可用量，计入闭合种，再按各方向反扩散流出量求上限。两端对同一张面采用较严的系数，成对调整质量、动量、总能和组分，随机场采用相同的物质输运记录。这会同时修改该级总通量和显式差，隐式贡献保持不变。此预算只能保护低阶基底非负的分量。后一级、加权步末和源项更新仍各自检查，失败时按原规则重试。可在 `imex_budget` 中查看各秩有风险的单元数、受限面和跨区面数。

启用 `nested` 与线性重构时，光滑气相的部分中间校正可以直接用格心供体刷新隐式率。此时 `pressure_eval` 的 `mode=implicit` 重算黏性、导热和组分扩散，省去本轮用不到的高阶对流差。`inner` 仍复用上次扩散。两类预测均不能直接接受。级末必须重新计算完整高阶通量和显式余项，通过上面的三项检查。此优化限于定质量入口与普通静压出口组成的固定采样边界，排除重新降阶试算、LES、PaSR、随机场、喷雾、额外体源和热力学矩。`pressure_coupling` 的 `implicit` 单列，计算非线性评估数时与 `inner`、`full` 相加，重装次数 `rebuilds` 不再另加。

用 `--trace-stages` 检查 `imex_check`、`pressure_eval`、`pressure_solve` 和 `imex_weighted`。求解次数含预测和失败的尝试。评估行的空间位置为分区号和该区去掉外圈后从零起、i 最快的单元编号。显式差和末级相对加权态的差值用于辨识分裂，均不是时间离散误差估计。

<a id="block-gkc"></a>

### 曲面块的分级压力求解

固定共点块可以显式选择 `"pressure":{"time_integrator":"gkc"}`。该试验选项使用 [GKC 表式 (3.10)](https://web.cels.anl.gov/~emconsta/Repository/Papers/Giraldo_et_al_SISC_2013_Final.pdf) 的隐式部分。步首先求实通量，随后解两个带相同对角系数的隐式级。每一轮都从本级固定基态重算质量、动量、总能及独立组分。最终接受的无黏通量和启用的黏性通量同级更新。这里没有把步首对流从各级通量中扣除。化学仍在输运前后各推进半步，喷雾沿用一次试算和全局接受。级内不累计反应、喷雾和边界历史。

可选的曲面块内校正使用 `"pressure":{"time_integrator":"gkc","resolve_frequency_hz":200000,"coupling":"nested"}`。原生输入在根对象中写 `"pressure_coupling":"nested"`。仅支持有分子输运的纯投影气相，需正的关注频率，可联用 Vreman，反应可选有限速率、PaSR 或随机场。暂不接 hybrid 或喷雾。随机场只使用各级完整校正通过后确定的有向质量通量，内校正和重建不会额外推进样本或根历史。可用[双区热场](../tests/integration/combustor_block_field.py)生成的 `nested.json` 复现。省略 `coupling` 沿用逐轮完整更新。

曲面块内轮重构当前左右供体、开口、非正交压力修正和压力功，复用最近完整评估的黏性、热和物种扩散净流入及扩散限步率。共享面由同一进程计算，两个单元反号使用。每个湿格增加一份守恒列宽的工作区。级末必须重新计算全部输运并满足原判据。使用 `--trace-stages` 时，`pressure_coupling` 中的 `full` 和 `inner` 是非线性评估次数，第零级另列。若 `pressure_stage` 中 `predicted=1`，还应计入一次线性预测装配。内校正模式的这次装配复用扩散，默认路径重新计算。

- [压力与面迹](../src/flow_block_flux_detail.hpp)按本级物理速度插值，沿中心连线扣去重构压力梯度解释的压差，再由剩余跳跃和局部声阻抗修正法速。第一处面迹也保留此项。动量的压力力和能量中的压力功采用同一个面压。非正交余项保留在实际面通量里。标量重构对密度、压力和速度按各目标面的邻域界限分别约束增量，质量分数含闭合种，按各自的顶点非负约束限制梯度，再逐面限制增量。若各组分的增量正负之和不相等，只按比例收缩总量较大的一组，使该面组分和保持为一。这样可避免近乎平坦的横向痕量组分压低其他方向的全部斜率。缺秩仍整面退阶。
- 对规定质量入口、等熵出口及特征开口重新求本级响应。普通静压出口在此选项下用当前法速及内外压差除以内侧声阻抗得到面速，回流选择外态物种、静焓和切向速度。不能把该线性响应当作强激波或阻塞模型。
- [压力级](../src/flow_block_stages.cpp)只对最终收敛通量按时间权重积分，进流和出流分别累计。BiCGStab 解的是近似压力修正。外迭代要同时通过状态方程、速度和守恒量更新检查，阈值均为 2×10⁻¹²。`pressure.csv` 的 `conserved_relative` 只在该方法输出。密度和分密度用本格密度归一化，动量用密度乘声速，总能用压力与总能密度绝对值中较大者。连续性余差按每级质量变化率与实际离散通量核算，单位 kg/s。`--trace-stages` 中的 `accepted` 指本级通过，只有整步接受才计入收支。
- 省略时间格式时保留原投影和旧档身份。未给定频率时，所有曲面块方案保持真实声速、步首 CFL 和全步试算限步。下列短窗只核实所列波形、守恒和恢复指标，不证明一般流场的时空阶数。

### 压力基与波通量的局部联用

固定共点块的试验输入为 `"pressure":{"time_integrator":"gkc","flux":"hybrid"}`。它保留原全步波速和扩散限步。若同时设置 `resolve_frequency_hz` 为 f，程序把 `max_dt` 再限制到 `0.05/f` 以内，不能提高原有步长。`--trace-stages` 将频率上限与全波限步分列。密度基仍可用相同物理输入选 `--solver density` 独立推进。各自原生档绑定实际方法。

内面对压力通量和 HLLC 通量按同一权重组合。每个隐式级均用实际左右迹重算。权重由[法向马赫数、相对压跳和压缩速差](../src/discrete_hybrid_detail.hpp)决定，法向超声速或高低压比达到 2 时使用完整波通量。矩阵保留相应的输运和线性声阻抗近似。动量和总能通量已含压力作用，不再追加压力力或压力功。两股物质通量可同时非零，不能用净质量通量反推组分。静壁沿用热力学壁压，壁面压力功为零。开口仍按各自的物理条件处理。

若星态无效，用原两侧单元值和 HLLE 重算整面。若单元候选热力学反演失败，共享相邻面的退阶标志，从本次输运步首再算全部级一次。仍不满足则拒步。使用 `--trace-stages` 可查看 `pressure_hybrid` 的逐级最终面数合计。纯波面计数包含 HLLE，跨区面按所有者计一次。发生后续加源拒步时，统计仍须以实际接受的尝试为准。

[平移激波管](../tests/integration/combustor_shock.py)核对同一终点的两种算法、解析压力和激波位置。[脉冲喷管](../tests/integration/combustor_transonic.py)在单一轨迹中检查分区喉部前一排固定单元的马赫数升降、正性和收支。两者都用 ohmech 中的氩气，进出口邻格保持亚声速。外边界自身跨声速见后面的独立试验，多物质激波仍未验证。

```sh
python3 tests/integration/combustor_shock.py tube /path/to/h2o2.yaml
for m in pressure density; do
  mkdir -p "tube/$m"
  python3 tools/combustor_run.py tube/tube.json --solver "$m" --case "tube/$m/plan" \
    --output "tube/$m/start" --trace-stages --launcher mpiexec -n 2
  PYTHONPATH=tools python3 tests/integration/combustor_shock.py check "tube/$m/plan" "tube/$m/start"
done
python3 tests/integration/combustor_transonic.py pulse /path/to/h2o2.yaml
python3 tools/combustor_run.py pulse/pulse.json --case pulse/plan --output pulse/start \
  --trace-stages --launcher mpiexec -n 2
PYTHONPATH=tools python3 tests/integration/combustor_transonic.py check pulse/plan pulse/start
```

### 出口达到音速及回流

CPU 总能量路径也可对直角外端面选用与曲面块相同的等熵定背压。工程输入在 `boundaries` 的出口中把 `"response":"isentropic"` 与 `backflow` 并列。原生直角输入在出口保留 `pressure_pa` 与 `state`，并增加同名选项。该选项仅用于固定背压和提供外态的亚声速口，不与出口压力时序联用。旧直角焓投影仍用原输入。

若出口可能因放热达到阻塞，在 CPU 直角 AMR 上用显式密度基或 `pressure` 的 `gkc` 加 `hybrid`，保留默认 `pressure_outlet` 和完整外态。两者都保留全波稳定限制。未指定 `response` 时，向外的气流先到音速便取阻塞面状态，超声速外排沿用内态，回流由内外状态解波。指定 `isentropic` 表示要求局部亚声速并维持给定静压。已接受状态不适用时报告错误，推进中越域则撤销整步。反复退步仍逼近音速时，请核对出口类型和位置。

程序沿内气等熵线求面法速，按其符号选择内气或外气。回流使用外态温度、组分和切向速度，外态法速不直接指定流量。此选择会改变压力波和回流，要求边界静压由外部给定。不选时保留原回流黎曼问题。可用 [三维开口流道](../tests/integration/combustor_apertures.py) 的 `--modes pressure_amr_backflow amr_backflow` 对读相同物理时长下的反向供气。核对动量和总焓时要保留面积与时间权重，平均法速的平方不能代替法速平方的平均。

固定共点块的 `pressure_outlet` 可显式设置 `"response":"transonic"`。压力基选 GKC 和 hybrid，密度基沿用显式推进。出口外态仍用 `backflow` 给定流股、压力、温度和可选速度。已有 `"response":"isentropic"` 保留两侧亚声速的原约束。

[共用出口通量](../src/bc_outlet_detail.hpp)逐面按外法向判断。亚声速排气沿冻结组分等熵线求静压迹。若继续降压会使法向排气超过当地声速，改求法向速度等于声速的温度根，保持切向速度。内侧声学特征全部向外时直接传出内部通量。当前或按背压预测的法速向内时，外态只作为外侧 Riemann 状态，由 HLLC 或 HLLE 决定各组分和总能通量。此时给定的外部静压未必等于解出的面压。迭代实际面压同时用于梯度和通量。压力修正中的导数仅作预条件。默认静压、特征入口和规定流量入口的选择不变。

下列[短验](../tests/integration/combustor_discharge.py)在同一出口经历静压控制、阻塞、单向排气并回落，另用两步核对含氧回流。`GAS outlet_faces` 对每个接受步的三组级面计数。一个物理面可在不同级属于不同状态，`exterior` 只表示外态参与求解，反向流量仍须查 `port_exchange.csv`。

```sh
python3 tests/integration/combustor_discharge.py channel /path/to/h2o2.yaml
for m in pressure density; do
  for problem in transonic return; do
    d="channel/$m.$problem"
    mkdir -p "$d"
    python3 tools/combustor_run.py "channel/$problem.json" --solver "$m" --case "$d/plan" \
      --output "$d/start" --trace-stages --launcher mpiexec -n 2 > "$d/gas.log" 2>&1
    PYTHONPATH=tools python3 tests/integration/combustor_discharge.py check "$d"
  done
done
```

### 声波时间分辨率

在固定共点块的纯投影模式下，`"pressure":{"time_integrator":"gkc","resolve_frequency_hz":32000.0}` 指定最高关注频率（Hz）。每个周期至少 20 个时间步。请根据需要分辨的压力波和入口变化选取频率，突变开口还要独立核对波形与累计回流。该采样约束不保证所有频带都准确。

程序取输入上限、频率上限、对流加扩散 CFL 和对角级真实波速加扩散 CFL 允许步长中的最小值。对角级间隔为 `(1−1/√2) Δt`，起步上限不超过 0.42，试算上限为 0.5。全步对流加扩散 CFL 不能超过 1。超过原显式波速候选时，用[混合物的热力学微分](../src/flow_block_predict.cpp)先估计本级压力和速度。预测不更新库存。此频带模式在每次校正级压力后，按同一网格上新旧压力梯度之差估计面法速变化。原动量已有上次压力冲量，故速度预测只用本次校正量。梯度按斜面与实际边界重构，沿用本级对角时间间隔。各级仍从固定基态用实际通量回算，检查压力功、分质量输运、总能、EOS、正性和收支。实际面通量及加源后的状态都要通过限步检查，拒步后从原库存重做。

原生直角网格的 `time_integrator=acoustic` 可在同层给 `resolve_frequency_hz`，共用频率上限和输运检查。选择频率后，若声学 CFL 大于 1 且第一次压力试算无法恢复物态，程序可用紧致声学算子预估一次压力增量，从相同步首重算。首次失败占用原迭代预算，时间权重、实际通量和接受条件不变。该初猜只帮助非线性求解，短波的时间分辨率仍需单独检查。显式密度基不能启用此选项。

[驻波短验](../tests/integration/combustor_pressure_wave.py)使用同一压力场和网格比较三种压力推进方式，另以同一物理时间复核 GKC 的频率限步。主模态为每波长 24 格，另有独立的短波扰动。检查主模态的幅值比和相位差、短波残量和封闭域总能。结果限于所用时间步和弱声波。

```sh
python3 tests/integration/combustor_pressure_wave.py duct /path/to/h2o2.yaml
for m in original midpoint gkc band; do
  mkdir -p "duct/$m"
  python3 tools/combustor_run.py "duct/$m.json" --case "duct/$m/plan" \
    --output "duct/$m/start" --trace-stages --launcher mpiexec -n 2
done
PYTHONPATH=tools python3 tests/integration/combustor_pressure_wave.py check duct
```

使用 `--trace-stages` 时，共点块的 `GAS block_limit` 在每一接受步报告步首全波加扩散率 `full_hz`、全波率 `wave_hz`、对流加扩散率 `transport_hz` 和扩散率 `diffusion_hz`（s⁻¹）。各项在同一单元内组合，再分别取全域最大，不能把不同格的最大值相减来求声速。`cap_s` 包括输入上限和剩余时长，`full_s` 是按全波加扩散率算出的步长。`control` 记录最终控制项。压力投影补充本次接受尝试中各次扫面的最大 CFL、末次 EOS 和速度缺陷及 `continuity_kg_s`。连续性按单元的储量变化率与同一组面通量之差核对。还须单独核对含喷雾和反应的整步库存。

计量入口按静温、组分、方向和规定流量求相容压力。定压口会随校正流量换向。回流时，外态提供温度、组分和切向速度，法向速度由实际质量流量和面密度求得。静止外态仍允许回流。开启诊断后，分区压力基、原生声学及 CPU AMR 压力积分用 `pressure.csv` 记录外迭代和线性迭代次数、实际状态方程误差、线性求解的相对真残差与逐格质量余差最大值（kg/s）。分区与 AMR 另记速度迭代误差，GKC 另记守恒态迭代误差。原生声学给出接受步和退步前的输运上界。续写旧分区表时沿用原列数。迭代次数包含失败试算，方程余差只看接受步各隐式级。连续性用格内质量变化与同级定向净流率核算，分裂源及全域累计收支另见 `balance.csv`。`residual.csv` 的密度变化率包含真实膨胀。端口标记 `pressure_step` 表示接受的整步面通量。无反应物种记录用 `pressure_transport`，有反应用 `strang_cv`。原生总能配置仍写 `supersonic.json`，可在 `material.json` 和启动输出中查看方法。该入口与直角压力基的焓方程及其存档分开。

```sh
hundun prepare chamber.json --output case-blocks
python tools/combustor_check.py case-blocks
mpiexec -n "$ranks" hundun start case-blocks --output run-blocks --steps 2 --max-dt 1e-7 \
  --diagnostics-interval 1 --restart-interval 1 --output-interval 1
mpiexec -n "$ranks" hundun resume case-blocks --from run-blocks --from-step 1 \
  --output next-blocks --steps 1 --max-dt 1e-7 --diagnostics-interval 1 --output-interval 2
```

建例后，检查工具核对机理、外部网格与 STL 的内容摘要，列出入口区号、流股与规定供量。实际湿格、通流面积和初始库存由 MPI 启动时计算。复算同一步时使用相同 `--max-dt`。保留工程输入所引用的 `Decomp` 和 STL 相对位置。准备目录只记录外部几何的路径与内容摘要，启动会校验。每个分区对应一个进程。`HUNDUN_BLOCK_TOTAL_ENERGY` 以原分区顺序存流体单元，恢复要求网格、气固顺序、配置和分区数不变。既有 COAST 重启动仍由其原入口读取。

`Visit/solution.visit` 的二进制结构网格用原顶点坐标，`CELL_DATA` 为格均量。积分先选 `FluidMask=1`，乘 `CellVolume`（m³）。固体上写零占位。此处 `transport.csv` 的 `rank` 与零基 `i,j,k` 共同标识限步位置，`screen` 的 `shared` 按已访问的共享流流面累计。可用[两分区斜通道](../tests/integration/combustor_blocks.py)复现等压贯通流。[斜射与回流对照](../tests/integration/combustor_block_pressure.py)使用相同的网格和机理。对两份输入均选 `--solver pressure`，保留两个时间步的端口诊断，按 `check 贯通输出目录 斜射输出目录` 核对切向动量、动能和回流组分。

可用同一条命令检查共点分区的两种算法。以下示例读取上面第 2 步的网格、库存和端口，同时累计前两步的物种与元素收支。逐分区读取只需要 NumPy。直角网格点数据仍需要 VTK Python。

```sh
python3 -B tools/combustor_fields.py case-blocks run-blocks --step 2 \
  --ports-run run-blocks --exchange-run run-blocks --balance-from 0
python3 -B tools/combustor_fields.py case-blocks next-blocks --step 2 \
  --ports-run next-blocks --exchange-run next-blocks --balance-from 1 --balance-run run-blocks
```

共点分区按原区名和从 1 开始的区序号连接端口与交换量，面积取 MPI 汇总的有效面积。`walls,0` 含所有未分配的湿壁，静止无滑移壁可加 `--wall-heat` 读取入气热量。壁面能流已经计入总量。压力修正步用 `pressure_step`，显式 RK 步用 `rk_mean`。0 步库存取第 1 步 `balance.csv` 的初始积分，来源标为 `first_step_balance`，包含热区和原档转入的初值。正步号取保存的完整体场。逐格回调同时使用 `data["partition"]` 和区内 `i,j,k`。可以直接打开原分区 `Visit/solution.visit`，无需转换回直角格点。

### 在原分区上加入喷雾

两种算法都可以在上述输入中增加 `spray`。同一机理要包含指定的蒸气物种。液体热表的参考焓由气相蒸气焓和参考潜热确定。单点与环形喷嘴使用全局物理坐标，长度为 m，角度为 rad，质量流量为 kg/s。网格固定时使用 `grid="fixed"`、`evaporation="abramzon_sirignano"` 和 `breakup="none"` 或 `"tab"`。一个喷嘴无论包含多少喷点都只计量一次。环中心允许落在固体内，实际喷点必须位于有效流体单元内或其边界。

固定共点分区的压力基和显式密度基可在 `spray` 中设置 `"evaporation":"abramzon_sirignano"` 和 `"reversible":true`，试用蒸发与凝结。省略 `reversible` 时保留单向蒸发。直角网格、AMR 和其他蒸发模型请省略该字段。启用后，准备目录中的 `supersonic.json` 和 `material.json` 都记录该开关，启动行含 `reversible=true`，原生检查点的 `fixed_spray` 行带 `reversible`。双向和单向检查点不能互换，续算须沿用原准备目录的配置。

`species_step.csv` 中蒸气的 `phase_kg` 和分区 `exchange` 表的 `gas` 行均按进入气相为正，负值表示净凝结。跨包、跨格或跨步的正负交换可以抵消。这些净值不能用来反推凝结总量，也不能代替各场供体库存检查。

液滴按轨迹穿过的单元分段积分。每一段都用本格气体状态，在同一格施加质量、动量、总能与蒸气交换。跨进程时传递剩余时间和下一试探步长，后续按原误差容差和相同上限自适应。外边界只在有效通流面允许逸出，其余固体按静壁弹性反射。两个求解器均在输运后、定容反应第二个半步之前交换，拒步撤回本步的计量、粒子和源项。指定 `initial_field` 从纯气相档建立新喷雾时液滴初始库存为零。已有液滴与计量余量随原生档在相同分区恢复。

启用 `breakup="tab"` 时，两种共点分区算法均保留液滴表面能和形变能。飞行中，气相收到的总能等于本格液滴焓、平动动能、表面能和形变能变化量之和的相反数。喷入或流出时，液滴携带这四项能量。瞬时破碎只在液滴内部将形变能分给新增表面和子滴平动，不再给气相添加第二份源。分段计算和子滴生成使用同一温度下的密度、表面张力和液滴重数。液滴质量归零时，两项储能也归零。极小子滴仍受气膜、物性和自适应积分下限约束，达到下限可能导致退步。

每个接受步的 `exchange<步号>_<分区>.csv` 在该模式附带 `tab_storage=1`。按相同步号和分区读取 `breakup<步号>_<分区>.csv`，先跨区求和，随后比较各时层库存。`flight_j` 是飞行过程中两项储能的净增量，`converted_j` 是破碎时消耗的形变能。后者应与 `surface_gain_j` 和 `kinetic_gain_j` 之和相符。`combustor_fields.py` 的 `spray.balance.energy_defect_j` 包含这两项库存和进出量。`bulk_energy_defect_j` 单列只计焓和平动时的差额。旧输出沿用原口径，跨越两种定义的时段应分开核算。原生液滴档中的温度、直径、重数、形变和形变速率足以恢复储能，从旧档开始按新算法推进时须单列接续点。

下面的[斜通道输入生成器](../tests/integration/combustor_block_spray.py)用于核对穿面与收支。示例用 37 个环形位置、固定包质量和甲醇演示参数。将 `pressure` 换为 `density` 可在另一目录测试相同输入。结果中的 `phase_kg` 为蒸气质量交换，`reaction_kg` 为化学反应增量。即使进口和喷雾含同一燃料，两项也要分别核对。

```sh
python3 -B tests/integration/combustor_block_spray.py generate duct /path/to/gri30.yaml pressure
hundun prepare duct/input.json --output duct/plan
mpiexec -n 2 hundun start duct/plan --output duct/result
python3 -B tests/integration/combustor_block_spray.py check duct/plan duct/result
python3 -B tools/combustor_fields.py duct/plan duct/result --step 2 \
  --ports-run duct/result --spray-run duct/result --exchange-run duct/result --balance-from 0
```

在上述 `generate` 和 `check` 命令末尾都加 `--condense`，可将同一合成算例改为净凝结检查。入口与液体物性保持不变，背景与热环的初始甲醇摩尔分数均取 0.65。初始蒸气分压约 65.86 kPa，高于 320 K 注入温度下的饱和压 40 kPa。

用 `drops{步}_{进程}.csv` 的双字段 ID 跟踪颗粒。`cell` 由各分区有效单元数的前缀和与本区流体单元序号组成，从零开始。计量见 `feeds`，每步交换量见 `exchange`。当前覆盖实验性的固定共点分区，未验证液膜、相邻非匹配面、随机场喷雾和旧多场气液档直接转入。

#### 用数量分布指定粒径

固定网格喷嘴有两种计量方法。固定包重方法沿用 `represented_mass_per_parcel_kg` 和 `droplet_diameter_m`。要让每个包代表相同的液滴数，在同一喷嘴对象内删去这两项，再加入以下成员。这里的重数和粒径仅为演示参数。

```json
{
  "number_distribution": {
    "multiplicity": 1.5,
    "cdf_m": [[0, 0], [0.000006, 0.05], [0.000008, 0.50], [0.000010, 1]]
  }
}
```

每行依次为直径（m）和按液滴数累计的概率，两列分别严格递增，概率由 0 到 1。程序在相邻概率点间线性内插直径。若起点直径是 0，首段概率集中在首个正直径上，末段保留。包重为 $N\rho_l(T_{\rm inj})\pi d^3/6$，其中 $N$ 为重数。环形喷嘴默认各站点等概率，逐次独立采样。原有数据若按最近索引抽点，可在 `number_distribution` 中指定 `"site_law":"nearest"`。指定 `"repeats":"last_at_site"` 会使同一试算中重复抽到同一站点的包使用该点最后一次抽到的直径，包数和 ID 全部保留。两项各自独立。

`feeds` 表中 `injected_kg` 是累计实喷量，`residual_kg` 是累计需求减实喷量。按数计量时 `parcel_kg` 留空，余量为负表示超供。下一步先抵扣，已足额就不消耗新的抽样序号。拒步不改变已接受计数和余量。含数量分布的算例要用支持此格式的版本恢复。AMR 喷雾仍用固定包重。将上面的生成命令加上 `--number` 可复现按数计量，跨目录核账用 `resume ... --from RUN --from-step 1 --steps 1` 后配合 `--balance-from 1 --balance-run RUN`。

### 在同一组共点分区上导入物理初值

工程文件根对象可用 `"initial_physical_file": "seed/manifest.json"` 指定一次性初场。保留背景 `initial` 和原网格的 `mesh.decomp`、`mesh.cell_masks`。不要同时给 `initial_field`、`initial_profile` 或 `pdf.pair_spread`。准备时核对清单与目标配置，首次启动时逐区核实分片、可恢复的热力学状态、样本均值、液滴位置和 ID。请先按目标机理的生成能基准转换源文件，程序不会自动从一个机理推断另一个机理的组分。

用工程建例工具将 `mesh.file` 分区，或从 `mesh.blocks_file` 转换结构块时，物理清单路径相对于原工程 JSON 所在目录，使用正斜线。工具会把路径换算到准备目录，分片保留在原位置。Windows 下请把清单和目标目录放在同一卷。分片仍须按转换后的分区编号、湿格次序和几何摘要生成，改变分区后需要重新映射。

清单仅包含下表列出的字段。分片与清单位于同一目录。各项 SHA-256 摘要按文件原字节计算。

|字段|取值和含义|
|---|---|
|`format`、`units`、`encoding`、`layout`|依次为 `hundun.physical.1`、`SI`、`f64le`、`wet_i_fast`|
|`energy`、`history`|分别为 `total_with_formation`、`rebuild`|
|`gas_step`、`spray_step`、`time_s`|源档步号和物理时间，仅作来源记录|
|`mechanism_sha256`、`phase`、`species`、`closure`|机理文件摘要、相名、按输运顺序排列的独立组分名数组和单独的闭合组分名|
|`pdf_fields`、`liquid_fingerprint`、`config`|物理随机场数、液体材料的无符号整数指纹、分区配置摘要|
|`meters`|按喷嘴声明顺序排列，每项给 `id`、`ordinal`、`residual_kg`|
|`parts`|按从零开始的秩序号排列，每项给 `rank`、`wet`、`vertices`、`fluid`、`gas_sha256`、`parcels`、`drops_sha256`。其中 `wet` 和 `parcels` 为数量，顶点和气固摘要与已准备的分区配置一致|

**气相**　`fields.000` 等文件没有文件头，按去除外圈后 i 最快、仅保留流体格的顺序排列。每行先给密度、三向全局动量密度、总能密度和所有独立组分的分密度。再逐场给各独立分密度相对均值的偏差，最后给该场总能密度偏差。若有 n 种独立组分和 f 个物理随机场，每格共 5+n+f(n+1) 个小端双精度数。密度用 kg/m³，动量密度用 kg/(m²·s)，总能密度用 J/m³。无随机场时 f 为 0。

总能含生成能，均值接近零时各场的能量偏差可能相差多个数量级。仅在首次导入时，若能量偏差和超过均值检查门槛，但其绝对值仍不超过双精度机器精度乘以各场偏差的绝对值之和，程序从每场能量偏差中减去相同的均值舍入误差。气相守恒量和各场组分保持不变，随后逐格核验均值和各场热力学状态。原生恢复不执行这项调整。

每步小尺度混合后，若随机场能量偏差之和超过均值检查阈值、同时仍在机器精度乘以偏差绝对值之和的范围内，则按原检查顺序用前面各场偏差之和的相反数回填末场。改变量也须满足同一舍入界。该处理保留载体总能和各场组分，超出舍入界的误差仍由原收支与状态检查判定。

**液滴**　`drops.000` 等文件每包 112 字节，小端格式 `<QQQ11d`。前三项为分区内从零开始的湿格行号、ID 高字和低字。导入 ID 高字取 0，低字全局唯一且大于 0、小于 2⁴⁸。接着给三个位置、三个速度、温度、重数、包龄、单滴质量、直径，均按 SI 制。每个分区均需文件，无包时取空文件摘要。未启用喷雾时，`spray_step`、`liquid_fingerprint`、`parcels` 为零，`meters` 为空数组，`drops_sha256` 为空字符串，也无需液滴分片。

按数计量的喷嘴可以继承下一抽样序号和非正的余量，负余量表示已超供。固定包重仅支持两项均从零开始。新时钟的累计需求等于新实喷量加当前余量再减起始余量。各喷嘴只在计量归属格计一次。

导入后从第 0 步、0 s 重新积分库存和收支，按输入建立新的随机过程、混合根和破碎历史。继续已启动的计算请使用原生 `resume`，保留已准备的输入、网格、材料和原生检查点。恢复沿用检查点时层，不重新施加物理初值。

### 从共点分区的气相检查点开始新计算

若原工况已经形成火焰，需切换压力基与密度基算法，或改变供量、热边界、气相输运或反应设置后重新计时，可在新工程输入根对象中设置下面的 `initial_field`。保留 `initial` 作为热力学和未显式给定的边界参照，不再指定 `initial_profile`。两个路径相对于这个工程输入文件。

```json
"initial_field": {
  "case": "../base/case-blocks",
  "checkpoint": "../base/run-blocks/Restart/s1"
}
```

用新目录执行 `prepare` 和 `start`。保留源准备目录、源运行根目录的 `case_inputs.json`、原始网格和指定检查点，直到新算例第一次启动成功。源与目标均限固定共点分区的单气相总能计算。两者可分别选择 `pressure` 或 `density`。分区顺序、几何、气固标记、机理内容、相、热表、物种顺序和闭合种必须相同。进程数与分区数相同。程序用源配置读取原生档，检查每个分区及累计补偿文件，再把湿格的密度、动量密度、总能密度及各独立组分分密度直接交给新算例。启动时 `GAS initial_field` 记录源步、源时刻及新库存。

新算例从第 0 步、0 s 开始。初始库存按真实体积重新积分，边界交换、反应累计与时间步计数从零累计。新算例有了自己的检查点后，可独立用 `--restart` 或 `resume` 恢复。需要接续原时间历史时直接恢复原算例。跨机理、插值换网格、旧 COAST 多场和喷雾原档均不使用这个入口。

## 直接使用网格坐标表

非均匀直角网格可将整个 `mesh` 换为 `{"axes_file":"chamber.dat"}`。文件相对输入文件定位。坐标单位为 m，按 x、y、z 给出单元面位置，起点可以非零。例如下表给出 6 × 4 × 4 个单元。

```text
RUNTIME_AXES 1
grid 6 4 4
x 7
-0.001 0 0.00082 0.00155 0.00224 0.0029 0.00354
y 5
-0.002 -0.001 0 0.001 0.002
z 5
-0.002 -0.001 0 0.001 0.002
```

程序从同一表推导两端所需的尺寸、起点与范围，保存 `axes.dat` 与摘要。原生 [runtime_axes_v1](input-schema.md#reference-runtime-axis-cartesian-mesh) 以 binary32 表示面坐标，再用双精度计算几何量，舍入后各轴仍须严格递增。这一入口限三维直角网格，每个外侧面指定一个基本边界。原生密度基仍支持按机理计算组分扩散。

## 从 VTK 直角网格新建算例

使用带 NumPy 和 VTK 的 Python 环境运行[导入工具](../tools/combustor_mesh.py)。它在临时目录完成网格适配，再调用同一条 `prepare` 命令。生成的算例可以独立运行。已有原生算例和坐标表输入可继续直接使用 `hundun`。

```bash
python3 -B tools/combustor_mesh.py chamber.json --hundun /path/to/hundun --output chamber
mpiexec -n 2 /path/to/hundun start chamber
```

将物理输入中的 `mesh` 改为下列对象。文件路径以该输入文件所在目录为基准。`length_unit` 只用于网格坐标，其他变量仍用 SI。

```json
{"file":"liner.vtr","length_unit":"mm","fluid_field":"Fluid"}
```

- 支持单个三维矩形网格文件。`.vtr` 使用各轴面坐标，`.vti` 使用包含起始索引的均匀网格。`.vts` 的点必须严格构成按 x、y、z 排列的直角坐标积。`.vtu` 支持可精确映射到同一张直角网格的线性六面体和体素。旧格式 `.vtk` 也可携带这些数据集。`length_unit` 取 `m`、`cm`、`mm` 或 `um`。
- 取自外部网格的面位置要按 [坐标表精度](#直接使用网格坐标表) 检查。非零 ghost 标志、空白点、旋转图像、曲线网格及不能还原为直角格的单元不参与本转换。预处理前须导出完整物理域。
- 可省略 `fluid_field`。给出此键时，读取**单元数据**中对应的 0、1 数组。0 表示固体，1 表示流体。该定义和 `obstacles` 二选一。原有[实体壁约束](#直角网格燃烧室壳体与内部实体)同样生效。
- 可在任一 `type=inlet` 的侧面添加 `zones`。例如将下面的对象作为 `boundaries.x-`，其中的流股在 `streams` 中定义。

```json
{
  "type": "inlet",
  "state": {"stream":"premix","temperature_k":1450,"pressure_pa":101325,"velocity_m_s":[12,0,0]},
  "zones": {
    "cell_field": "PortId",
    "states": {
      "17": {"stream":"pilot","temperature_k":1190,"pressure_pa":101325,"velocity_m_s":[15,0,0]}
    }
  }
}
```

默认读取该侧最外一层流体单元的整数编号。0 沿用该面的基本条件（`inlet` 为原流股、`no_slip` 为壁面），正编号与 `states` 的键逐一对应。实体覆盖的面不计入入口。各侧可用不同的数组名。一个侧面只允许 `zones` 或手工 `patches` 中的一种。

普通网格保留原来的矩形分区和端口编号。孔口过多、矩形分区超过 256 个时，工具可以把同一侧同一物理区的全部开孔合并登记。需要按物理区直接登记时，在 `zones` 中与 `states` 并列添加 `"layout": "rows"`。例如一组 200 个孔共用一个质量流量时，只在该区的 `state` 中给一次总量。求解器按实际通流面积分摊，孔数和 MPI 分区数不改变总量。固定网格和 AMR 使用相同的底网格面编号，细层继承父面的边界条件，收支按实际接受的叶面通量计算。

使用 `layout` 后须重新准备算例。按 `side` 和 `zone` 对照 `material.json`、端口收支和面网格，避免跨布局沿用旧 `patch` 号。每侧使用同一种表示。`rows` 的每个三元组为 `[j, i_begin, i_end]`，去掉法向后，两个切向轴按 x、y、z 排序。`j` 为第二切向的全局零起始编号，第一切向取 `i_begin ≤ i < i_end`。按 `j` 和 `i_begin` 排序，只列实际通流面，不得重叠。输入 JSON 仍须在 1 MiB 以内，所有侧面和内部供气合计至多 256 个原生端口状态。

父面为 `inlet` 时，未标区的流体面继承基本入口。质量流量入口的基本流股也需要通流面积，在行段布局中占一个额外状态。需要让未标区成为实壁时，使用[带孔绝热壁](#perforated-wall)。手工指定矩形时也可以给每个窗口填写 `zone`，同一侧同一编号应使用相同流股。

`material.json` 的 `inlet_patches` 保留原区号和各窗口编号。使用 `--ports-run` 读回时，`ports.inlet_zones` 按侧面和区号合计面积、进流与出流。这部分是 `ports.faces` 的子集，计算净流量时只计一次。速度入口的编号 0 列在该侧基本面记录中。正编号窗口覆盖全部通流格面时，`boundaries` 中该侧标记 `background_active=false`，保留基本状态作为边界定义，不将其计作供燃。速度入口的有效覆盖由流体格面逐个计数，避免面积相减的舍入误差。旧准备目录沿用生成时的燃料登记，如需更新请从原输入重新准备。流量入口的编号 0 由所有未标记的通流窗口合并得到。内置的[接入检查](../tests/integration/combustor_grid.py)可根据本机 Cantera 的 `h2o2.yaml` 生成带流体标记、两股气流及 WALE 模型的非均匀网格，供替换网格与流股时参考。

```bash
python3 -B tests/integration/combustor_grid.py /path/to/hundun fresh-work /path/to/h2o2.yaml tools/combustor_mesh.py
```

<a id="surface-input"></a>

### 从独立的入口面文件读取分区

如果体网格没有入口区号，将同一侧的开放面单独导出，在该侧 `zones` 内增加 `surface_file`。以下示例仍用上文的 `state` 供给基本气流，在区号 17 供给另一股气流。两种求解器共用这份定义。质量流量入口、按当量比分配燃料和空气、各区旋流均沿用各自的状态写法。

```json
{
  "surface_file": "inlet.vtp",
  "cell_field": "Feed",
  "states": {
    "17": {"stream":"pilot","temperature_k":1190,"pressure_pa":101325,"velocity_m_s":[15,0,0]}
  }
}
```

- 文件名相对于输入 JSON。可用 VTP、面单元 VTU 或相应的旧 VTK。面单元数据 `Feed` 是非负整数。一个文件只含指定外侧的全部气体开口，基本状态也要以区号 0 给出。不要包含固体面，固体用体网格标记或缺失单元策略指定。
- 坐标和单位与源体网格一致。保留原顶点精度。点号、面序和绕向可变。直角格每个开放格面需要一个按边界顺序连接的四边形，或两个沿同一对角线剖分且区号一致的三角形。若从 VTK 的 Pixel 导出四边形，原局部顶点需要按 0、1、3、2 重排。
- 使用 `mesh.cartesian` 时，需与**源体网格**的入口三角片一一对应。四边形按第一、第三顶点的对角线剖分，若与源面不同，应直接导出对应的三角片。匹配后仍检查各区离散面积。重叠、缺口、不同的面剖分或变形后的几何不会用最近面补齐。
- [面区读入器](../tools/combustor_surface.py)把文件摘要、字段名和片数写入 `source_mesh.json` 的 `inlet_surfaces`。核对 `material.json` 中各区的流股、面积和目标流量，实际流量见 `ports.csv`。这个选项只为已有平面入口指定流股，内部斜面、同一侧混用出入口或独立出口背压区仍不适用。

若保留了体单元区号和独立面文件两种建例结果，可运行[输入对读](../tests/integration/combustor_surface_check.py)。三项参数依次为使用面文件的 JSON、使用体标签的新建目录、使用面文件的新建目录。脚本核对来源摘要、几何、原生配置和材料清单。应在推进前比较。

### 使用乱序六面体或体素文件

```json
{"file":"volume.vtu","length_unit":"mm","fluid_field":"Fluid"}
```

使用 VTK 9 的体网格连接表。每个共享顶点须有唯一编号。六面体可有不同的局部轴序，必须保持合法的右手连接。所有棱必须连接同一全局坐标轴上相邻的两个面。重叠、重复点、悬挂节点、独立表面网格和斜切单元不能无损映射。入口区号可写入贴边体单元数据，也可[单独提供与开放格面重合的面文件](#surface-input)。

优先保留整个外框和流体标记。文件仅含流体单元时，用 `{"file":"gas.vtu","length_unit":"mm","missing_cells":"solid"}` 显式把外框内未提供的格子定义为实体。默认要求完备覆盖。可用坐标范围由文件中实际出现的顶点决定。最外层纯实体被全部删除时，外框可能缩小，原来的内部壁面会变成外边界。此时必须核对新外框位置与六个边界类型。实体坐标不能靠残存单元外推。

[网格适配层](../tools/combustor_vtk.py)按原单元顺序对应到求解器索引。`source_mesh.json` 记录源网格文件摘要、长度单位、掩膜约定及材料清单摘要。保留原网格，单独更换文件名不影响几何。运行和重启动使用原生网格与状态。可用[连通性检查](../tests/integration/combustor_volume.py)重排既有非均匀示例的点和单元，对比两种求解器的准备目录。

<a id="cartesian-geometry"></a>

### 体网格上的固定直角网格离散

当原网格不能按原单元计算时，可显式指定 `mesh.cartesian`，由[几何适配层](../tools/combustor_embed.py)生成一套两端共用的等距网格。此方式改变计算单元。解保存在生成的网格上，不能视为原四面体上的非结构有限体积解。可直接导入的直角网格优先沿用前述路径。

```json
"mesh": {
  "file": "chamber.vtu",
  "length_unit": "mm",
  "fluid_field": "Fluid",
  "cartesian": {
    "cells": [40, 32, 32],
    "max_volume_error": 0.05,
    "max_open_area_error": 0.05
  }
}
```

输入采用共享节点、正体积、无重叠的线性体单元。采用平面三角形剖分外表面，逐个检查内部四面体剖分是否保留各原单元体积。非平面面片导致不符时，须先提供共形四面体网格。可用 VTU 四面体、楔柱、四棱锥、六面体或体素，也可用三维 VTS。须先去除表面单元、重复分区和虚单元，流体外表面需闭合。未指定 `fluid_field` 时全部体单元视为气相。坐标轴与外框对齐，入口、压力出口和周期端面均应在外框平面上。按贴边体单元的区号定义不同进气流股。若要保留任意倾角的进气面、切割单元的面积或原贴体层，请另选网格方法。

```sh
python3 -B tools/combustor_mesh.py setup.json --preview --output review
python3 -B tools/combustor_mesh.py setup.json --hundun /path/to/hundun --output chamber
mpiexec -n 2 hundun start chamber
python3 -B tools/combustor_export.py chamber chamber-out chamber/computational.vti --output gas.vti
```

预览只需 VTK 和 NumPy。用 VisIt 或 ParaView 打开 `review/computational.vti`，按 `GasCell=1` 检查气路，用 `HF_SourceId` 追溯格心所在的原单元，固体为 −1。若有区域标记，同时核对 `InitialRegion` 和各端面的 `Inlet*`。格心按四面体重心坐标定位，端面按源网格的开口三角形独立定位。落在共享面上的格心取相邻流体单元中编号最小者。源场量不会自动插值到新网格。固体边界按静止无滑移台阶壁面处理，固定网格不可叠加 `obstacles`、`missing_cells` 或 `amr`。喷雾选择固定网格时按下文指定 `spray.grid`。

- `review/source_mesh.json` 内的 `cartesian` 记录原网格和计算网格的摘要与相对偏差。气相总体积和各初态区体积分别检查。各端面有效面积和各进气区面积也分别检查。偏差按计算值减源值再除以源值计算。示例两类偏差各限 5%，应按所需精度及网格收敛性确定。
- 每个开口在边界处与首层格心的通断需一致。按每个内部壁面三角形重心邻近的八个格心检查能否看到流体和固体。这项检查有助于发现消失的薄壁与窄缝。它不能保证孔形、连通拓扑、实际壁面积或边界层已分辨，须检查局部几何并做必要的加密。
- 离散偏差越限时预览仍保存可生成的网格与错误记录，退出码为 2。正式准备拒绝不合格的输入，对通过的算例还将核对原生程序读入的体积和各开口面积。每次均选择新目录。正式导出请提供准备目录内的 `computational.vti`，坐标单位为 m。
- 对纯四面体输入可用 `python3 -B tests/integration/combustor_geometry.py setup.json review chamber gas.vti` [复核体积和格心归属](../tests/integration/combustor_geometry.py)。该检查需要原始输入、预览与正式结果来自同一配置。

### 只有燃烧室表面时

[表面导入器](../tools/combustor_shell.py)支持闭合的 VTP 和 STL。导出**气体所占空间的边界**，在所有进出口上加几何端盖。端盖用来标明通流截面，入口和背压仍由 `boundaries` 指定。各面的绕向须一致，内部挡板或实心件的外法向须从气体指向实体。顶点坐标完全相同才视为同一点。不要留缝、交叠面、自交或零厚度隔板。VTP 可用每片的 CellData 指定入口区号。STL 不保存这些数组，适合用整面供气或另给匹配的入口面文件。

```json
"mesh": {
  "file": "chamber.vtp",
  "length_unit": "mm",
  "cartesian": {
    "cells": [40, 32, 32],
    "bounds_m": [[-0.003, 0.017], [-0.008, 0.008], [-0.008, 0.008]],
    "max_volume_error": 0.05,
    "max_open_area_error": 0.05
  }
}
```

- `bounds_m` 是可选的计算箱，按三个轴依次给下、上限，单位始终为 m。省略时使用表面包围盒。显式范围应包住整个气域，开放端盖仍应在对应的计算箱面上。若 STL 的坐标存为单精度，输入的边界平面换算回源单位并取同一精度后必须对应原平面。此匹配保留原始顶点及用户指定的计算范围。封闭侧可保留实体格余量，以便表示圆形壳体。开口所在平面与气体相接的部分须全部为相应开口，不能混入同面实体端壁。
- 沿用体网格的预览和准备命令。程序核对有向边，独立积分原气域体积，再沿三轴逐一统计射线穿越。同一格心的内外分类须一致。`source_mesh.json` 内的 `cartesian.rays` 列出各轴的穿越数、内表面格面数、气体或实体比格间距更窄的段数。格心压在表面、跨过固体却仍把相邻气体连通、开口失配等情况需要调整网格。整格近似仍可能改变湿周、细缝和局部流阻。
- 流体标记由壳体确定，勿另设 `fluid_field`。没有体内的单元号时，局部热区使用 `initial_regions`。输出按 `computational.vti` 的格心读回，不生成虚构的体单元归属。可用[同源几何核对工具](../tests/integration/combustor_shell_check.py)比较 VTP 与同一气域的四面体输入。

体网格和闭合面导入均检查入口、压力出口及周期面到第一层流体格心的连线。`cartesian.openings` 下的 `mismatched_cells` 表示端面与格心的气固判定有别，`blocked_links` 表示两端均为气体但连线被实体截断。任一项非零时请查看预览并调整分辨率。放宽面积误差不能疏通这些连线。离散检查只涉及实际采样的连线，细小结构仍需对照原始几何检查。

### 一个面区字段覆盖整个燃烧室

如果软件给每种物理面分配了一个整数编号，可在 `mesh` 中增加 `boundary_groups`，保留原来的 `file`、`length_unit` 和 `cartesian`。下列例子使用同一组 VTP 三角片上的 `Patch`，把两个入口、一个出口和两个内壁区分开。

```json
"boundary_groups": {
  "field": "Patch",
  "regions": {
    "11": {"side": "x-", "zone": 0},
    "12": {"side": "x-", "zone": 17},
    "23": {"side": "x+"},
    "30": {"wall_zone": 17},
    "33": {"wall_zone": 31}
  }
}
```

| 原面组 | 物理条件写在哪里 |
|---|---|
| 11 | `boundaries.x-.state` 为基本供气。入口的 `zone` 省略时也取 0。 |
| 12 | `boundaries.x-.zones.states.17` 给另一股气体。不要再给 `zones.cell_field`。 |
| 23 | `boundaries.x+` 给背压和回流状态。外平面按实际 `side` 指定。 |
| 30、33 | `internal_walls.states.17` 与 `internal_walls.states.31` 分别给出壁温。内部绝热片用 `wall_zone: 0`，不再提供 `surface_field`。 |

[分组读入](../tools/combustor_groups.py)按几何核对每片的实际位置。所有源面编号（含 0）须显式分配。若同一源编号同时用于不同侧，先按物理边界拆开。多个组可共用一个物理状态，`source_mesh.json` 仍按源组记录三角片数及各通流口、内壁的离散面积。每个通流组也执行 `max_open_area_error`。同一平面中的开口和实心端壁不能都占据首层气体格。导出时应保留足够长的进气段，使端盖对应实际开口。

当标签在独立文件时，在 `boundary_groups` 中再设 `"surface_file":"boundary.vtp"`。该文件要与气体边界的完整三角剖分一致，包括端盖、绝热壁及定温面。入口流量分配、旋流方向、液相喷射、壁温和能量离散沿用各自的物理设置，无需为两个求解器重复标网格。

### 核对实际边界面与分区

在固定网格上先检查准备目录，再按需配对同一次实算的原生 VisIt 与 `ports.csv`。两端用同一条命令，传入各自的目录。需要 NumPy 和 VTK。

```sh
python3 -B tools/combustor_faces.py chamber layout.vtp > layout.json
python3 -B tools/combustor_faces.py chamber step.vtp --run chamber-out --step 1 > step.json
```

每个四边形对应一个气体格的实际边界面，顶点按气体外法向排列。`HF_owner` 是从 0 开始、x 最快的全局流体侧格号，`HF_direction` 按 `x- x+ y- y+ z- z+` 编号 0～5。两者联合识别一个面。`HF_cell_ijk`、`HF_center_m`、`HF_normal` 和 `HF_area_m2` 分别是格索引、面心、外法向和面积。固体覆盖的外面和周期面均不列入。内部气固面只列流体一侧。

按 `HF_region` 在 JSON 的 `regions` 中查物理类型、流股、壁温、面数和面积。`HF_zone` 保留原区号，未编号为 −1。`HF_patch` 对应原生窗口，用于核对原始日志。同一区号的离散片合并计量，未编号的手工窗口单列。没有实算时 `HF_rank` 为 −1。指定 `--run` 时用有效的已拥有流体格确定分区，检查重叠、遗漏、输入指纹和面积。外侧各区还会给出已接受步的进出流量，正号表示净流入。压力基采用校正后的提交量，密度基采用 RK 时间加权量。区汇总不能代替局部通量。该工具不从投影后的多层场推断真实分区。

### 直接从网格区号指定初温及组分

如果网格中已有初态区域，可在输入顶层使用 `initial_zones`。例如单元标量 `InitialId` 为 6 的流体单元填入 1650 K 的空气。其余区号为 0 的流体单元保持 `initial`。局部初态继承全域静压与速度。这个编号与入口区号独立。

```json
"initial_zones": {
  "cell_field": "InitialId",
  "states": {"6": {"stream":"air", "temperature_k":1650}}
}
```

用上面的 `combustor_mesh.py` 导入，体积标签需为非负整数。实体由同一份网格的 `mesh.fluid_field` 指定。每个出现在流体区的正整数均须有且只有一个状态。导入器检查六个方向组合，取能保持原单元集合的较少分块。输出超过 256 块会提示改用其他初始条件，不会填补区域内的空隙。`material.json` 的 `initial_regions` 给出源区号 `zone`、索引下界、索引上界（不含）、流体体积、密度和焓。一个区号的体积对所有对应块求和。

已有[手动初态分区](#设置局部热区或不同组分的初态)时，两种写法只选一种。手填的长方体也可以加正整数 `zone`，同一编号使用相同流股和温度。接续从原生检查点恢复，初态标签只用于新建。

### 将原直角网格切成共点块

用 `tools/combustor_run.py` 建例时，可在 `mesh.file` 同级指定 `partitions`。这样可以在同一网格和边界上选择守恒总能压力基或显式密度基。省略该字段时，原直角路径和档案语义保持不变。

```json
"mesh": {
  "file": "liner.vtr", "length_unit": "m", "fluid_field": "Fluid",
  "partitions": [4, 2, 2], "max_error_m": 0.0
}
```

分区数依次为 x、y、z，每个块每方向至少两格。进程数等于三者之积，最多 1000。转换保持原单元、气固掩码及方向，按网格索引等分，余数分散到相邻块。块按 x 最快编号。共面块写为双向连接，固体仍由掩码确定。坐标以米写为 FP32。示例中 `max_error_m=0` 要求精确可表示。若原轴精度不同，先核对允许的坐标误差和 `Decomp/source_blocks.json` 的实际偏移。舍入后不再严格递增的轴一律拒收。

提供六个外侧面的 `boundaries`。分区入口可在 `inlet` 或 `no_slip` 背景上使用 `zones.cell_field`、`zones.states` 和 `layout="rows"`。标签 0 沿用背景条件。内部孔口使用 `internal_inlets.face_field`，在湿格指向固格的六个分量上按 −x、+x、−y、+y、−z、+z 标记，`states` 按区给出质量流率。同一区的供给量在所有分区的有效面上分配一次。源面标签、有效面积和块切分见 `source_blocks.json` 的 `partition`。可配合 `initial_profile` 新建热区，按同一布局使用原生检查点恢复。逐块 `initial_field.cell_data` 仍由 `mesh.blocks_file` 提供。

在共点块上使用 `--trace-stages` 时，`GAS block_work` 按步和进程输出。对每个接受步取各进程 `advance_ns` 的最大值，再按步求和。包括失败尝试的耗时。汇总本身、写场和存档不在推进时间内。`chem0_s`、`chem1_s` 为前、后半步在本进程内的反应处理，`sync0_s`、`sync1_s` 为其后的状态同步。每段另列活跃、低温、右端函数调用、同一单元等态场复用、区间缓存命中。GKC 的 `prepare_s`、`full_s`、`inner_s`、`trial_s`、`linear_s` 分别统计级内准备、全量装配、预测装配、守恒试算、压力校正。各项用于定位，不能将不同进程的峰值相加。分层预测若未通过物性反演，会在全体进程回到同一有效状态并重装完整通量。此操作计入原上限，次数见 `rebuilds`。

## 建例时检查库存和开口

含开口或喷雾的输入准备完成后打印 `INPUT_ESTIMATE`。两端用同一气相机理和网格。查看 `material.json` 的 `startup`、`boundaries` 与 `inlet_patches`，可在开始时间循环前核对下列量。

| 字段 | 物理含义 |
| --- | --- |
| `fluid_volume_m3` 与 `gas_mass_kg` | 以通流标记和物理坐标积分的流体体积与初始气相质量。加密覆盖的体积只算一次。 |
| `area_m2` | 扣除固体遮挡后的面或窗口面积。带孔壁的父面还包括孔间的湿壁，供气面积另见 `inlet_area_m2`。 |
| `metered_in_kg_s` | 各质量入口的目标进流总和。 |
| `velocity_reference_in_kg_s` | 由速度入口参考温度、压力、组分和法向速度估计的进流量。 |
| `initial_outlet_kg_s` | 出口处域内初态的质量通量积分，以流出为正。出口的回流参考状态只在反向流动时起作用。 |
| `liquid_feed_kg_s` | 配置的液体供给率总和。不并入气态进流和初始气体库存。 |

这些量有助于发现长度单位、壁面开口或初始密度与供气量不匹配的问题。求解器保留指定初态。实际流经开口的量看 `ports.csv`，体积储量变化和气液交换一起计入[接受步收支](#按接受步核查组分和元素)。

## 设置局部热区或不同组分的初态

默认把 `initial` 铺满流体域。可在同一 JSON 的根对象中加入 `initial_regions`。例如在上面的 8 × 4 × 4 网格中，给中央 2 × 2 × 2 个单元填入 1650 K 的空气，作为局部热初始化。

```json
"initial_regions": [
  {"lo_m":[0.003,0.001,0.001], "hi_m":[0.005,0.003,0.003],
   "stream":"air", "temperature_k":1650}
]
```

- 坐标单位为 m，使用全局坐标。两端对齐基础网格面，取下闭上开区间。可给 1 至 256 个互不重叠的长方体，每个至少覆盖一个流体单元。`stream` 指向 `streams` 中的气体。使用 VTK 导入器时，`length_unit` 只转换网格文件的坐标。
- 各区继承背景绝对压力和速度。组分和温度决定当地密度与热力学状态。压力基同时设置焓、时间层、物性、相邻分区的虚单元和初始质量通量，密度基按组分和内能建立守恒态。热区只在新算例启动时施加一次。持续供热或点火能量需要另设物理源项。
- `material.json` 的 `startup` 保留背景状态。`initial_regions` 给出各区网格索引、坐标、流体体积、初始密度和比焓。`gas_mass_kg` 及 `initial_outlet_kg_s` 已计入局部状态。恢复时用各自检查点，压力基恢复配置同时去掉 `initial_state` 和 `initial_regions`。

### 连续温度与组分初场

固定网格气相算例可以直接指定一个环形或球形热区。压力基和密度基读取同一份物理输入。在根对象加入下面的 `initial_profile`，与 `initial_regions`、`initial_zones`、`initial_field` 互斥。这里假定 `initial.stream` 为 `air`，`streams.pilot` 是以该空气为氧化剂、按当量比配好的流股。几何量统一用 m。

```json
"initial_profile": {
  "center_m": [0.004, 0.002, 0.002], "axis": [1, 0, 0],
  "radius_m": 0.001, "width_m": 0.0006,
  "temperature_k": 1600, "stream": "pilot", "blend": "equivalence_ratio"
}
```

`axis` 给出环面法向，可用任意非零向量。`radius_m` 为圆心到圆环中线的距离，取 0 得球形热区。格心到中线的最短距离为 d，权重为 `w = max(0, 1 − (d / (2 width_m))²)⁴`。温度从背景值按 w 线性过渡到给定值。超过两倍宽度的单元保持背景状态。峰值通常位于格心之间。

- 选择 `equivalence_ratio` 时，当地当量比为 w 乘以峰值流股的当量比。程序按机理元素和两股气体的组成计算化学计量质量比，再换算各组分质量分数。背景须为该配气所用的氧化剂。
- 选择 `mass_fraction` 时，按 w 对 `initial.stream` 和峰值流股的质量分数线性插值。两处指定同一流股即可只改变温度。
- 背景绝对压力和速度保持不变。建例按当地温度和组分求密度与总能，固体不计入气体库存。记录见 `material.json` 的 `initial_field` 和 `startup`。直角网格的两端均用 `initial.gas`，文件大小为 8 × 总网格数 × (物种数 + 6) 字节。共点分区网格在启动时按物理格心并行赋值，`evaluation` 为 `parallel`，不生成直角网格初场文件。输出目录与检查点各自独立。只在零时刻赋值，使用 `resume` 时从历史状态继续。参见[双求解器读回验证](../tests/integration/combustor_profile.py)。

## 指定气体质量流量

已知进气量、静温、方向和组成时，可在 `boundaries` 中指定供气量。例如，以下 `x-` 使用上面的 VTK 分区，基本流股 `premix` 供入 0.074 g/s，17 号区 `pilot` 供入 0.120 g/s。两者合计 0.194 g/s。若不分区，去掉 `zones`，在 `state` 中给整面的总流量。该例需要先定义这两股气体，完整样本可用下方命令生成。

```json
{
  "type": "inlet",
  "state": {"stream":"premix","temperature_k":1450,"direction":[1,0,0],
            "mass_flow_rate_kg_per_s":0.000074},
  "zones": {"cell_field":"PortId","states":{
    "17": {"stream":"pilot","temperature_k":1190,"direction":[1,0.12,-0.08],
           "mass_flow_rate_kg_per_s":0.000120}
  }}
}
```

```bash
python3 -B tests/integration/combustor_grid.py /path/to/hundun demo /path/to/h2o2.yaml tools/combustor_mesh.py --mass-flow
mpiexec -n 2 /path/to/hundun start demo/pressure
mpiexec -n 2 /path/to/hundun start demo/density
```

- 流量单位为 kg/s，取正值。方向按全局坐标填写，需指向域内，程序会归一化。流量入口不再填 `pressure_pa` 或 `velocity_m_s`。同侧各区使用同一类条件。初态、出口回流仍给绝对压力和速度。
- 每个区的流量按实际露出的流体面面积分配。父面为 `inlet` 时基本区也要有开口。标记区拆为多个窗口后，区总量只分配一次。手工 `patches` 具有同一正区号时须用一致的总流量与状态，没有区号的每个窗口各给一个独立流量。剩余开口分区后也计入 256 个状态的上限。
- 两种算法各自求静压和速度。压力基用当前面压、静温与组成求密度。密度基用内侧传出的声学特征求静压。适用于法向亚声速的单向进气，不在达到声速时截短给定流量。气体的对流质量通量相同，压力、湍流扩散和下游燃烧仍可能不同。
- 用 [端口记录](#按入口和出口核对质量流量)查看 `target_kg_s` 和 `error_kg_s`。误差等于实际净流入减目标。分区目标由各窗口合计，整面目标包含各分区。不能再把两行相加。

<a id="perforated-wall"></a>

### 只从端壁的孔口供气

如果端板有多处进气孔，且孔间是静止、绝热、无滑移的壁面，将该侧设成 `no_slip`，孔内再给质量流量。父面省略 `state` 和 `temperature_k`。例如 VTK 体网格端面的 `PortId` 数组用 11 标记预混孔，12 标记空气孔，0 保留壁面。

```json
{
  "type": "no_slip",
  "zones": {
    "cell_field": "PortId",
    "states": {
      "11": {"stream":"premix", "temperature_k":1450, "direction":[1,0,0], "mass_flow_rate_kg_per_s":0.000042},
      "12": {"stream":"air", "temperature_k":750, "direction":[1,-0.1,0], "mass_flow_rate_kg_per_s":0.000016}
    }
  }
}
```

用 `combustor_mesh.py` 或 `combustor_run.py` 读取带区号的网格。直接给矩形窗口时，用 `patches` 代替 `zones`，每个窗口提供 `lo_m`、`hi_m`、`state`，同一组孔用相同的正整数 `zone`。只将同组流量在露出的孔口之间分配一次。流体标记为 0 的固体遮挡既不接受供气，也不算外侧湿壁。当前组合支持压力基固定网格、密度基固定网格和均匀底网格的同步 AMR 气相求解。固定网格和 CPU 分层都可以在带孔端板上跟踪液滴。气相供给和液滴跟踪共享孔口在全局网格中的位置。颗粒逆流穿过供气孔时计入液体离域量，撞到孔间实壁时镜面反射并计入壁面冲量。表中 `outlet` 汇总所有开放边界的液滴逸出，包括逆流离开供气孔。液滴去向不改变规定的气体流率。示例见[穿孔端板与跨区喷雾](../tests/integration/combustor_panel.py)。

在 CPU 层级上，指定 `spray.grid="amr"`、`evaporation="abramzon_sirignano"` 和外壁定质量孔口。孔口范围按接触位置所在的父面判断。液滴逆流穿孔时停止气液交换。撞到绝热静壁时继续积分剩余时间，使用出发叶格的气态。`spray.csv` 中 `escaped` 为实际离域库存，`wall_impulse` 为壁面对液滴的冲量，二者都不属于 `to_gas`。见[斜穿孔缘与反弹的双端短测及压力基恢复例](../tests/integration/combustor_impact.py)。内置简化蒸发律不提供事件积分。

同一示例加 `--baffle` 可在压力基 GKC 或密度基显式层级中加入 `obstacles` 二值挡板。要求所有子格继承父格标记、内部为静止无滑移壁、液滴从流体内部发射。液滴路径按进入各个基础格的时间依次检查，短段两端都在气相也可能撞壁。反弹后重新积分剩余时间，气膜和源使用该次交换起点的流体叶格。每个方向的液滴 CFL 不超过 0.5。若遇到无法确定唯一壁面法向的同时碰撞则拒绝试算。这里不支持独立子格几何、内部供气、液膜或有限半径碰撞。检查 `surface.csv` 时按 `location=solid` 与 `location=outer` 分开统计同朝向的面。

层级 A–S 质量喷嘴可选 `spray.max_exchange_step_s`（正数，单位 s）。省略时每个流体步合计供液一次。指定后将流体步等分为满足上限的最少段数，每段起点按余量发整包。先对这一段全部液滴取气，再回填实际交换量，段间按当前叶格重新定位并迁移。单包的 `maximum_substep_s` 只管内部积分。各段都沿用本流体步的随机步号和连续喷射序号，气相投影、化学半步、重划与提交次数不变。段间读到已落源的气态，气相对流没有分段重算。更改流体步长可能改变释放时间、余量及随机地址，收支闭合不能单独证明时间分辨率足够。运行上述脚本并带 `--exchange` 可核对 200 ns 气相步、40 ns 喷雾段的包龄、穿孔、反射、供液及续算。

在 `material.json` 中检查该侧的 `area_m2 = inlet_area_m2 + wall_area_m2`。在 `ports.csv` 和 `port_exchange.csv` 中，窗口 0 是孔间壁，其余行是各孔。读取 `--wall-heat` 时，静止壁的热流取窗口 0 的能量通量。整侧导热还包含孔口的贡献。AMR 读回用原生输出目录的通量表，投影结果只提供场值。

[三维带肋片和挡板的输入示例](../tests/integration/combustor_apertures.py)中，64 mm² 的端面遮挡了 12 mm²，预混气和空气分别从 14 和 4 mm² 的孔口送入，留下 34 mm² 湿壁。可用 `python3 -B tests/integration/combustor_apertures.py /path/to/hundun ports /path/to/h2o2.yaml --modes pressure density amr` 生成并推进该示例。未构建 AMReX 时省去最后的 `amr`。

<a id="solid-body"></a>

<a id="internal-inlets"></a>

### 从燃烧室内部的孔口供气

当燃料喷孔位于计算域内部的固体表面时，在根对象中指定 `internal_inlets`。与外框入口共用 `streams`、机理和质量流量单位。需要固定网格的 `obstacles` 或通过体网格导入的流体标记。下面的片段假定已定义 `pilot` 和 `air` 两股气体。

```json
{
  "internal_inlets": {
    "file": "holes.d",
    "states": {
      "41": {"stream": "pilot", "temperature_k": 820, "direction": "normal", "mass_flow_rate_kg_per_s": 8e-6},
      "42": {"stream": "air", "temperature_k": 750, "direction": [-1, 0.1, 0], "mass_flow_rate_kg_per_s": 2e-6}
    }
  }
}
```

`holes.d` 相对于输入文件，纯文本，无表头。前四列分别为全局**流体侧**零基格号 `i j k` 和从流体指向固体的面方向。最后一列为正整数区号。以下取自[完整算例生成脚本](../tests/integration/combustor_internal.py)的三行。

```text
16 5 3 x- 41
15 8 3 y- 41
11 4 2 x+ 42
```

- `direction: "normal"` 表示逐面向气域喷入。首行从固体沿 +x 供气，次行沿 +y。给三分量时，归一化后的方向在该区每个面都须指向气体。当前只支持法向或固定向量、亚声速法向进气。
- `mass_flow_rate_kg_per_s` 为整个区的 kg/s。按真实通流面积分配到各方向。同一股燃料或空气可按[分流设置](#燃料和氧化剂分开进气)改用 `split_from` 和 `share`。准备时将外框与内部的供给合计核对。
- 一个面只属于一个条件，固体棱角相邻的不同面可分别供气。统一内壁温度自动排除孔口，显式温区不得覆盖孔口。余下壁面维持其定温或绝热条件。
- `material.json` 的 `inlet_patches` 以 `internal: true` 区分内部入口。`inlets.d` 保存有向面和原生分组的对应关系，参加续算核对。`ports.csv` 的 `face` 在此表示孔口的外法向，须与 `patch` 联合使用。`combustor_fields.py` 将同区不同朝向的流量合并到 `inlet_zones` 中 `face="internal"` 的一行。`combustor_faces.py` 可输出实际气侧位置和分区归属。
- 压力基沿用浸入界面给定通量法，按初始参考压强、指定静温和组成计算固定喷入速度，压力修正不改变给定面流量。密度基按当前内态和规定流量求入口状态。两端动量和能量响应可以不同。当前内部入口用于 CPU 固定网格气相，暂不联用 AMR、喷雾或空间旋流方向。

### 从网格的面标签取得孔口

用 [VTK 导入器](../tools/combustor_mesh.py)时可以免去人工逐格填写 `holes.d`。保留上例 `internal_inlets.states`，按网格来源选择下表对应项。

| 原始网格 | 替换 `internal_inlets.file` 的设置 | 标号方式 |
|---|---|---|
| 直接读入的直角体网格 | `"face_field":"Ports"` | 每格六个整数，顺序为 `x- x+ y- y+ z- z+`。只在流体格指向域内固体邻格的相应分量标正区号，其余置零。 |
| 由封闭表面生成直角网格 | `"surface_field":"Supply"` | 在内部供气三角面标正区号，其余面为零。可另给 `surface_file` 匹配原内部三角剖分。由非直角体网格生成时需提供该文件。 |
| 统一物理组 | 只保留 `states` | 在 `mesh.boundary_groups.regions` 中将内部供气面映射到 `inlet_zone`。外框仍用 `side`，其余内表面用 `wall_zone`。 |

例如，原面组 70、72 为同一供气区的两组孔口，71 对应另一股气体，90 为定温面。在[统一面组](#一个面区字段覆盖整个燃烧室)中加入以下四项，并给出外框的全部映射。编号 41 的总流量只指定一次。

```json
{
  "70": {"inlet_zone": 41},
  "72": {"inlet_zone": 41},
  "71": {"inlet_zone": 42},
  "90": {"wall_zone": 1}
}
```

表面导入时，每条从气侧格心到实心邻格的连线取第一次相交的三角片。`source_mesh.json` 的 `inlet_labels.zones` 给出各区面数、各方向面积及与原表面的偏差。每个供气区和相应的原始物理组分别按 `max_open_area_error` 核对。`cartesian.interface_facets` 包含全部气固交界，`cartesian.wall_facets` 仅统计扣除孔口后的壁面，后者使用 `max_wall_area_error`。若小孔消失或离散面积偏差过大，应先调整网格分辨率。流量按离散面积分配，孔口面积偏差仍会影响喷射速度和动量。

### 在分区网格的斜面或曲面上指定旋流

采用 `mesh.decomp` 或 `mesh.blocks_file` 时，定质量入口的 `state.direction` 可以给出空间轴线。以下写法适用于外表面和内部定向孔口。

```json
{
  "type": "solid_body",
  "center_m": [0.0, 0.0, 0.0],
  "axis": [3, 4, 0],
  "radius_m": 0.003,
  "tangential_to_normal": 0.55
}
```

`center_m` 是轴线上一点的全局坐标，单位 m。`axis` 为有向轴，准备时归一化为 **a**。用右手定则确定正旋向。对于面心 **x**、内法向 **n** 和轴心 **c**，先算 **t** = **a** × (**x** − **c**)，再取切平面内的分量 **w** = **t** − (**t** · **n**) **n**。最终面速度为 $\mathbf u=u_n[\mathbf n+(b/R)\mathbf w]$，其中 $b$ 为带符号的 `tangential_to_normal`，$R$ 为正的 `radius_m`。给定质量通量和求得的面密度决定 $u_n$，改变旋向不改变规定流量。投影后实际切法速度比为 $b|\mathbf w|/R$，仅在垂直于转轴的平面上按径向距离直接换算。零比值退化为逐面法向。

[斜面验证输入](../tests/integration/combustor_block_swirl.py)将一组旋流入口分解为两个常方向供气面，并独立指定一个跨区侧孔的投影方向。判断旋向需保留各自的力臂与切向动量。相对两侧的横向合力可接近零，绕轴角动量仍可为正。

### 在质量流量入口指定旋流

已知每股气体的流量和旋转方向时，可以把 `direction` 的三分量常向量换成剖面。下例使用给定静温及质量流量，也可按下一节换成 `split_from`。

```json
{
  "stream": "air",
  "temperature_k": 700,
  "mass_flow_rate_kg_per_s": 0.00012,
  "direction": {
    "type": "solid_body",
    "center_m": [0, 0],
    "radius_m": 0.003,
    "tangential_to_normal": 0.55
  }
}
```

- `center_m` 用入口面内两个全局坐标，单位 m。在 x 面写 y 和 z，在 y 面写 x 和 z，在 z 面写 x 和 y。参考半径 `radius_m` 须为正。正值按指向计算域内的法向量用右手定则，负值反转。例如在 x− 面的正 y 方向，正值使速度偏向正 z。
- 设内法向为 **n**，从指定中心指向面心的径向矢量为 **r**，法向速度为 $u_n$，输入的速度比和半径分别为 $b$ 和 $R$。面速度为 $\mathbf u=u_n[\mathbf n+(b/R)\,\mathbf n\times\mathbf r]$。轴心速度只有法向分量，切向与法向速比随半径线性增加。$R$ 用于定义速度比，不截断开口。$b$ 是该半径处的速度比，不能当作积分旋流数。给定质量通量时，密度变化可以改变 $u_n$。
- 两端使用同一[方向计算](../src/bc_swirl_detail.hpp)，按各面实际位置求值。供气按有效面积分配，方向不改变法向质量通量。静态温度、气相组分和边界算法保持各自的约束。各入口区可独立指定中心和符号。这个两分量中心写法适用于直角网格的指定质量流量入口，包括 CPU 上的 AMR 开口。速度入口不接受该剖面。原有常向量输入和原档语义保持不变。
- 分层时由父格确定孔口、物理区和材料，按各级实际子面中心求旋向。使用 `--trace-stages` 时，`AMR swirl` 逐个输出有旋流的入口窗口绕自身向内轴的角动量流率 `axial_moment_N_m`，单位 N·m。它采用接受步各级加权的入域动量通量，覆盖父面不重复计入。可用[三个孔口的旋向与力矩核对](../tests/integration/combustor_apertures.py)的 `--modes pressure_amr_swirl amr_swirl` 复查。
- [逐面参照](../tests/integration/combustor_swirl.py)可在小型 x− 双流股网格上把该剖面展开为逐个开口单元的常方向和供量份额。对照时使用独立运行目录，保持相同物理时刻。计量窗口编号和数量不必相同。

### 燃料和氧化剂分开进气

要改燃料而保持总流量与供气当量比，可以用[上面的两股气体](#直接给出燃料组成和当量比)定义一个名为 `overall` 的参考组成。它在 `streams` 中使用 `fuel_stream`、`oxidizer_stream` 与 `equivalence_ratio`。将下列字段放在算例顶层，指定两者合计的流量，单位 kg/s。

```json
"split_inlets":{"overall":{"mass_flow_rate_kg_per_s":0.000194}}
```

在相应的两个入口或同侧的不同入口区使用以下状态。第一个区域只进氧化剂，第二个区域只进燃料。例中二者都在 `x-` 面。入口不再重复指定质量流量。

```json
{"stream":"oxidant","temperature_k":1450,"direction":[1,0,0],"split_from":"overall"}
```

```json
{"stream":"fuel","temperature_k":1190,"direction":[1,0.12,-0.08],"split_from":"overall"}
```

若同一股气体分给多个区域，在各自的入口状态中加 `share`，给出该区域分得的比例。燃料和氧化剂的份额各自合计为一，省略时该区占整股。一个面上同一区号的所有窗口只分一次，按实际开口面积分配。流股内的稀释剂也计入流量。以 70% 甲烷、30% 氢气的摩尔配比为例，φ 为 0.8 时，0.194 g/s 分为 0.00826147 g/s 燃料和 0.18573853 g/s 氧化剂。`initial.stream` 仍需给出，它可以与供气组成不同。

```bash
python3 tools/combustor_fields.py pressure pressure-out --ports-run pressure-out --mixture overall
python3 tools/combustor_export.py pressure pressure-out volume.vtu --output field.vtu --mixture overall --species H2 CH4 O2
```

`ports.split_inlets` 从已接受的面通量还原供气当量比。任一股净流量非正或相应入口有反向流出时，保留正反流量并把反算的当量比记为 `null`。显示的当量比只针对同一组进气。

对于分别供气的流股，可以直接指定燃料端和氧化剂端。两者按照 `streams` 中的名字选取。例如，甲烷和空气分别名为 `methane` 和 `air` 时，以下命令读取两端的真实配比，稀释剂计入参考流股的质量。

```bash
python3 tools/combustor_fields.py density density-out --mixture-streams methane air
python3 tools/combustor_export.py density density-out chamber.vtr --output field.vtr --mixture-streams methane air --species CH4 O2
```

`--mixture` 选已定义的预混流股，`--mixture-streams` 直接选两端。两项择一。输出记录 `fuel_stream` 和 `oxidizer_stream`。若旧版 `material.json` 没有 `oxygen_demand_kmol_atoms_kg`，原目录仍按已有方式读回。需要直接选择两端时请用新版在新目录准备算例进行计算。勿替换既有存档中的材料清单。C/H/O 需氧量约定适用于包含这些元素以及氮和指定惰性气体的机理，正值端为燃料，负值端为氧化剂。其他元素可继续按直接配比输运。

混合分数 `Z = (β − β_o)/(β_f − β_o)` 用全部气相物种计算，保留真实范围。`ranges.bilger_z` 和 `mixture_fraction.mass_weighted_mean` 分别给出范围和质量加权平均。原网格结果用 `HF_bilger_z` 表示，端点名写入 FieldData。其他燃料、引燃气、喷雾或差异扩散都可能使两股气体的简单混合关系失效。不能把 Z 直接理解为未反应燃料质量分数。

## 在同一入口指定多股气流

以 12 × 12 × 8 个边长 1 mm 的网格为例，原点位于 (0, 0, 0)。把 `initial` 设为与下方空气入口相同的状态。保留原有 `air`，将 `premix` 换成两股流。主燃料 `fuel` 按质量比给出 `{"basis":"mass","composition":{"H2":7,"N2":93},"combustibles":["H2"]}`，引燃气 `pilot` 按摩尔比给出 `{"basis":"mole","composition":{"H2":1,"N2":9},"combustibles":["H2"]}`。将 `boundaries` 中的 `x-` 值改为下列对象。

```json
{
  "type": "inlet",
  "state": {"stream":"air","temperature_k":1100,"pressure_pa":101325,"velocity_m_s":[10,0,0]},
  "patches": [
    {
      "lo_m": [0.003,0.001], "hi_m": [0.008,0.004],
      "state": {"stream":"fuel","temperature_k":830,"pressure_pa":101325,"velocity_m_s":[14,0,0]}
    },
    {
      "lo_m": [0.009,0.005], "hi_m": [0.011,0.007],
      "state": {"stream":"pilot","temperature_k":1000,"pressure_pa":101325,"velocity_m_s":[8,0,0]}
    }
  ]
}
```

去掉法向坐标后，两个坐标沿 x、y、z 的顺序排列。矩形边必须落在网格面，不能互相覆盖，未覆盖区域沿用外侧面的状态。本例主燃料、引燃气和空气分别占 15、4、77 个面元。`material.json` 中的 `inlet_patches` 对应端口编号、流股和网格索引。两种算法对入口参考状态施加的约束不同，相同外部参考速度不保证相同入流量。

### 工程输入中的局部加密

均匀直角层级使用 `HUNDUN_ENABLE_AMREX=ON` 的 CPU 构建。共用工程输入选择压力基时，给出共享的 `transport`、`amr` 和 `"pressure":{"time_integrator":"gkc"}`。另选 `--solver density` 可使用同一物理输入做显式对照。两种算法都生成 `supersonic.json`，反应打开时均使用定容反应器和两个化学半步。层级压力沿用总能和各物种的守恒状态，输出端口的采样标签为 `pressure_step`。它与使用焓方程的固定直角压力算例有独立的存档格式。详见[层级压力](#amr-pressure)。

在根对象中给出 `amr`。仅设 `block_cells` 时使用单层多块。仅增设 `fine` 盒时使用固定的 2∶1 加密区。两角以米为单位，须落在基础网格面上。动态加密由 `adapt` 开启，可以单独使用，也可以一起指定初始细区。

```json
{
  "amr": {
    "block_cells": 4,
    "fine": [
      {"lo_m": [0.002, 0, 0], "hi_m": [0.004, 0.004, 0.004], "keep": true},
      {"lo_m": [0.003, 0, 0], "hi_m": [0.006, 0.004, 0.004], "keep": true},
      {"lo_m": [0.030, 0, 0], "hi_m": [0.032, 0.004, 0.004], "keep": true}
    ],
    "adapt": {"interval": 1, "hold": 0, "refine": 0.004, "coarsen": 0.002,
              "species_scale": {"OH": 0.00002}}
  }
}
```

示例取自[双进程反应流道](../tests/integration/combustor_adapt.py)，运行脚本时可选 `--solver pressure`，默认做密度基对照。在初始时和每隔 `interval` 个接受步重新标记。加密与粗化阈值须满足 `refine > coarsen > 0`，`hold` 指保留的标记周期数。加密时块长须为不小于 4 的偶数。可选的 `species_scale` 使用反应机理中的物种名和参考质量分数。具体判据见[原生网格标记](schemes.md)。

CPU 上对比不同步长时，两种求解器可共用物理时间标记。比如在 `amr.adapt` 内设置 `"interval":4,"period_s":2e-7`，从零时刻起每 0.2 μs 检查一次。若已接受四步仍未到目标时刻，先检查一次，下个目标时刻仍按原时间表。按相同物理时长比较时，可从 `regrid.csv` 核对标记时刻、修订号和覆盖率。设置相同周期仍可能选中不同细区。

可给 `fine` 一个盒或一组盒。各盒边界取基础网格面坐标，单位为 m。初始细区取并集，重叠处只计算一次。上例前两盒相交，第三盒单独覆盖出口，三者之间仍可保留粗网格。原生文件以 `lower` 和 `upper` 表示对应的基网格下标，含下界、不含上界。固定分层省略 `adapt` 和 `keep`。原生薄孔板测量仍限单盒。

使用 `adapt` 时，盒内 `keep: true` 持续保护覆盖该盒的整块，省略则从初次重划起允许粗化。反应算例可改用 `"fine": "regions"` 按 `initial_regions` 初始化细区。查看启动日志中的 `regrid_interval` 和 `regrid.csv` 的 `coverage`、`revision` 确认是否重划。边界区域由基网格物理位置给出。恢复使用原生层级检查点，绘图投影不含完整状态。压力基和非均匀轴表仍走固定网格。

### 让加密网格沿用燃烧室壁面

均匀直角网格的气相算例可组合 `obstacles` 与 `amr`。默认按基础格的 0、1 标记将同一材料传给全部子格。孔道、隔板或叶片比基础格薄时，可以单独提供下述子格几何。适用范围为 CPU、MUSCL、均匀直角基础格、无滑移绝热实体、已启用的输运和单场气体，可启用定容化学。子格几何使用同步两层，不与内壁温区、喷雾、热力学矩、随机场或 `fine: "regions"` 联用。

动态重划默认保护流体侧的壁邻格和供气窗口。将 `amr.adapt.protect_walls` 设为 `false` 后，普通壁面和供气窗口由加密盒及流场判据选择。下述混合父格和必要邻层始终保留。`surface.csv` 按从气体指向壁面的法向记录面积、压力和进入气体的力。粗网格被细网格覆盖的部分不重复计算。将 `transport.csv` 各层 `leaf_volume_m3` 相加即为气体体积。`screen` 的网格工作量包含已分配的固体格。

采用父格二值标记时，两种 CPU 层级都支持 `internal_walls` 单温或多温区。指向同一固格的不同流体面可设置不同温度。输入和 `walls.csv` 的面数按基础格面计，每个实际叶面使用所在层的半格法向距离、壁温物性和相邻气相组分。未指定的面绝热。正热率表示热量进入气体。`walls.csv` 按区记录已接受的龙格–库塔步平均功率，`surface.csv` 按朝向记录，`transport.csv` 按层给出该步热量，三张表不可相加。用 `combustor_fields.py --ports-run <运行目录> --wall-heat` 复核分区与内部表面的热率。

[含喷雾的双层例](../tests/integration/combustor_impact.py) 加 `--heated`。两个细层温区位于同一块薄壁的两侧，第三个温区位于粗层。指定温度参与气体导热，液滴与墙面仍按弹性碰撞处理，忽略碰撞瞬间的液固直接换热。

压力层级也可使用二值基础格标记和 2∶1 加密。固体不参加压力行、点积、化学反应及库存。气固面取当前级流体侧的压力，法向体积流率和压力修正流率均为零，保留无滑移应力和气相动量收支。开口计量扣除被挡住的面积。`surface.csv` 中的各向内壁冲量已计入边界收支。见[挡板和遮挡供气示例](../tests/integration/combustor_mask_amr.py) 的 `--solver pressure` 选项。此组合保留全步声速约束。加 `--subcells` 可检查 4∶1 细层上的带孔薄挡板。

### 用子格标记保留内部孔道

两种 CPU 算法均可选 2∶1 或 4∶1 的子格几何。压力修正按完整面上的子面形成响应。气固混合父格及其相邻父格必须留在细层，子格的壁面牵引和流体体积按实际气固标记统计。此方法使用网格面拼成的阶梯壁。它不对斜切控制体重建局部法向。

[几何转换工具](../tools/combustor_subcells.py)以工程输入的 `mesh.cells`、`length_m` 和 `origin_m` 为准。可从 COAST 分区局部轴表和二值实体标记导入，也可使用最细格的单字节二进制文件。两种输入择一。输出目录须为新目录。

```sh
python tools/combustor_subcells.py setup.json grid --runtime Restart/runtime_mesh --ratio 4
python tools/combustor_subcells.py setup.json grid2 --marker fine.d --ratio 2
```

`--runtime` 读取每个分区的 `local_axes_*.dat` 和 `block_*.dat`，剥去一层虚格。不同块可有不同间距。各分区须铺满整个域，彼此不重叠，每个原面必须落在目标细格面上。这一步只换算几何，不读取旧流场和分区调度。`--marker` 使用最细格尺寸，三个方向均将基础格数乘以倍率，x 最快，1 为气体，0 为实体。检查 `geometry.json` 中的体积和混合格数，再把生成的文件路径相对工程输入填写，例如

```json
{
  "obstacles": {"type": "no_slip", "file": "grid/fluid.d", "subcells": "grid/subcells.d"},
  "amr": {"block_cells": 16, "adapt": {"interval": 2, "hold": 1,
           "refine": 0.004, "coarsen": 0.002, "protect_walls": false}}
}
```

`fluid.d` 在任一子格有气体时取 1。同时含气体和实体的父格须提供 `subcells.d`，只读基础格标记会高估体积。首行格式为 `HUNDUN_SUBCELLS 1 nx ny nz ratio count`，后续每行 `i j k bits`，索引从零开始，按 x 最快的父格编号严格递增。`bits` 是无前缀十六进制整数，从最低位按 `ii + ratio*(jj + ratio*kk)` 编号，1 表示气体。只列内部既有气体又有实体的格。外侧首层格须能直接分辨边界。倍率 2 或 4 须整除块边长。没有混合格时省略子格文件，仍使用原有两倍加密。

混合父格及一圈邻格按整块覆盖，细层保存真实壁面。使用 `amr_view --finest` 可看清最小通道，投影到基础网格时用 `FluidFraction` 加权。原生 `plt` 的 `fluid_volume_fraction` 给出气体体积占比，部分覆盖格的守恒密度按气体体积归一。`--rates` 从有效叶格计算体积和源项。恢复使用同一几何的原生层级检查点。

[带孔口与隔板的流道](../tests/integration/combustor_mask_amr.py)可用 `--subcells` 检查四倍加密、薄壁开孔、重划、续算和投影。将 `amr_view` 与 `hundun` 放在同一目录即可同时检查投影。

## 给燃烧室外壁指定温度

在 `boundaries` 中按外表面给出热条件。下面是两侧热条件不同的示例，其余四个面仍按网格设置。

```json
{
  "y-": {"type":"no_slip", "temperature_k":550},
  "y+": {"type":"no_slip"}
}
```

`y-` 是 550 K 静止无滑移壁，`y+` 绝热。定温值需在气相机理的有效温度交集内。壁面不透流，无催化。此处的温度给在物理面上，首层流体格心温度由求解器计算。压力基在壁面组成和温度处计算物性，反射焓和温度只作为差分模板。密度基用壁面至格心的距离计算导热。内部实体默认绝热。分区定温见下节。

在 `run` 中设 `diagnostics_interval` 为 1。下面的例子读取两端同一冷壁输入第 2 步的热流。准备和运行均使用含 Cantera 的构建，`--wall-heat` 从 `--ports-run` 同目录读取该步诊断。

```bash
python3 -B tests/integration/combustor.py build/hundun cold /path/to/h2o2.yaml --mixture-averaged --cold-wall
for s in pressure density; do
  mpiexec -n 2 build/hundun start "cold/$s"
  python3 -B tools/combustor_fields.py "cold/$s" "cold/$s-out" --step 2 \
    --ports-run "cold/$s-out" --wall-heat
done
```

`walls.faces` 按外侧无滑移壁列出接触流体的面积、热功率及面平均热流密度。进入气相为正，冷壁吸热为负。未指定壁温时 `temperature_k` 是 `null`。没有接触流体的面积时不报告热流密度。总量 `heat_into_gas_J` 是当前接受步的壁面导热量，已计入能量方程。压力基取 `diagnostics.jsonl` 的 `conductive_by_face_W`，全边界的 `conductive_heat_input_W` 还含开口导热。密度基取 `transport.csv` 中按 Runge–Kutta 权重累计的 `heat_W`。这些数值不包含进气携带的焓、相间传热或内置固体的受力。

## 给燃烧室内壁分区定温

在固定直角网格中，`obstacles` 或导入的流体标记决定哪些流体面接触固体。要给所有这些面施加同一温度，将 `"internal_walls":{"temperature_k":900.0}` 加入根对象，默认区号为 1。要分别设置火焰筒、挡板等表面的温度，改用下列配置。

```json
{
  "internal_walls": {
    "file": "walls.txt",
    "states": {
      "17": {"temperature_k": 900.0},
      "31": {"temperature_k": 1850.0}
    }
  }
}
```

面表路径相对输入文件。每行给出从零开始的流体单元 `i j k`、从流体指向固体的方向及区号，例如 `7 8 8 x- 17`。方向为 `x- x+ y- y+ z- z+` 之一。区号为正整数。未列的面绝热。一个单元可以接触多个温区，同一面只能出现一次。区号和壁温必须能在网格、面表与机理温区内同时落实。准备后的 `walls.d` 与 `fluid.d` 一起纳入接续校验。

### 直接使用网格中的壁面区号

通过 [VTK 导入器](../tools/combustor_mesh.py)建例时，还可以从网格的 CellData 指定内壁。保留上面的 `states`，用下列一种标记替换 `file`。

| 输入 | 标注位置 | 适用情形 |
|---|---|---|
| `"cell_field":"WallCell"` | 每个固体单元一个整数，流体单元为 0。仅提取与流体相邻的接触面。 | 同一固体格的所有迎气面同温。 |
| `"face_field":"WallFace"` | 每个流体单元六个整数组成的向量，顺序为 `x− x+ y− y+ z− z+`。正区号只允许指向域内的实心邻格。 | 薄壁两侧温度不同、同一流体单元接触多个温区，或 VTU 中只有流体单元且缺格已明确为固体。 |

未施加温度的标记为 0。仅适用于直接读入的直角体网格，不对任意四面体的面编号作六方向解释。[转换工具](../tools/combustor_walls.py)对齐原始单元编号、求解器下标和法向，不依赖点号顺序。`source_mesh.json` 中的 `wall_labels.zones` 记录各方向面数与实际面积，在准备阶段与 `material.json` 逐区核对。

### 给封闭表面和体网格导出的内壁指定温区

使用 `mesh.cartesian` 时，可将 `internal_walls` 设置如下。封闭 VTP 的 `WallId` 是三角片上的整数数组。只给内部湿壁面赋正区号，绝热面、外平面与开口端盖填 0。

```json
"internal_walls": {
  "surface_field": "WallId",
  "states": {
    "17": {"temperature_k": 890},
    "31": {"temperature_k": 1660}
  }
}
```

体网格或 STL 没有这些标签时，在 `internal_walls` 中再加 `"surface_file":"liner.vtp"`。单独导出的文件应与源网格单位一致，覆盖所有内部湿壁三角片，含绝热片，不含外平面和端盖。仅编号、顺序和绕向可以不同。每个求解面按从流体格心到固体格心实际穿过的三角片取温区。

- 预览和正式准备都会报告原湿面积与实际离散面积。可在 `mesh.cartesian` 增加 `"max_wall_area_error":0.05`，按全部内部湿壁面积与每个定温区分别检查相对偏差的绝对值。阈值由使用者根据工况指定，省略时仍报告偏差。未施加温度的面保留在湿壁总面积中。导热功率按求解网格上的实际面积计算，不按面积比缩放。
- `source_mesh.json` 中的 `cartesian.wall_facets.wet_area_m2` 给出湿壁总面积，`wall_labels.zones` 给出每个定温区。预览或初算前请检查区域是否串接、表面面积、狭窄通道和端面通流情况。实际定温面可在完成准备后用下面的命令导出。

```bash
python3 -B tools/combustor_wall_mesh.py chamber liner.vtp
```

[面网格导出器](../tools/combustor_wall_mesh.py)输出坐标单位 m。`HF_owner` 为全局流体格号，x 方向下标最快。`HF_direction` 从 0 到 5 依次为 `x− x+ y− y+ z− z+`，法向朝向固体。`HF_wall_zone`、`HF_area_m2`、`HF_temperature_k` 为实际定温区号、面面积和规定壁温。这个文件没有逐面化学或传热结果。

此条件适用于固定直角网格的分子导热和静止无滑移壁。壁温单位为 K，位于相邻流体格与实心格的公共面。两端都用气侧组分、指定壁温和实际半格距求法向分子导热，物种无穿壁通量。固体内部温度、催化反应、辐射与液膜不在此条件内。

启用 `diagnostics_interval` 并使用上一节的 `--wall-heat`。`walls.csv` 逐区列出本步的有效面数、面积（m²）和进入气体的功率（W）。`walls.internal_zones` 给出分区读回，`walls.heat_into_gas_W` 合计内外无滑移壁，`walls.heat_into_gas_J` 只乘本步时长。压力基按组装的能量式取值，用 `internal_conductive_heat_W` 校验内壁分量。密度基按接受的 Runge–Kutta 阶段权重计入热通量，与 `transport.csv` 的六个 `solid_` 方向合计核对。分区表只用于分解已施加的热量，请勿再次加到全域收支。

## 直角网格、燃烧室壳体与内部实体

气相算例可在根对象加入 `obstacles`。例如网格有 16 × 12 × 10 个边长 1 mm 的单元，原点在 (0, 0, 0)，下列输入定义跨过 x = 8 mm 的实体块。多个盒子按并集处理，壁面静止、无滑移，默认绝热。各边界与单元面重合。

```json
{
  "obstacles": {
    "type": "no_slip",
    "boxes": [{"lo_m":[0.006,0.004,0.003],"hi_m":[0.010,0.008,0.007]}]
  }
}
```

已有标记时，将 `obstacles` 设成 `{"type":"no_slip","file":"marker.raw"}`。每个单元一个无符号字节，0 固体，1 流体，x 变化最快，然后是 y、z。无头部、无重叠和幽灵格。上限 64 MiB。NumPy 数组形状为 `(nx,ny,nz)` 时，先核对值域，再用 `mask.astype("uint8").ravel(order="F").tofile("marker.raw")`。坐标由 `mesh` 指定。所有流体格须按共享面连通，成对周期面的流固标记要一致。壁面可延伸至外侧面，开口面积只统计露出的流体面。每个入口、出口和入口子区都需要至少一个露出的流体面。将流量分给多个子区时，先用标记裁出真实开口，再按子区划分，未覆盖部分由基本入口提供。

例如圆管沿 x 轴，在 y、z 平面上用单元中心与轴线的距离定义通流区域。将壳体置 0，圆管内部置 1，进出口可占 x 向两个端面的一部分。若 x− 有同轴芯体，芯体区域也置 0。标记截面面积取各通流单元面面积之和。若几何分辨率不足，应先比较离散面积与设计值。

程序生成 `fluid.d` 并记录摘要。两端从这份标记识别壁面，压力基执行浸入边界重构，密度基按流体一侧求壁面通量。求解用的实际体积由标记的流体单元组成，曲壁在这里是阶梯近似。`FluidMask` 区分流固，`vtkGhostType` 只区分重复点。读入工具交叉核对掩膜、网格和输出，排除固区后统计。改变壁面后重新准备算例，不能直接续用旧检查点。压力基和密度基的固定网格都允许同时指定喷雾和整格静止壁。气相密度基还可[随网格加密保留标记](#让加密网格沿用燃烧室壁面)。原有三角面几何仍走表面求交。

### 压力基的整格固壁

新建的压力基算例在仅由单元标记定义的几何上使用 `wall_pressure="face_neumann"`。初始速度投影、动量压力项、速度修正和压力功均在固壁处反射流体单元中心，并令镜像压力等于流体格压力。第一个流体内面的压力插值使用同一边界。镜像距离由流体格宽确定，避免使用固体格宽。速度梯度在同一镜像中心使用无滑移条件 $u_g=2u_w-u_c$，使湍流模型及输运使用相同的壁距。两侧均为相同的固壁时，该方向压力和速度的中心梯度为零。壁面法向质量通量保持原约束。内置实体与外壁的黏性牵引仍有各自的离散。

原生 `case.json` 中 `mesh.immersed_boundary` 的几何标识 2 保留原单侧差分。新生成的仅标记几何含 `"wall_pressure":"face_neumann"`，对应 MPI 编码 3，适用于 CN/BE 静止整格壁。新旧方案有不同的检查点身份。旧档接续应继续使用原准备目录。STL 和原分区算法保持各自的处理。

可在同一开口流道上用[外壁与内置实体比较](../tests/integration/combustor_wall.py)核查。以下 `fresh-work` 由前述 `combustor_grid.py` 生成，须加 `--mass-flow`，两个工作目录应尚无输出。此处只改实体的表示，比较共同流体单元上的物理量。

```bash
python3 -B tests/integration/combustor_wall.py prepare /path/to/hundun tools/combustor_mesh.py fresh-work fluid-only
mpiexec -n 2 /path/to/hundun start fresh-work/pressure
mpiexec -n 2 /path/to/hundun start fluid-only/pressure
python3 -B tests/integration/combustor_wall.py compare fresh-work fluid-only
```

## 检查结果与接续

`material.json` 的 `visit` 段按物理量和原物种名给出 VisIt 字段。两种路线都读绝对静压 `Pressure`，单位 Pa。压力基另有相对压力和比焓，密度基另有单位体积总能量。质量分数的 `null` 仅指压力基最后一个闭合组分，按 1 减独立组分之和恢复，不截断负值。映射示例为 `CH2(S)` 对应 `CH2_S_` 或 `Y_CH2_S_`。

安装 NumPy 和 VTK Python 后，从源码目录运行 [读回工具](../tools/combustor_fields.py)。将下面的路径改为准备目录和相应的运行输出目录。省略 `--step` 时读取 `Visit/solution.visit` 的末帧。

```bash
python3 tools/combustor_fields.py pressure pressure-out --step 2
python3 tools/combustor_fields.py density density-out --step 2
```

工具逐分区剔除重复点，核对格心、覆盖、物种和输入文件摘要，再按 `ρ V` 与 `ρ Y V` 积分。输出给出瞬时库存。跨步收支还须结合进出口通量和源项。应配对原准备目录与原运行目录，已有 VTK 数据本身没有机理摘要。

### 固定位置的气相探针和时均量

在算例顶层加入以下可选项。坐标使用 m。示例点位于两块倾斜通道的公共面，换网格时请填入实际气体位置。

```json
"sampling": {
  "points_m": [[-0.0035400390625, 0.0064697265625, 0.0018310546875]],
  "first_step": 1,
  "output_interval": 3
}
```

固定共点块的压力基与密度基使用同一读数。取包含该点的气体单元的格均状态。三线性逆映射确定归属，严格内部只能有一个所有者。若点恰在共面上，取分区序号最小的湿格，同区按湿格遍历顺序取第一个。直角总能网格按正向半开区间选格，全域上端点归最后一格。分块的格号为去外圈后的区内指标，直角网格的格号为全局指标，均从零开始。表中另给实际格心。仅支持单一气相温度的总能状态，包括已接入的热力学矩反演。旧焓求解器、分片接触、映射通道与局部裁切孔板暂不接受该项。

CPU AMR 在步末重划成功后按物理坐标选取最细有效气体格。布局变化时重查格号、层级和进程，不沿用存档中的分配。在线和离线探针都包含全域上端点。重划前后的样本代表不同大小的格均值。统计时点位固定，读者可用 `level` 及实际格心判断分辨率变化的影响。

`first_step`、`output_interval` 均为正整数，缺省为 1。从指定的绝对步号起，每个**接受步**按末态计一次。以该步实际时长 Δt 加权，Favre 统计以 ρΔt 加权。整除输出间隔的绝对步和本次运行结束时写表。输出间隔只影响写表频率，独立于 VisIt 帧。

* `probes.csv` 给出时刻、零起点号、位置、分区、层、格号、格心、实际步长、密度、三分量速度、静压、温度、总能密度和全部物种质量分数。热力学矩只从状态反演中扣去，输出总能仍含该部分。
* `probe_stats.csv` 给出累计样本数、时间、密度时间积分及同一组量的时间均值、总体方差、Favre 均值和 Favre 总体方差。方差单位为原量单位的平方。
* `Restart/sN/probes.dat` 与该步状态一起保存未归一化二阶中心矩及首样本参考值。以各量相对参考值的增量更新中心矩，避免大背景上的微小波动被均值舍入淹没。可读早期只保存绝对均值的探针档。续算沿用原采样配置，输出新目录只列这次推进的时刻，累计量接续检查点。未选择探针时保持原生档格式。

用 [探针检查脚本](../tests/integration/combustor_probes.py) 的 `configure INPUT` 为双分区倾斜喷雾通道输入副本设置三处探针。运行至 235 ns，并从第 2 步用 `--until 2.35e-7` 接续到同一时刻。再执行 `check CASE RUN RESUMED`，以每步格场独立核对两种时间权重和恢复。

### 运行结果对应哪套燃料和网格

新版 `prepare` 在准备目录写 `case_inputs.json`。`start` 和 `resume` 核对机理、材料、网格、求解配置、初态及选用的液体文件，结果目录保留同一份记录。更换物理输入时另建目录。运行路径、输出周期和终止时刻可以调整。续算使用 `--from` 指向**原运行目录**，程序先比对两份记录，再交给各求解器检查物理时层和存档。不要在准备目录直接编辑生成的物理文件。

读回工具的 `input_check` 和原网格导出的 `HF_input_check` 显示本次准备目录与读取的结果目录是否匹配。`matched` 表示记录相同，并已核对准备目录下的物理文件。没有记录的旧输出仍可读，标为 `unrecorded`。旧检查点可以按原有规则恢复，启动时会提示 `previous=unrecorded`。此后新写出的记录只标识恢复段采用的输入，不能证明旧段的燃料配比或来源。直接 `run --config` 的原有用法不生成此记录。

`amr_view` 逐帧核对绘图档的算例、物性、时刻和层数。准备目录和每个原运行目录的物理输入记录全部相符时，投影目录才保留此记录。任一段缺少记录或用 `--allow-unstamped` 读入无标识的旧帧时，整组投影保留 `unrecorded`。只有展示或统计可用此投影，续算仍读取原生档。

### 在原网格单元上查看结果

用 `combustor_mesh.py` 创建的算例保留 `source_mesh.json`，可用[导出工具](../tools/combustor_export.py)把单层直角网格的一个气相时刻写回。下面的 `volume.vtu` 须与准备时读取的文件内容相同。可以重命名文件。按物种原名选择输出，省略 `--species` 时只写流场，`--all-species` 可写全组分。文件较大时优先选择需要的物种。

```bash
python3 -B tools/combustor_export.py pressure pressure-out volume.vtu --step 2 \
    --output p2.vtu --species CH4 H2 O2 H2O N2
python3 -B tools/combustor_export.py density density-out volume.vtu --step 2 \
    --output d2.vtu --species CH4 H2 O2 H2O N2
```

工具按准备时的轴坐标和原单元编号写出。输入的节点、单元连接、端口和热区标签原样保留，长度仍按原网格单位。输出使用同类型 VTK XML 文件（`.vti`、`.vtr`、`.vts` 或 `.vtu`），目标须为新文件。检查[原网格字段与分区记录](../tests/integration/combustor_export_check.py)可复用前面的乱序六面体例。气相字段存入 Cell Data。

| 字段 | 含义 |
| --- | --- |
| `HF_fluid` | 1 为流体，0 为固体。固体气相量写为 NaN，输入省略的实体单元不会补入。 |
| `HF_pressure_pa`、`HF_velocity_m_s` | 绝对静压（Pa）、三分量速度（m/s） |
| `HF_temperature_k`、`HF_density_kg_m3`、`HF_Y_物种名` | 温度（K）、密度（kg/m³）、气相质量分数 |
| `HF_gauge_pa`、`HF_enthalpy_j_kg` | 压力基另存相对压力（Pa）和比焓（J/kg） |
| `HF_total_energy_j_m3` | 密度基另存总能量密度（J/m³） |

Field Data 记录步号、物理时间、求解器、气相名称、长度单位与匹配的网格、材料和机理指纹。使用分区文件中的原值和闭合组分关系，不进行物种裁剪或空间插值。导出结果只用于分析。续算需要原生检查点。

接续时保留准备目录、原分区和原运行目录。给 `--from` 传入包含 `Restart` 的**运行目录**。`--steps` 为增加的步数，也可改用 `--until` 指定绝对终止时间，两者只选一项。`--output` 指定新的运行目录。以下命令中的路径相对于当前工作目录。

```bash
mpiexec -n 2 hundun resume pressure --from pressure-out --output pressure-next --steps 1
mpiexec -n 2 hundun resume density --from density-out --output density-next --steps 1
```

固定直角焓方程压力基使用 `Restart/current` 记录的有效代次。共点曲线分区两种算法、固定网格密度基和 AMR 默认选择编号最大的 `Restart/sN` 并核对提交清单。对这类编号存档，可在 `resume` 增加 `--from-step N` 直接选择原运行目录的 `Restart/sN`，`--steps` 仍表示新增步数。原生读档器继续检查清单、算例身份和分区数据。存档间隔大于 1 时，最后可续算步可能早于运行终点。程序在日志中打印检查点路径，找不到存档或原生读档失败会返回错误。恢复时保留步长上限、输出和存档间隔，忽略旧初态和旧计算终止条件。

需要直接指定原生路径或传入底层参数时，仍可在准备目录中另写 `resume.json`。底层 `run` 允许覆盖求解参数，不签发准备目录的输入记录。跨运行目录验账时请用 `start` 和 `resume`。例如从压力基已有的最近存档再走一步，使用独立输出目录。

```json
{"mode":"restart","restart":"../pressure-out/Restart","output":"../pressure-next",
 "steps":1,"max_dt":1e-7,"restart_interval":1,"output_interval":1}
```

```bash
mpiexec -n 2 hundun run pressure --config pressure/resume.json
```

密度基在 `density/resume.json` 中指定实际步号，如 `../density-out/Restart/s1`，并将输出改为 `../density-next`。接续文件不再给 `initial_state`。切换求解方法和机理时需另建算例，各自原生存档不可直接互换。

### 用已有气相场开始新的计算

若只需延长模拟时间，使用上节的 `resume` 保留原物理时刻与数值历史。若要从已建立的三维混合场开启反应，或把固定网格的气相状态交给另一种离散，可从已接受的瞬时帧建立全新的初场。

1. 在原目录外导出一帧。这里使用第 2 步。需要 NumPy 和 VTK。

```bash
python3 tools/combustor_seed.py cold cold-out --step 2 --output field
```

2. 新 JSON 继续使用同一物理网格、流固标记、气相机理、相和闭合物种。保留 `initial` 为固区背景值和压力基的参考。移除 `initial_zones` 或 `initial_regions`，在根对象加入下列字段。文件路径相对于 JSON。按需设置 `solver` 和新的 `run.output`。

```json
"initial_field": {"file": "field/field.json"},
"chemistry": {"model": "finite_rate"}
```

3. 对外部 VTK 网格，使用 `combustor_mesh.py` 按原区号和新 JSON 准备 `hot`。若输入中直接给出直角坐标网格，则用 `hundun prepare hot.json --output hot`。假定输出为 `../hot-out` 且每步写出。

```bash
python3 tools/combustor_mesh.py hot.json --hundun /path/to/hundun --output hot
mpiexec -n 2 hundun start hot --steps 1
python3 tools/combustor_fields.py hot hot-out --step 1 --exchange-run hot-out --ports-run hot-out --balance-from 0
mpiexec -n 2 hundun resume hot --from hot-out --output hot-next --steps 1
```

交接场以 x 下标最快，按小端双精度逐格保存绝对压力、温度、三分量速度、密度、总能密度与独立质量分数。导出时只计所有权单元，空白固区无库存。源自压力基时按 `ρE=ρ(h+|u|²/2)−p` 求总能密度，包含生成焓。建例检查坐标、掩膜、物种顺序和摘要，按分区读入 `initial.gas`，从同一机理分别构造焓与表压或守恒量。逐格核对密度和总能。显式导入时保留可压缩流场的速度散度，重建边界和面通量，不对原场额外施加冷启动的零散度投影。启动记录 `INITIAL_GAS` 给出实际流体库存。可用[两段核对脚本](../tests/integration/combustor_seed_check.py)检查原场、首步和原生接续。

新分支从 `t=0` 推进，源步号和时刻见 `material.json` 的 `initial_field`。`--balance-from 0` 从已准备的初场重新积分库存。此功能只接收带输入记录的单温、固定网格、直接输出的气相场，不插值、不重映射机理，不转入液滴、随机场、AMR 投影、历史通量、亚格子模型历史或统计量。换网格、换机理时请独立设置新初场。

### 按入口和出口核对质量流量

指定外框窗口或内部孔口后，每次输出流场同时写出 `ports.csv`。可选用 `run.diagnostics_interval` 指定另一个诊断周期，例如设为 1 记录每个接受步。没有此类入口时，需设置此参数才能写出该表。接续时若另写 `run.json`，相同的诊断设置也要保留。表中气相质量流量单位为 kg/s，面积为 m²。`patch=0` 表示该面的剩余区域，正编号对应 `material.json` 的 `inlet_patches`。按面元先区分正反方向再汇总。`in_kg_s` 和 `out_kg_s` 都取正值，`net_in_kg_s` 以流入为正。记录外边界，排除周期面和内部固体表面。

`committed` 是压力基已接受的校正面通量。`rk_mean` 是密度基被接受的 Runge–Kutta 阶段按时间权重组合的平均通量。被拒的尝试和被细网格覆盖的粗面均不计入。汇总一个输出间隔的收支时应逐步采样，按所用时间离散积分，并计入区间内的相间交换等质量源。用入口配比乘质量流量只估算对流携带量。反应物收支还须计入扩散、出口组分、相间交换和化学源项。

```bash
python3 -B tools/combustor_fields.py pressure pressure-out --ports-run pressure-out
python3 -B tools/combustor_fields.py density density-out --ports-run density-out
```

使用 AMReX 时，第二个位置参数给出投影结果目录，`--ports-run` 始终给原生输出目录。读入器核对时间、端口编号、面积和进出量，不能用相同网格上的另一工况替代配套结果。

### 按物理区域核对实际输运

通用工程算例输出 `ports.csv` 时，支持组分账的 CPU 路径还会输出 `port_exchange.csv`。用同一个步号、时刻、时长、采样方式、外表面和窗口编号连接两张表。每个通流面只属于一个窗口或背景面。壁面即使没有质量穿过，也可能有压力、剪切或热通量。单个物理区拆为多个窗口时，可用 [区域导出](../tools/combustor_faces.py) 的 JSON 键 `regions`（VTP 的 `HF_regions`）或 [场读回](../tools/combustor_fields.py) 的 `ports.inlet_zones` 汇总。旧档只有质量表时仍可读。区域积分保存在元数据中，不向每个网格面重复写入整区数值。

| 列 | 正方向与单位 |
|---|---|
| `mass_kg_s` | 向流体域输入为正，与 `net_in_kg_s` 对读 |
| `Y_<物种>_kg_s` | 含对流与扩散的组分质量流率，kg/s。按物种名配对，代数组分由组分输运使用的载体流率减去其余物种之和得到 |
| `species_mass_kg_s` | 压力基物理随机场输运实际使用的载体质量流率，向内为正。共用载体通量的路径省略此列，以 `mass_kg_s` 为准 |
| `x_N, y_N, z_N` | 输入流体的动量流率在全局坐标下的分量，含压力及黏性牵引，N |
| `energy_W` | 输入流体的总能率，含压力功、导热、组分扩散焓和黏性力功，W |

压力基 `committed` 使用末次压力校正后的质量通量。组分跟踪实际的输运与校正，随机场按物理场等权平均。若输运后没有执行压力通量回传，组分使用步首流率，可能与本步最终压力通量不同。此时以 `species_mass_kg_s` 核对物种之和，以 `mass_kg_s` 核对载体连续性，两者之差不归给任一物种。早期缺少此列的压力基随机场记录无法从表中恢复这项差别，可对照 `diagnostics.jsonl` 中的 `transport_outflow` 与 `pressure_outflow`。两项以流出为正。表面力取绝对压力在物理外法向上的积分，非均匀网格中它可能与逐点梯度离散的求和不同。显式密度基 `rk_mean` 只累计接受的阶段通量，按 Runge–Kutta 权重平均。单温声学半隐式 `pressure_step` 在滑移壁面使用接受的压力冲量除以步长。

这些表仅覆盖外表面。密度基 `surface.csv` 的 `solid` 行另记内壁受力，即使绝热也可能有法向力。内壁热流另见 `walls.csv`，与 `surface.csv` 内的热流不能重复计入。密度基 `balance.csv` 的 `inward` 为跨重启累计值，逐步对读需先减去前一步累计值，并将气液源、化学及其他体积源分列。两张端口表的每行只对应一个接受步，间隔输出时不能用相邻输出的时间差代替 `dt_s`。原分区续算的跟踪文件沿用自己的字段和时层。

### 按接受步核查组分和元素

新算例可以从建例状态开始核对。使用 `--step 1 --exchange-run OUT --balance-from 0` 从第 1 步检查，普通初场按背景和各区有效流体体积、密度及流股组成积分，预置气相场逐格读取 `initial.gas`。喷雾新算例的喷口从空库存开始释放，指定 `--spray-run OUT` 时也核对这段的相间动量和能量。从既有检查点恢复时，选取实际起始步和对应的前段目录。

两个求解器在流场输出步或诊断步写 `species_step.csv`。每个物种每步一行，含闭合物种。先用 `--exchange-run` 读目标步，一次完整推进的时间宽度是该行的 `dt_s`。要比较两帧库存，请将 `run.diagnostics_interval` 设为 1，并指定已保存的较早帧。如下命令核对从第 1 步末到第 2 步末的变化。AMR 的第二个位置参数仍用 `amr_view` 的投影目录，`--exchange-run` 与 `--spray-run` 指向原生输出。

```bash
python3 -B tools/combustor_fields.py pressure pressure-out --step 2 --exchange-run pressure-out --balance-from 1
python3 -B tools/combustor_fields.py density density-out --step 2 --exchange-run density-out --balance-from 1
```

从第 1 步的检查点恢复到独立目录时，`--balance-run` 给出第一段的输出目录。下面的例子要求 `first` 保存第 1 步，`continued` 保存第 2 步及其接受增量。

```bash
python3 -B tools/combustor_fields.py chamber continued --step 2 \
    --balance-from 1 --balance-run first --exchange-run continued --ports-run continued
```

两段均须带有与准备目录一致的 `case_inputs.json`。选择同一次计算的续算链，核查恢复时打印的检查点。输入相同和时间连续不能单独证明两次运行的历史相同。起始帧的库存取自早期目录，随后每一步增量都应在 `--exchange-run` 中，不能缺步。若两段均为带喷雾的固定网格输出，再加 `--spray-run continued`，旧段液滴也将从 `first` 读入。使用 `--balance-from 0` 读预置气相初场时省略 `--balance-run`。

| 量 | 意义，单位均为 kg |
| --- | --- |
| `net_transport_kg` | 气相离散输运净流入，包含边界扩散和实际采用的通量修正。 |
| `phase_kg` | 本步从液滴沉积到气相的物种质量。单独注入的液滴尚未进入气相。 |
| `reaction_kg` | 气相化学净生成。负值表示净消耗。 |
| `inventory_change_kg` | 末帧减起始帧的气相库存，只在给出较早帧时计算。 |
| `defect_kg` | 库存变化减去前三项之和。保留原值。 |

压力基 `cn_be` 用最终校正后载体密度加权的实际物种源和输运通量。密度基 `strang_cv` 汇总两次定容反应半步及实际接受的 RK 输运，AMR 只计有效网格。闭合物种按总质量约束补足。旧的 `diagnostics.jsonl` 内压力基组分源用 kg/s，密度基 `balance.csv` 记录从统计起点累计的变化。两者都保留原有含义。

[收支工具](../tools/combustor_balance.py)核对相名、机理摘要、物种、时间范围和记录完整性。它从 `material.json` 读取以 `species` 为序的元素质量分数矩阵，汇总气相元素库存及各项变化。`inlet_combustibles` 只累计入口中明确声明的可燃组分，同一物种只算一次。`vapor` 单列蒸气沉积和净化学消耗，当其也在气相燃料中时不要重复累加。无反应或无该组分时不要用接近零的净消耗作相对误差分母。

`reaction_heat_at_reference_j` 用各物种在同一参考温度下的纯物质比焓乘以相应的化学净生成量，求和后取反。取 300 K 或机理有效温区内离它最近的温度。该量适合在同一机理和参考温度下核对化学转化。实际温度下的瞬时释热率、反应中温度变化和相间携能需要各自计算。跨步汇总要求每个接受步的表都存在，不能将稀疏输出或不同运行目录直接拼接。已有旧清单缺少机理元素表时，原有读场方式仍然可用。

## 数值方法和适用范围

| 项目 | `pressure` | `density` |
| --- | --- | --- |
| 原生输入 | `case.json` 和 `thermophysics.d` | `supersonic.json` |
| 更新方法 | CN/BE，压力修正与焓方程 | 默认全速域 MUSCL，固定网格气相可选 TENO。SSP-RK3，守恒总能 |
| 入口 | 速度或质量流量、静温与组成，压力系统求静压 | 特征外状态，或质量流量、静温与组成加内侧出射特征 |
| 化学 | 平均组分有限速率，按区间积分 | 定容积分与输运分裂 |
| 组分扩散 | 定施密特数或混合物平均扩散 | 定施密特数或混合物平均扩散 |
| 接续 | 使用该目录的原生 `Restart` | 指定同算例的 `Restart/s步号` |

## 选择组分扩散和物性

两端的 `mixture` 均查询同一理想气体相的混合黏度与导热系数。压力基在当前物性更新时层按温度和组分调用反应后端，单进程顺序复用。稀薄理想气体的这两项系数与压力无关，查询使用 101325 Pa。实际气体状态方程和反应器仍使用自己的压力。分子黏度和导热系数的来源与组分扩散模型分别列在 `material.json` 的 `transport` 和 `species_diffusion` 中。

第一例中的 `transport` 段采用定施密特数。`constant_schmidt` 设所有组分共用分子施密特数 `molecular_schmidt` 和湍流施密特数 `turbulent_schmidt`。气相质量分数梯度乘以 `−(μ/Sc + μₜ/Scₜ)` 得到扩散通量。关闭涡黏性时第二项为零。求解器保留自己的面离散、传热和边界算法，两端均计入组分扩散携带的焓。这个近似会改变氢气等轻组分的差异扩散，比较模型时应明确记录。液滴气膜仍用蒸气的扩散系数。

根据混合物各物种的扩散系数计算差异扩散时，将算例的 `transport` 整段改成下面的 JSON。两端使用同样的写法，删除旧的 `molecular_schmidt`。

```json
{
  "model": "mixture",
  "species_diffusion": "mixture_averaged",
  "turbulent_schmidt": 0.9
}
```

`mixture_averaged` 按实际面温度、热力学压力和组分查询气相机理。分子通量包括摩尔分数梯度与压力梯度项，湍流项仍用质量分数梯度。把原始通量之和按物种质量分数扣回，使合计为零。两端使用同一套物种顺序映射和面通量公式。各自的能量方程都计入这份通量携带的焓。此处没有加入热扩散或完整的多组分耦合扩散矩阵。

新选项的定流量入口、压力出口以及固壁均不另加气相组分扩散，压力基原定施密特数入口仍执行原有的边界材料规则。比较两种选项时需要同时考虑该项差别。压力基目前适用于由机理供给热物性的 CN/BE 平均组分路径，采用正系数近似矩阵求解，终审核对实际面通量。原生 `case.json` 的施密特数此时只供迭代使用。运行日志 `mixture_diffusion` 给出修正前后通量和绝对值的全域峰值，单位 kg/(m²·s)。查看算例目录中的 `material.json` 核实实际选择。旧 PDF 与原档的扩散语义保持不变。

保留旧输入时，`pressure` 段内的 `molecular_schmidt` 仅供压力基使用。旧密度基机理算例默认采用 `mixture_averaged`，按各物种扩散系数、摩尔分数梯度和压力梯度求通量并修正质量。沿用原有写法时，密度基物理输入可省略 `transport` 并沿用旧的 `pressure` 段，或两个都省略。若直接写原生 `supersonic.json`，`"transport":{"model":"mixture","schmidt":0.71}` 显式选择定施密特数，去掉 `schmidt` 恢复混合平均扩散。切换扩散模型后从相同物理初态重新准备算例。

旧 `pressure` 段可显式使用 `wilke_reference` 供接口核对。其纯物种黏度和导热系数取 300 K，超出机理区间时取最近端点，不能用于对温度依赖敏感的比较。两路线共用气相定义，允许离散、热力学约束与扩散响应不同。切换方法需从共同物理初态另建算例。压力基入口至少需要一个压力出口。此处不改变既有分区输入、原生启动、喷雾和 AMR 的使用方法。

## 选择亚格子模型

在物理输入的根对象加上下面的字段。省略 `turbulence` 时，`prepare` 在两端均关闭亚格子涡黏性。已有原生输入保留各自默认值。

```json
"turbulence": {"model": "smagorinsky", "coefficient": 0.15, "turbulent_prandtl": 0.85}
```

| `model` | 采用的系数 | 滤波尺度 |
| --- | --- | --- |
| `none` | 无 | 关闭 |
| `vreman` | 0.07 | 三个方向各自的物理网格宽度 |
| `wale` | 0.325 | 单元体积的立方根 |
| `smagorinsky` | 0.17，可用 `coefficient` 给出非负值 | 单元体积的立方根 |

上表覆盖 CPU 直角网格、无壁面函数的选项。共用[模型登记和运动黏度计算](../src/turb_model_detail.hpp)。两种数值格式各自计算梯度、处理壁面，按本阶段密度将运动黏度转换为动力黏度，再更新动量、焓或总能与组分输运。原生压力基的 `vreman_wall_function` 只在原支持的路径启用。

物理输入使用 `transport` 或旧 `pressure` 两种写法之一，两者不能同时出现。两个求解器均使用选定段内的 `turbulent_schmidt`。独立密度基输入可以直接在 `turbulence` 中给出同名参数，默认值为 0.7。若两处都给出，要求两值一致。

对新建的解析壁面 LES 机理算例，`turbulence.turbulent_prandtl` 可设为正数，默认 0.9。与 `turbulent_schmidt` 分别控制显热和组分扩散。模型为 `none` 时不填这两个涡扩散参数，组分输运段仍按其字段要求填写。两套求解器共用 λₜ = cp μₜ / Prₜ，单位 W/(m·K)。压力基在接受状态求分子导热系数，在迭代中按当前比热和涡黏度更新总导热系数。密度基在相应面使用阶段状态，解析壁面不增加涡导热。组分扩散携带的焓另由组分通量求和。

新生成的压力基 `case.json` 显式记录这个值。用旧原生输入继续计算时，缺少该字段的机理气相仍按原传热方程恢复。希望使用新的涡导热项时，需要从原物理输入重新建例，不要在原检查点上补字段。压力基 `gas_heat` 记录输运收支阶段的附加导热系数最大值和闭合误差。该行早于提交，读结果时要核对对应的接受步。检查 `material.json` 内的 `turbulence` 和原生运行结果。压力基 VisIt 的 `nu_sgs` 单位为 m²/s，密度基 `kinetic.csv` 提供每步 `max_mu_t_Pa_s` 和 `sgs_loss_J`。两者的量纲和采样时层不同。

## 单组分液体和喷射器

把 `spray` 加入根对象即可使用按质量流量注入的液滴包。若两端需要相同的液滴轨迹处理，在 `spray` 中写 `"grid":"fixed"`，删除 `block_cells` 和 `max_cfl`。不设 `amr` 的压力基以及带整格壁面的密度基仍采用固定网格。若同时设置根对象 `amr`、`pressure.time_integrator="gkc"` 和 `spray.grid="amr"`，压力基和密度基在均匀直角网格上使用同一个分层喷雾实现。原有不带标记且未指定 `grid` 的密度基喷雾和显式 `"grid":"amr"` 保留分层算法，要求 `HUNDUN_ENABLE_AMREX=ON`，没有 `amr` 设置时生成单层均匀网格。两个路径都使用同一个质量计数器算法、随机地址和机理焓基准。新输入的 `evaporation` 默认取 `abramzon_sirignano`，两端共用气膜物性、受热和蒸发、自适应液滴步进。默认不启用破碎。分层点喷嘴可选 `"breakup":"tab"`，需同时采用 `abramzon_sirignano` 蒸发模型。原有密度基的初始液滴和圆盘喷射器、压力基的其他喷雾选项继续由各自原生输入控制。

### 固定网格的环形喷嘴

在同一个 `spray.injectors` 条目中保留 `origin_m`、`axis`、`cone_half_angle_rad`、供量和液滴参数，增加 `ring`，并在 `spray` 中指定 `"grid":"fixed"`。例如给朝 z 正向的喷嘴加上这个字段。

```json
{
  "ring": {"radius_m": 0.0032, "reference": [1, 0, 0], "count": 37}
}
```

`origin_m` 是环心。把 `reference` 投到与喷嘴轴垂直的平面作为第一点的径向，按右手方向均布，点号由 1 开始。半锥角用弧度。每一喷点的初速在轴向与该点的向外径向上分别为 $U\cos\theta$ 和 $U\sin\theta$。零半角仍保留圆环。省略 `ring` 时沿用原点源或实心锥。

已有喷点表时，用下面的结构替代均布设置。示例环心为 (0.0065, 0.004, 0.0045) m，轴向为 (0, 0, 1)。将实测点逐一列出。`position_tolerance_m` 只用于判定偏离圆环平面和半径的距离，原坐标保留。点号必须唯一，按点号排序后有放回等概率抽取。

```json
{
  "ring": {
    "radius_m": 0.0032,
    "position_tolerance_m": 1e-9,
    "sites": [
      {"id": 2, "position_m": [0.0065, 0.0072, 0.0045]},
      {"id": 1, "position_m": [0.0097, 0.004, 0.0045]}
    ]
  }
}
```

每个喷嘴只填写一次总质量流率。环心可位于固体内，实际喷点必须在计算域内且能按气相掩码定位。最小点号对应的单元保存余量和下一包序号，只有该分区在 `feeds步号_分区.csv` 中记录该喷嘴。其余分区的液滴在各自的 `drops步号_分区.csv`。核对 `material.json` 的 `spray.rings`、累计喷入质量加余量和所有分区的液滴总数。改变点云、轴或半角应重新准备算例。

[双端用例](../tests/integration/combustor_ring.py)使用同一机理、两个分区和环心处的实体。最长两步累计 51 个包，`maximum_local_parcels` 为 128，`maximum_local_segments` 为 8192。相间记录还随液滴子步和沉积支撑点数增长，不能按粒子包数估计。续算使用相同进程布局。当前环形设置限固定网格，未接入 AMReX 分层发射。该示例使用固定粒径和固定代表质量。

### 气相燃料与蒸发组分不同时

只在 `streams` 中声明各气体流股的真实组成与 `combustibles`，液体蒸发后的气相物种另填在 `spray.liquid.vapor`。例如双流股入口给 `CH4`、`H2` 和空气，液滴用 `CH3OH`。机理中需同时有这三个物种。不要为液滴另加气体入口。按 `split_inlets` 给定的当量比和总流量只用于分配气相流股。计算两相总当量比还需计入液体流量和耗氧量。

- 开启反应后，共用输入根据实际流股以及蒸气的 C/H/O 需氧量建立 `material.json` 中的 `reaction_fuels`。若蒸气已作为入口燃料出现，只登记一次。压力基原生反应表中单独登记的蒸气没有 `face` 或 `patch`，不会产生额外的气态供量。两种求解器都只由实际气液交换量给气相加蒸气。
- 在 `combustor_fields.py` 的 `exchange` 中，`inlet_combustibles` 统计入口声明的可燃物种，`reaction_fuels` 统计含可燃蒸气的物种并集。按物种净反应增量取负求和，未燃即离域的部分不计作反应。`vapor.transfer_kg` 是相间转移量，`vapor.net_consumption_kg` 是蒸气物种净化学消耗。该蒸气也可能由其他反应生成，物种净消耗不能区分每个分子的来源。旧输入缺少相应元数据时保留已有的分项。
- 现有两流股 Bilger 参考仍按指定的气相燃料与氧化剂定义。不同组成的液滴蒸发后，这个标量无法单独还原三股物料的混合比例。

以下是用于核对数据流的参数，不能作为液体标定值。使用 `gri30.yaml` 中的 `gri30` 相及 `N2` 闭合。网格从原点开始，三向长度分别为 0.008、0.004、0.004 m，格数分别为 8、4、4。流道初态和入口用 1400 K 空气，速度为 (10, 0, 0) m/s，回流用 750 K 空气。横向周期，绝对压力为 101325 Pa。喷入组分从气相机理中按名称查找，不要求它同时出现在气相入口。

```json
{
  "liquid": {
    "vapor": "CH3OH", "density_kg_m3": 780, "heat_capacity_j_kg_k": 2500,
    "tension_n_m": 0.021, "viscosity_pa_s": 0.00053, "reference_k": 320,
    "latent_j_kg": 1100000, "saturation_pa": 40000, "temperature_range_k": [300, 450]
  },
  "evaporation": "abramzon_sirignano", "seed": 42, "block_cells": 4,
  "maximum_local_parcels": 128, "maximum_local_segments": 2048,
  "injectors": [
    {
      "id": 7, "origin_m": [0.0025, 0.0015, 0.0015], "axis": [1, 0, 0],
      "cone_half_angle_rad": 0.08, "speed_m_per_s": 19,
      "mass_flow_rate_kg_per_s": 8e-6, "represented_mass_per_parcel_kg": 5e-13,
      "droplet_diameter_m": 8e-6, "temperature_k": 320
    }
  ]
}
```

生成的 `liquid.asset` 保存材料关系、机理标识和原物种序。上例的液体密度、比热、表面张力和黏度为常数。液相参考比焓取该温度下机理蒸气的比焓减去 `latent_j_kg`。已知相同基准的液相比焓时可改填 `liquid_enthalpy_j_kg`，只给一项。程序从参考点积分液相比热得到 hₗ(T)，以 hᵥ(T) − hₗ(T) 和 cₚ,ᵥ − cₚ,ₗ 计算相变焓和导数。数值型 `saturation_pa` 为参考点饱和压，随温度变化按参考潜热为常数的 Clausius 近似计算。

两套求解器的固定网格还可逐项选用下表的关系。AMR 喷雾仍要求上例的数值型物性。

| 液体字段 | 输入形式 | 温度关系 |
| --- | --- | --- |
| `density_kg_m3`、`heat_capacity_j_kg_k`、`tension_n_m`、`viscosity_pa_s` | `{"cubic":[a,b,c,d]}` | a + bθ + cθ² + dθ³，θ = T − reference_k |
| `density_kg_m3`、`heat_capacity_j_kg_k` | 依次为 `"kerosene_density_v1"`、`"kerosene_cp_v1"` | 内置替代煤油密度或比热 |
| `tension_n_m` | `{"critical_power":[a,Tc,n]}` | a(Tc − T)ⁿ，T < Tc |
| `viscosity_pa_s` | `{"density_exponential":{"switch_k":Ts,"below":[a,b],"above":[c,d]}}` | T < Ts 时取 a ρₗ^(1/3) exp(b ρₗ/T)，否则用 c、d |
| `saturation_pa` | `{"antoine":[a,b,c,P]}` 或 `"kerosene_v1"` | P × 10^(a − b/(T + c)) 或内置两段饱和压 |

T、ρₗ、P 分别以 K、kg/m³、Pa 计。系数按相应单位填写。材料温区须在气相热表内。还需逐点满足气膜蒸发条件，蒸气分压不超过表面饱和压，表面饱和压低于当地总压。沸腾与凝结另需模型。改变物性或基准后重新准备算例，原检查点仅供相同材料接续。

固定直角焓方程压力基沿轨迹插值，按焓交换。两套 AMR 算法从出发格的最细有效层取样，在液滴飞行期间保持载气状态，在步末处理周期穿越、壁面反弹和流出，按液滴库存差更新气相总能。气相采样、边界事件及离散时层会影响后续演化。两套 AMR 算法还可显式选择 `single_component`，按原单元远场的传递数和直径平方关系推进。原生输入未指定新模型时保持原算法与检查点身份。

每个喷射器具有唯一的 `id`，未满一包的质量和下一包序号随检查点恢复。示例在两个 10⁻⁷ s 的接受步中应累计喷入 1 包和 3 包，待喷余额依次为 3×10⁻¹³ kg 和 1×10⁻¹³ kg。液滴包数不等于物理液滴数。最大本地包数按分区设置。两端的气膜模型都读取 `minimum_substep_s`、`maximum_substep_s` 和 `relative_tolerance`。固定网格另读 `maximum_local_segments`，AMR 另读 `block_cells` 和 `max_cfl`（至多 0.5）。

采用分层点喷嘴时，每一交换段对输运后的气相送入一次液滴库存差。各随机场共享此增量，保留相对均值的广延偏差。接受后再按新层级迁移。用于验证此路径的 `tests/integration/combustor_adapt.py --solver pressure --pdf --spray` 使用水滴与氢气反应流，覆盖自动重划和原生恢复。环形多喷点、按粒数分布和温变液体物性尚未接入此组合。

四场可加 `--thermal --tab` 检查热力学矩和破碎。启用热力学矩时，确定性输运之后先对样本作一次有界投影。液滴从扣除 `C` 的载气热状态取样。同一叶格内所有液滴共享交换段的初态。四场接受相同的质量、动量、能量和蒸气增量，由新守恒量计算速度和动能。按单位体积保留四场仍未表示的 `B`，以各场新压力的平均值重建 `C`，不向总能另加热源。`--trace-stages` 的 `spray_moment` 逐分区报告受影响格数、交换次数、`C` 最大变化和 `B` 回读差。其量纲为 J/m³。该处理没有模拟每个随机场各自不同的液滴受热历程。

对分层原生输出，`combustor_fields.py` 同时给出 `--spray-run`、`--exchange-run` 和 `--balance-from` 即可按两个存档时刻核对喷嘴、蒸发、壁面和逸出。分层 `spray.csv` 通道是累计值，按两个时刻之差计入。壁冲量按液相向外传递为正。

分层点喷嘴启用 TAB 后，载气取出发格的本步状态。程序定位破碎时刻，并用余下时间推进两支子滴。各子滴继承母滴已飞行的时间，获得独立 ID，重新开始形变。落点、周期穿越、出域和壁面反射仍在步末处理。飞行受液滴 CFL、`maximum_local_segments` 与 `maximum_local_parcels` 约束。这一离散不能解析同一气相步内多个网格中的变动载气。

`energy_j` 在液相焓与动能之外，还计入 TAB 的表面和变形储能。气相取得原始液滴与全部末态子滴的能量差，破碎时的转换只在液相内部核对。开启 `--trace-stages` 在输出步查看 `AMR breakup`，其中 `surface_J` 为表面能增量，`kinetic_J` 为动能增量，`deformation_J` 为消耗的变形能。`combustor_fields.py` 根据液滴质量、直径、重数、形变及变化率独立计算步末储能。可在上面的重划检查中用 `--pdf --tab` 代替 `--pdf --spray`。

压力基和密度基的 AMReX 原始场均为 `plt步号`。运行以下命令生成独立 VisIt 目录，再用同一个气相读取脚本。投影仅供分析，续算必须用原生 `Restart`。

```bash
mpiexec -n 2 amr_view density density-view density-out/plt1 density-out/plt2
python3 -B tools/combustor_fields.py density density-view
```

使用小网格复现上述数据路径时，给出本机可执行程序和气相机理路径。以下命令在仓库根目录执行，`spray-work` 目录必须尚不存在。

```bash
python3 -B tests/integration/combustor_spray.py prepare spray-work build/hundun /path/to/gri30.yaml
for method in pressure density
do
  mpiexec -n 2 build/hundun start spray-work/$method
done
python3 -B tests/integration/combustor_spray.py inspect spray-work
```

### 液滴与喷射质量

带喷雾的算例按可视化周期写出 `drops步号_分区.csv` 和 `feeds步号_分区.csv`。分区没有液滴时仍写表头。按 `id_high`、`id_low` 两列无符号整数跟踪同一液滴包。单滴质量 `mass_kg` 乘 `multiplicity` 为包质量，`enthalpy_j_kg` 是液相比焓。`generation` 为破碎代数，没有记录该谱系的模型给出 −1。`feeds` 以喷射器为单位，累计喷入量为各包的代表质量之和，余量表示尚未释放的质量。并行汇总时每个喷射器只出现一次。

```bash
python3 -B tools/combustor_fields.py pressure pressure-out --spray-run pressure-out
python3 -B tools/combustor_fields.py density density-view --spray-run density-out
```

带实体壁的复现方式如下。两端使用同一份外部甲醇气相机理文件和喷射输入。在固壁前检查喷雾反弹、蒸气源、气相反应和分区表。这里的物性常数用于检查接口，工程输入应改用实际燃料数据。

```bash
python3 -B tests/integration/combustor_spray.py prepare baffle build/hundun /path/to/gri30.yaml --wall
for method in pressure density; do
  mpiexec -n 2 build/hundun start baffle/$method
  python3 -B tools/combustor_fields.py baffle/$method baffle/$method-out \
    --spray-run baffle/$method-out --exchange-run baffle/$method-out --step 2 --balance-from 1
done
python3 -B tests/integration/combustor_spray.py inspect baffle
```

固定网格密度基使用全速域 MUSCL 和显式 SSP-RK3。流动第三段后，按此时的气相计算液滴交换，再推进第二次化学半步。`balance.csv` 的 `phase` 是累计相间交换，与流入量和反应量分开。气液共用分区检查点，续算保持原进程数和分区。缺少原液滴历史的纯气相检查点不能直接作为气液续算输入。压力基保留原有时间步和存档规则。

整格喷雾从流体单元内部发射，液滴中心首次到达流固公共面时按静止壁镜面反弹。气膜取样和源项分配共用可见流体格的权重，不能穿越固体。该条件忽略有限半径、液膜沉积、飞溅、壁面传热和破碎，适合检查通道、挡板、反弹和蒸发，不应据此计算积液量。

固定网格的 `exchange<步>_<分区>.csv` 保存该接受步的积分量。`injection` 为已释放的液滴包，喷口未满一包的余量另见 `feeds`。`gas` 为气相所得，`wall` 为壁面所得，`outlet` 为离域液滴携带量。动量用 kg·m/s，能量按热化学焓和动能之和计。将全域液相库存变化加上后三项再减去喷入量，就能核对这一时间段的交换。相间冲量与气相开口通量、气相壁面压力分别核算。

每步保留流场时，使用 `--spray-run RUN --exchange-run RUN --step 2 --balance-from 1` 读取 `spray.balance` 的质量、动量、能量和蒸气交叉检查。余额针对起止两帧之间的各接受步，缺步时不可按稀疏输出外推。单帧只给出该步的 `last_step_exchange`。原有无交换表的结果仍可统计液滴库存。

读入器按气相可视化索引的步号和物理时间匹配原始液相目录。`field_output` 指示直接读 `visit` 或先用 `amr_view` 导出。气相从可视化网格汇总，液相始终从原分区读取。AMR 路径还与原生 `spray.csv` 的注入、滞留量及包数对照。开放域内，喷入量减去当前存留量还包含从边界离开的液滴。燃料发生反应后，当前气相燃料库存也不等于累计蒸发量。

## 接口维护

新增物理模型请先查[双求解器的共享实现与离散职责](architecture.md#给两种求解器接入同一个物理模型)。

[读入器](../src/io_combustor.cpp) 只解析公共物理量，[压力基](../src/io_pressure_case.cpp)和[密度基](../src/io_density_case.cpp)分别落实离散所需字段。新燃料名称和配比不应成为分支条件。`HUNDUN_GAS_MATERIAL_V1` 指向反应配置已经标识的同一机理，按原相的两侧比热核验 NASA7 分段。机理比热证据采用内部广播前缀 26（参考常数）、27（随状态查机理）或 29（再按机理查询组分扩散）。物性标识随之变化，需要沿用原输运选择接续。外部调用 `TransportPlan::compile` 或 `ThermophysicalCompiler::load_and_compile` 时，`mixture` 需要传入与物种序和机理一致的 `GasQueryProvider`，在计划使用期间保持有效。原生新建、运行和原生接续自动绑定，旧 PDF 转档工具不能直接导入到这种新输运选项。既有 `HUNDUN_THERMOPHYSICS_V1` 仍走原表检查。

可用 `python3 -B tests/integration/combustor.py /path/to/hundun new-work-directory /path/to/h2o2.yaml` 比较两种原生输入中的物种序、初态、入口与回流。加上 `--mixture-averaged` 可复核机理扩散选项及两份原生配置。这个脚本只准备算例，在相应的目录执行 `mpiexec -n 2 /path/to/hundun start pressure` 或 `mpiexec -n 2 /path/to/hundun start density` 才会推进。
