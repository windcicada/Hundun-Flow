# 气相燃料、配比与机理

| 任务 | 入口 | 可改的量 |
| --- | --- | --- |
| 结构网格 JL4/IEM 续算 | 原 `input.d` 与配套文件，或[结构分区与专用 JSON](coast.md) | CH4、H2 或二者配比。保留七物种、四物理场、辅助场和原生 JL4 动力学。 |
| 结构网格换机理 | `coast.in`、`gas.in` 和分区文件 | 甲烷 JL4 初场映射到含原七物种的目标相，见[全网格推进与恢复](#gas-grid)。 |
| 气相机理生成与单元计算 | `hundun gas case.json` | 机理文件、相、求解器物种顺序、燃料、氧化剂、配比、当量比和积分条件。当前算例为均相、绝热、恒压。 |
| 现有通用算例 | 原 `reaction` 配置及其构建开关 | 通过 `reaction.fuels` 指定可燃组分、配比、单位和入口。机理与物性须匹配。 |

机理切换和断点续算分开处理。改变物种集合时先建立新初场。同机理原生档保留相同布局下的时间历史与随机状态。

## 1　修改 JL4 燃料

[原算例](coast.md)仍从已有目录启动。更改原 `boundary_conditions.d` 时，在同一浸入入口的体积分数段设置 CH4 和 H2，保持归一化开启。使用 JSON 时保留原纯甲烷入口模板、机理目录和旧开关，在原算例 JSON 顶层增加以下两项。

```json
{
  "chemistry": {"backend": "auto"},
  "fuel": {"basis": "mole", "composition": {"CH4": 0.8, "H2": 0.2}}
}
```

只选一处声明新配比。质量配比用 `mass`，摩尔配比用 `mole`。各项可按比例给出。主输入中的 methane、jl4 指已链接的机理目录。旧 `h2_content` 和 `co2_content` 保持零。使用原分区数和作业绑定。

```sh
mpirun -np "$NP" ./hundun run case.json --steps 3 --restart-interval 1 --output ../blend
mpirun -np "$NP" ./hundun run case.json --steps 1 --restart ../blend/coast.32002 --output ../resume
```

- 给定燃料质量流量、温度、压力和氧化剂条件，程序重算比摩尔数、密度、比焓和入口速度。启动记录 FUEL 给出摩尔分数、质量分数和按入口氧量得到的当量比。若要固定当量比，须相应调整入口质量流量。
- 原甲烷配方沿用原有 Bilger 参考值。含氢配方使用燃料和氧化剂的实际元素比摩尔数，纯燃料端取 1。两类结果的混合分数需先统一定义才能定量对比。保留原温度和流体邻域判据，按所选燃料中任一组分达到原浓度门槛激活化学积分。含氢时 Fuel_Y 是所选燃料的质量分数和，COAST FUEL 给出净质量消耗率。反应中生成氢气会影响该量的符号。VisIt 中各组分仍分列。
- 用原物理档换配方属于边界切换的瞬态，入口在恢复组分均值前更新。原生精确恢复要求有效入口、网格和机理身份一致。旧 `coast.in` 分区集保持原有组分和入口约定。
- 选择 `native` 或 `auto` 均使用原生 JL4。指定级数、负级数低浓度延拓、两组分子量和温度分段按原程序执行。启动记录 CHEMISTRY 打印实际后端及原因。显式要求尚未核验的 KinetiX 会在推进前报错。

三维链接机理还可通过 chemistry.species 调整方程求解顺序，见[分区配置](coast.md)。调整名称顺序无需复制全场。若要改变物种集合，需有匹配的机理、三维物性、入口、状态和历史。原始 `input.d` 及对应 JSON 入口不执行跨机理物理档转换。结构分区 `coast.in` 建立新初场的范围见[第 6 节](#gas-grid)。

## 2　生成机理并进行恒压积分

使用 Linux、MPI 和[启用 DVODE 的构建](build.md)。仅根进程需要 Python 及 Cantera、NumPy、PyYAML，首次生成还需要 C++17 编译器。验证环境使用 Cantera 3.1。气相子命令独立于可选的 Cantera C++ 包。可用 `HUNDUN_GAS_PYTHON` 和 `HUNDUN_GAS_CXX` 指定可执行文件。源码树及安装前缀带有 Python 工具。只将二进制复制到其他目录时可指定 `HUNDUN_GAS_TOOLS` 指向安装的 share/hundun/gas 或源码 tools 目录。

```sh
export HUNDUN_GAS_CACHE="$HOME/.cache/hundun/gas"
bin/hundun gas examples/gas/methane.json --prepare
bin/hundun gas examples/gas/methane.json --read-only > methane.out
bin/hundun gas examples/gas/blend.json > blend.out
bin/hundun gas examples/gas/hydrogen.json > hydrogen.out
bin/hundun gas examples/gas/blend.json --restart blend.out > continued.out
```

[甲烷](../examples/gas/methane.json)、[甲烷掺氢](../examples/gas/blend.json)和[氢气](../examples/gas/hydrogen.json)使用同一个求解程序。机理路径相对于输入文件，裸文件名也可从 Cantera 数据目录解析。新相须显式给出相名。可用 `chemistry.mechanism_sha256` 锁定源文件。默认按名称排列求解器物种，`chemistry.species` 可指定一个完整排列。在每个进程核对初态的速率、比热和焓后才开始积分。MPI 多进程在该入口运行同一单元，并比较各进程终态。

| 字段 | 含义 |
| --- | --- |
| fuel、oxidizer | 各自给出 basis 及按名称定义的 composition，独立转换后按 phi 配气 |
| reactor | temperature 为 K，pressure 为 Pa，phi 为当量比，dt 为秒，steps 为本次推进步数 |
| y、t、p | 终态逐物种质量分数、温度 K 和压力 Pa。step 为累计步号 |
| h_J_kg、dh_J_kg | 含生成焓的混合物比焓及相对初态的绝对偏差，单位 J/kg |
| mass_error、element_error | 质量分数和与 1 的偏差、最大元素质量分数变化 |
| cache、build_s、cache_s | 新建或命中、首次编译和核验时间、含编译在内的缓存处理时间 |
| prepare_s、load_s、advance_s | 根进程准备和广播、进程加载和状态对照、实际积分用时。prepare_s 已含缓存处理 |
| retries、rhs | 终态痕量组分越界而收紧误差控制重算的次数、含重算的右端调用数 |

`--prepare` 只准备和检查机理。正式积分用 DVODE 的 BDF 和内部差分稠密雅可比。若终态组分超出舍入修正预算，本次试算作废，从同一初态将组分绝对容差由 10⁻¹⁸ 收紧到 10⁻²⁰ 再试一次。终态验收上限不变。输出 JSON 可作为同配置下一次积分的输入。恢复核对实际库、物种排列、入口、热力条件、步长、步号和状态摘要。改变 steps 可以续算不同长度。

在启用 DVODE 的构建中，可运行 [气相核验](../tests/integration/gas_chemistry_test.py) 对照 Cantera 点火结果、缓存命中、物种重排及连续与恢复的终态。

```sh
python3 -B tests/integration/gas_chemistry_test.py bin/hundun
```

## 3　缓存、能力和机理转换

- [缓存](../tools/gas_cache.py)按输入和引用文件内容、解析后的相与物种、单位、精度、生成器、编译器选项和目标平台区分。编译采用基准指令集。燃料配比独立于库，求解器物种排列由双向映射处理。缓存目录归当前用户所有，组及其他用户无写权限。各进程须能读取同一路径。可用 `--cache` 指定目录，`--read-only` 根据已验证的编译记录加载，缺失时停止。
- 生成时持有文件锁，临时目录中的库通过逐反应正逆进度、净源和热物性对照后整目录发布。保留源码和 manifest.json。各进程加载前核对库摘要和接口。当前 YAML 的 `auto` 与 `generated` 使用本项目的[生成器](../tools/gas_codegen.py)。可分别指定 rate_backend 和 thermo_backend。两项均须有明确支持。本节的恒压反应器沿用项目生成器。结构分区的定温定密度积分另可启用 [KinetiX](#kinetix)。
- 支持单相理想气体、NASA7、Arrhenius、第三体、Lindemann、Troe、重复反应和受支持的指定级数。热力学和反应率用双精度。比热、焓分别为 J/(kg·K)、J/kg，反应率为 kmol/(m³·s)。未覆盖的速率类型或负级数延拓会报错，不能通过删减反应继续。
- [CHEMKIN 转换](../tools/gas_convert.py)在新目录中保留输入摘要、输出摘要、相名、物种和逐反应信息。附加输运文件只供转换和存档。专用 JL4 的链接文件及低浓度处理仍沿用原读入路径。

```sh
python3 tools/gas_convert.py reactions.inp --thermo thermo.dat --phase gas --out converted
```

将机理路径改为 `converted/mechanism.yaml`，相名改为 `gas`，用上述气相子命令核验和生成。


## 4　通用三维算例的燃料流

在通用 SI 输入的 `reaction` 对象中保留 `representation: "direct_cantera"`、机理文件和化学求解控制。下例为新增字段。入口气体按摩尔数含 80% 氢气和 20% 氮气，只有氢气参与反应准入和净燃料消耗统计。即使机理中也有甲烷，向入口补入氮气或改变物种排列都不会把甲烷列为燃料。

```json
{
  "fuels": [
    {
      "basis": "mole",
      "composition": {"H2": 0.8, "N2": 0.2},
      "combustibles": ["H2"],
      "minimum_kmol_per_kg": 1e-16,
      "face": "x_min"
    }
  ]
}
```

- `basis` 为 `mass` 或 `mole`。`composition` 是整股气体的非负比例，含稀释剂。程序按热物性物种表和分子量一次换算为质量分数。闭合物种也计入归一化。物种名区分大小写，允许 `CH2(S)` 等带成对括号的名称。
- 在 `combustibles` 中明确列出本股所有可燃组分，必须有正的注入量。混合燃料可写 `["CH4", "H2"]`，每种燃料按自身分子量换算阈值。`minimum_kmol_per_kg` 为该股每种燃料的比摩尔数下限，必须显式给出，可为零。示例值只说明量纲。启用反应筛选的随机场中，任一可燃组分超过对应下限即通过浓度条件。跨股重复的同一可燃物种须采用一致阈值。TCR 跟踪量单独配置。
- `face` 指定整面入口，可改为 `"patch": 123` 绑定 `patch_inlets` 的正整数标签。一个入口只能绑定一股。整面被普通入口面片覆盖时必须指定实际面片标签。边界 `scalars` 可只保留被动标量，编译算例时补齐独立组分的定值条件。若保留原有组分定值，须与换算结果一致。用预混入口声明独立的燃料端组成时可省略两种绑定，此时实际入口组分仍由边界给出。
- 使用不同组成的多股燃料并需要 Bilger 参考端时，在其中一股设置 `"bilger_reference": true`。单股直接用该股全组成。独立的氧化剂参考沿用所选模型输入。
- 旧算例只有在蒸发映射或原始纯燃料与氧化剂端点能明确识别燃料时才可省略燃料声明。若气相引燃组分和蒸发燃料不同，须在燃料表中完整列出两者，并按需选择 Bilger 参考端。非燃料异构反应可显式写 `"screen": "none"`，见 [A/B 输入](../tests/fixtures/reacting-cantera-esf/case.json)。它与燃料流声明互斥。
- 使用支持的 ESF 或分裂 PaSR 配置时，可在 `reaction` 中显式选 `"rates": "generated"`。此选项替换材料反应率计算，仍需启用 Cantera 后端。省略则沿用原速率提供方。输入的燃料配方、阈值、入口关联、参考端及速率选择写入模型指纹和进程间配置。改变这些设置后不能沿用原生精确恢复身份。未使用新增字段的旧输入沿用原有编码。

## 5　建立换机理的 SI 输入

[准备工具](../tools/gas_fields.py)读取已有气相 ESF 目录及其配套文件，在新目录中按名称建立独立组分、余量组分、入口、物性表及相应的初始偏移。它只生成输入。旧三维检查点不能跨物种数套用。旧双流输入带有明确的 Z=0 和 Z=1 端点时，指定的标签集合须与原燃料端点一致。下面的示例要求源算例确有标签 3，所给物性表提供目标相缺少的各物种输运参数。

```sh
python3 tools/gas_fields.py source hydrogen --mechanism h2o2.yaml --phase ohmech --closure N2 --basis mole --fuel H2=1 --combustible H2 --patch 3 --minimum-kmol-per-kg 0 --transport-file transport.d --rates generated
```

含甲烷的目标机理可使用 `--fuel H2=0.45,CH4=0.40,N2=0.15 --combustible H2,CH4`。入口质量流量沿用原输入，换配方后须另行核实当量比与热功率。目标相、输运表、边界及初始场须相互匹配。独立的化学和热力学库准备步骤见[生成速率](rates.md)。

- 默认保留原机理。NASA7 中温接点不满足现有连续性判据时，工具给出物种与差值。显式选择 `--join-nasa7` 可另存派生相，调整高温段的常数比热项及两项积分常数，使接点的比热、焓与熵连续。生成记录列出修改量及原文件摘要。大间隙仍拒绝。该选择改变了高温段热物性，使用时须注明派生相。它不改变温度上下限。
- `--constant-transport` 仅供显式给定试验物性，生产输入应提供有依据的输运数据。生成记录另列温度范围超出拟合段的物种。
- CN 分裂 ESF 默认按原比摩尔数控制积分。只有显式选择 `--mass-tolerances` 时，生成的 `chemistry_solver.tolerance_basis` 才采用 `mass_fraction`，此时按算例相对容差及各物种分子量换算的绝对容差积分。两种控制的工作量须分列。

<a id="gas-grid"></a>
## 6　GTMC 分区初场换机理、推进与续算

已验证的输入是带 `coast.in` 的甲烷 JL4/IEM 结构分区。模板目录保留原网格、入口掩码、控制表、`rates.txt`、`tables` 和步首分区状态。目标相采用 GRI-Mech 3.0，含 53 个物种、325 个反应。四个物理场和一个降噪辅助场各输运 53 个比摩尔数与一个比焓，每步两遍，共 540 个标量方程。通用 JSON、`input.d` 和原 Fortran Restart 的直接换机理不在这个入口的支持范围内。

按[构建说明](build.md)启用 MPI、DVODE、GNU Fortran 运行库和 Cantera C++ 3.2。生成速率时还需 Python、Cantera、NumPy、PyYAML 和 C++17 编译器。生成器与运行时须能读取相同的机理和缓存。以下示例中，`CASE` 是步号为 32000 的独立模板副本，分区为 16 × 8。先把带输运数据的原始 `gri30.yaml` 放在该目录，再从程序所在目录运行。

```sh
export HUNDUN_GAS_TOOLS="$PWD/tools"
export HUNDUN_GAS_CACHE="$PWD/gas-cache"
sha=$(sha256sum "$CASE/gri30.yaml" | cut -d' ' -f1)
printf 'gri30.yaml %s gri30 N2\n' "$sha" > "$CASE/gas.in"
mpirun -np 128 ./hundun run "$CASE" --output run --steps 3 --output-interval 3 --restart-interval 2
mpirun -np 128 ./hundun run "$CASE" --output next --steps 1 --restart run/coast.32002 --output-interval 0 --restart-interval 0 --trace-stages
```

<a id="kinetix"></a>

### 独立选择速率与热物性

`gas.in` 的前四列依次为同目录机理文件名、文件 SHA-256、相名和闭合物种。新算例只填这四列，速率和热物性均按 `auto` 选择。第五列可指定反应速率，第六列可指定热物性。旧五列输入若已指定 `generated`、`direct` 或 `kinetix`，仍保留原 `source_nasa7` 热物性。仅在第五列写 `auto` 等同于两项均自动。

自动选择仅适用于本节的结构分区变物种输入。原 JL4、独立恒压反应器和采用连续焓基准的旧 JSON 路径保持原算法。自动项优先尝试通过校验的 KinetiX。缺少依赖、机理不支持或生成校验未通过时，速率依次尝试项目生成器和 Cantera，热物性可回退到原相 NASA7。只允许替换自动项。显式指定的后端不可用、物理输入有误或没有兼容实现时停止启动。所有进程在开始计算前核对同一实际库和热化学标识。计算过程中不切换后端。

启动日志的 `GAS_REQUEST`、`GAS_UNAVAILABLE`、`GAS_RATES` 和 `GAS_PHASE` 分别列出请求、候选不可用原因、库标识和缓存情况、最终成功绑定的两项后端与启动耗时。原生恢复核对实际选择，环境变化导致自动选择变化时会拒绝读取原档。此时需还原原有依赖与库，或显式选择上次成功运行的后端。调整燃料入口时重新生成物种映射，配比未参与生成的库仍可复用，但不能继承不同燃料配方的原生档。

下表给出从同一份分区模板分别启动的组合。

| 第五、六列 | 化学源 | 物种焓和定压比热 |
| --- | --- | --- |
| `auto auto` | 优先 KinetiX | 优先 KinetiX |
| `direct source_nasa7` | Cantera | Cantera |
| `generated source_nasa7` | 项目生成器 | Cantera |
| `kinetix source_nasa7` | KinetiX | Cantera |
| `generated kinetix` | 项目生成器 | KinetiX |
| `kinetix kinetix` | KinetiX | KinetiX |

首次使用时，另安装 Python 包 `ruamel.yaml`，准备 [KinetiX 源码](https://github.com/bogdandanciu/KinetiX/tree/55720d30bafd0096d86b22683fbbe88c8b9ab798)。沿用上例中的机理、缓存和 MPI 设置，换用独立输出目录。

```sh
git -c core.autocrlf=false clone https://github.com/bogdandanciu/KinetiX.git KinetiX
git -C KinetiX -c core.autocrlf=false checkout --detach 55720d30bafd0096d86b22683fbbe88c8b9ab798
export HUNDUN_KINETIX="$PWD/KinetiX"
printf 'gri30.yaml %s gri30 N2 kinetix kinetix\n' "$sha" > "$CASE/gas.in"
mpirun -np 128 ./hundun run "$CASE" --output run-kx --steps 3 --output-interval 3 --restart-interval 2
mpirun -np 128 ./hundun run "$CASE" --output next-kx --steps 1 --restart run-kx/coast.32002 --output-interval 0 --restart-interval 0 --trace-stages
```

- [生成与校验](../tools/gas_accel.py)读取固定版本的许可证和 Python 源码。首次由一个进程生成共享库，校验物种排列、单位和所选函数与 Cantera 的差异后发布。缓存命中时仍需可读的源码及同一编译器环境。原生检查点绑定机理、所选计算方式、生成标识及库摘要。切换后端作对照时从共同的原始模板分别启动。
- [速率与热物性接口](../tools/gas_kinetix.py)按机理物种名恢复顺序。定温化学积分复用速率常数，每次改变试算组分都重新求浓度相关项。温度相同时复用物种性质，组分改变时重新求混合物性质。状态方程、焓反演、黏度和混合平均输运仍使用 Cantera。仅加速热物性也要求生成器能解析完整机理。固定版本要求完整物种、NASA7 及输运记录、整数计量系数，源单位为 cm、mol、s 和 cal/mol 或 K，参考压力 1 atm。显式反应级数和 SRI 等不受该生成路径支持。原 JL4 的指定级数、低浓度延拓和两套分子量仍走专用实现。
- `GAS_PHASE`、`GAS_RATES` 和 `FUEL` 给出实际绑定。沿用 COAST 标量输运和微混合模型以及定温定密度 CVODE 化学子步。比摩尔数绝对容差为 10⁻¹⁰ kmol/kg，相对容差为零。`rhs=-1 jac=-1` 表示未采集。

GRI30 的全网格短窗使用显式指定的两项 KinetiX 后端。另一套十物种氢机理只在材料接口上核对了自动选择、首次构建、缓存命中及源项、焓和比热。它缺少原甲烷初场所需的部分物种，不能直接沿用该初场。

### 痕量组分与随机增量

第七列可选 `shared` 或 `molar`，指定时需写全前六列。省略第七列的输入及原 COAST 路径保持场内共用系数的 `shared` 规则。该规则按同一单元、同一随机场中所有组分和焓的最严约束缩放随机增量。某个痕量组分恰为零且试算增量为负时，整个场的随机增量都可能被置零。因此速率只相差舍入量也可能在多步计算中引起局部差异。比较后端时两边必须使用同一规则。

`molar` 是供变物种算例单独对照的数值选项，例如 `gri30.yaml <sha256> gri30 N2 kinetix kinetix molar`。对低于积分绝对分辨尺度 $\epsilon=10^{-10}$ kmol/kg 的物种，若负向试算 $x+\Delta x$ 低于下界 $L$，求共同系数时用 $(\epsilon-L)/|\Delta x|$ 约束。所有分量仍先乘共同系数，再将该物种可能的剩余越界单独限至下界。焓、其他组分和所有上界仍用原约束。积分容差、反应激活、状态值和物性计算均未改动。

该处理会改变随机源，单个受影响组分的局部增量修正量至多约为 $\epsilon$。后续质量分数闭合不能保证这项修正逐元素守恒。该选项保留为敏感性对照。程序输出 `PDF_NOISE`，并将选择和分辨尺度纳入原生恢复校验，禁止与原规则混用存档。

### 初场、输出和检查点

- 初场按名称匹配 CH4、O2、CO2、CO、H2O、H2 和 N2。按源分子量换算质量分数，按目标分子量重建比摩尔数。新增物种初值为零。保留非入口物理场温度和压力，用目标相重新求焓和密度。辅助场由物理场均值初始化，入口按新物性保持原质量流量。缺少任一源物种时停止。无碳的氢氧机理不能继承这份甲烷初场。
- `Visit/<step>/solution.visit` 汇集各 VTK 分区，`fields.csv` 记录量纲，`partitions.csv` 记录时刻、步长和范围。统计流体区时同时筛选 `07_Owned=1` 和 `07_IBM_cell_type=1`。物种均值、方差、焓和区间释热取物理随机场。`05_Mixture_fraction` 取流动外迭代后的独立输运标量。由输出组分反算的 Bilger 值对应组分更新阶段，两者可有局部差异。原始数值保留小幅越界。
- `coast.<step>` 与同目录全部 `state<step>.<rank>.bin` 共同构成原生检查点。恢复时保留同一模板、相、闭合物种、速率库、入口、网格和分区。程序检查各分区的配置和状态摘要，读回原生场、前一时层、压力功、面通量、反应源、时钟和随机流。恢复不再执行逐单元跨机理转换。`--trace-stages` 输出 `GAS_HISTORY`，可直接与同一步清单比对。
- 本次核验覆盖 GTMC 全网格短窗和同机理恢复。原始相物性系数未改动，冷端部分状态低于全相共同拟合下限 300 K，沿原热物性范围求值。新增自由基在短窗内尚未达到稳定分布，释热率不能据此判定稳态燃烧精度。
