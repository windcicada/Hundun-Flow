# HUNDUN-FLOW

[English](README.md) · [求解方法](#methods) · [燃烧模型](#combustion) · [GTMC 运行](#gtmc) · [工程输入](#case) · [源码索引](#source) · [AI Skill](#skill)

近年来，AI 技术推动了湍流燃烧建模研究和数值模拟技术的发展，研究者可以将物理认识与模型构思快速转化为算法和程序模块。针对湍流燃烧模型创新向真实燃烧室数值模拟转化所面临的多物理过程耦合、数值算法集成与软件架构协同难题，开发开源燃烧室模拟软件 HUNDUN-FLOW，为研究者快速实现与系统验证模型构想、构建自主可扩展的科研软件体系提供计算基础。

HUNDUN-FLOW 面向湍流燃烧数值模拟研究，采用 C++17 和 MPI 开发，以笛卡尔网格、局部重构浸没边界方法（IBM）和 CN/BE 外迭代压力耦合为基础，组织 LES、PaSR/TCR-TPDF 与拉格朗日喷雾模型。研发目标包括局部加密、几何自动标记及面向真实燃烧室的多物理过程模拟。软件采用 Apache License 2.0，支持研究者按照许可条款开发、使用和分发自己的衍生程序，并自主选择衍生代码的开放方式。

软件的命名来自《山海经·西山经》，其中以“其状如黄囊，赤如丹火”描述帝江。HUNDUN-FLOW 将其工程化地理解为一个由边界包围的囊状密闭腔体，内部承载湍流流动与燃烧化学反应相互作用的多物理过程，这一意象与燃烧室数值模拟相呼应。另外，“浑敦”同时表示有待分解和建模的复杂整体，数值模拟的任务是从这种复杂性中建立物理认识。

## 湍流燃烧中的小尺度混合与化学反应

化学反应速率随温度和组分浓度呈非线性变化。仅凭网格单元内的平均温度和平均组分，通常无法确定滤波反应率。HUNDUN-FLOW 采用欧拉随机场法求解组分与焓的联合概率密度函数输运方程，可用于研究[小尺度混合](#mixing)对组分脉动和滤波反应率的影响。

| 研究任务 | 建议先读 | 可以核对的量 |
|---|---|---|
| 研究低马赫数燃烧中放热与流动的相互作用 | [压力、密度与面通量](#pressure) | 压力功、密度储量、逐格连续性和出口响应 |
| 研究可压缩流动、激波与火焰相互作用 | [守恒通量与空间离散](#density) | 压力波、激波位置、总能及局部降阶 |
| 比较湍流燃烧模型 | [有限速率、PaSR 与 TPDF](#combustion) | 化学时间尺度、随机场方差、净燃料消耗量 |
| 研究喷雾蒸发与燃料分布 | [相间交换与网格加密](#spray) | 喷入量、蒸发量、液相存量和气相源项 |
| 实现自己的模型 | [文件前缀与调用关系](#source) | 输入参数、实际调用、并行传递和重启动后的响应 |

<a id="architecture"></a>

## 程序架构

![从输入到推进和输出。气相流动、湍流燃烧和喷雾模块共用热物性计算、线性方程组求解及进程间数据交换。](docs/architecture/modules-zh.svg)

图中箭头表示模块的调用关系。热物性模块根据机理和局部状态计算各组分扩散系数，离散模块据此求面通量。组分方程用它更新质量分数，能量方程还要计入各组分扩散所携带的焓。两套求解方法共用[组分扩散关系](src/thermo_diffusion_detail.hpp)，各自负责面插值、方程组装和时间积分。研究者修改扩散模型后，可以沿这两条调用路径检查同一项物理假设对组分和温度的影响。

[模块边界](docs/architecture.md)说明数据由谁生成和更新。[变量表](docs/variables.md)列出物理量、单位、存储位置和时间层。[模型登记表](docs/models.md)给出可选模型及其适用组合。

<a id="methods"></a>

## 1　控制方程与数值方法

### 1.1　有限体积离散

程序在控制体内储存状态量，在控制面上计算质量、动量、能量和组分的输运量。对体积为 $V_P$ 的固定单元，以向外为正，守恒量的离散收支可写为

```math
\frac{V_P}{\Delta t}\left(U_P^{n+1}-U_P^n\right)
+\sum_{f\in\partial P}\widehat F_{P,f}=V_P S_P .
```

$U_P$ 为单位体积的守恒量， $\widehat F_{P,f}$ 已包含面面积和本步的时间积分权重，表示通过面 $f$ 的平均输运率。 $S_P$ 为单位体积的平均源项。在质量守恒方程中，三项的单位均为 kg/s。相邻单元对同一内面的贡献大小相等、符号相反。因此，全域质量核算只需要边界通量、体源和域内质量变化。逐格余差的绝对值之和还能反映全域求和时相互抵消的误差。

在总能方程组中，令 $\boldsymbol S_f$ 为向外的面积向量。质量、动量、总能和第 $k$ 个组分的无黏通量依次为

```math
\boldsymbol F_f =
\begin{pmatrix}
\dot m_f \\
\dot m_f \boldsymbol u_f+p_f\boldsymbol S_f \\
\dot m_f (h_f+|\boldsymbol u_f|^2/2) \\
\dot m_f Y_{k,f}
\end{pmatrix},
\qquad \dot m_f=\rho_f\boldsymbol u_f\cdot\boldsymbol S_f .
```

总能通量中的比焓已经包含流动功。数值计算中，程序由面两侧的状态确定数值通量，再按所选模型计入黏性应力、导热和组分扩散。研究边界条件时，应比较程序实际采用的面通量。用相邻单元速度乘密度和面积，未必能还原压力校正或黎曼求解后的结果。

**求解方法的选择**

| 选择 | 主要未知量和更新方式 | 输入与适用问题 |
|---|---|---|
| 压力基分区 LES | 动量预测、压力修正、逐场组分与比焓。可计入压力变化引起的密度变化 | `input.d` 或 `coast.in`。已有分区、浸没边界及随机场历史 |
| 通用压力基 | 由动量和连续性方程校正速度与压力，迭代更新组分和能量 | `case.json`。可配置输运格式、压力求解器及收敛条件 |
| 密度基 | 由面通量推进质量、动量、总能和组分，再反演温度和绝对压力 | `supersonic.json`。声波、压缩波、跨声速及超声速流动 |

新问题可用 [`setup.json`](#case) 生成后两种输入。求解方法在建例时选定。密度基 `all_speed` 在同一次计算中随局部流态调整通量，跨过声速时保留同一套守恒量。

<a id="pressure"></a>

### 1.2　压力基方法中的密度与面流量

燃烧引起的温度和混合物分子量变化会改变密度。即使入口质量流量恒定，出口的瞬时流量也可能与入口不同。在 GTMC 采用的 [`--acoustic` 路径](docs/coast.md#acoustic)中，四个等质量物理随机场按比容取均值，得到载体密度 $H=4/\sum_{s=1}^4(1/\rho_s)$。辅助场参与降噪，计算气体总质量时只计四个物理场。程序逐格核算

```math
R_P=\frac{V_P}{\Delta t}\left(H_P^{n+1}-H_P^n\right)
+\sum_{f\in\partial P}\dot m_{P,f}-\dot m_{\mathrm{evap},P} .
```

$\dot m_{P,f}$ 为校正后的有向面质量流量， $\dot m_{\mathrm{evap},P}$ 为液滴蒸发进入气相的质量率。纯气相计算中该项为零。浸没面上的供气计入边界收支一次。

1. **预测速度和流量。** 用当前密度、黏度、压力梯度及边界状态求动量方程，得到预测速度和面流量。
2. **求压力修正。** 将内部面流量对压力差的响应、储量项 $V_P(\partial H/\partial p)/\Delta t$ 和出口流量对压力的响应同时代入连续性方程。
3. **更新物理状态。** 校正面通量和单元速度。以反应后的比焓为起点计入压力功，按各场组成和局部绝压反演温度与密度。压力迭代中的试算量只在接受时提交一次。

这里的 $H$ 表示密度，单位 kg/m³。下文用小写 $h$ 表示比焓，单位 J/kg。固定热力学压力的低马赫数求解保留独立的机械压力，计算密度和反应速率时使用给定的热力学压力。两类压力的参考值及[续算所需的历史](docs/restart.md#gas-pressure)不同。

**边界的作用。** 仅启用 `--acoustic` 时，阻抗出口的外向质量流量为 $A(\rho_{\mathrm{mid}}u_{\mathrm{ref}}+p_g/c)$。 $A$ 为通流面积， $p_g$ 为相对外压的表压， $c$ 为声速。参考法向速度在初始化时确定。面流量允许反向，压力波和回流可同时改变出口通量。另可按物理条件选择[平均出口](docs/coast.md#mean-outlet)、[辐射出口](docs/coast.md#radiation-outlet)或[等熵出口](docs/coast.md#isentropic-outlet)。比较这些条件时应保留出口压力、回流质量和上游压力随时间的变化。

<a id="density"></a>

### 1.3　密度基方法与全速域通量

总能方法以 $N_s-1$ 个独立组分和一个闭合组分表示组成。对含生成焓的气相，守恒量和总能密度写为

```math
\boldsymbol U=(\rho,\ \rho\boldsymbol u,\ \rho E,\ \rho Y_1,\ldots,\rho Y_{N_s-1})^{\mathsf T},
\qquad \rho E=\rho h-p+\tfrac12\rho|\boldsymbol u|^2 .
```

从总能中扣除动能后，程序按组成和比内能反演温度，再由状态方程计算绝压。定容反应改变组分和温度。化学能已包含在总能中，若再把反应释热率作为外加热源，就会重复计入能量。

[HLLC](src/discrete_hllc.cpp) 在面法向求解近似黎曼问题，保留接触波。低马赫数下，速度跳跃引起的数值压力耗散可能掩盖涡运动对应的动压。`all_speed` 取面两侧马赫数的较大值 $M$，用 $\max(0,1-M)^2$ 加权削减超出压力跳跃尺度的耗散，并将同一压力改变量乘接触波速修正能量通量。质量通量和物理特征速度保持原定义。因而，低马赫数耗散减小后，显式步长仍受声速限制。

[显式推进](src/supersonic_step.cpp)采用三级三阶强稳定性保持 Runge–Kutta 法（SSP-RK3）。启用定容化学时，在输运前后各积分半个时间步。核算一个时间步的燃料消耗量要合计两个化学半步的实际增量。步末反应速率描述该时刻的局部状态，直接乘以整个步长会引入时间积分误差。

<details>
<summary>压力基的 --acoustic 与密度基的声学半隐式试验有何区别？</summary>

前者在分区压力修正方程中加入储量和边界响应。后者在 `supersonic.json` 中组合 `all_speed`、`muscl` 与 `"time_integrator":"acoustic"`，对流预测后用压力增量迭代协调守恒状态与热力学压力。当前公开版的[声学试验](src/supersonic_acoustic.cpp)限单进程、单组分、均匀直角网格上的无黏、无反应的光滑流动，活动方向采用周期或滑移边界。该试验不用于下文的 GTMC。

</details>

### 1.4　空间格式、时间离散与线性求解

| 环节 | 可选算法 | 对数值结果的影响 |
|---|---|---|
| 通用压力基对流 | `central2`、`limited_central2`、`tvd2` | 动量、比焓、组分和被动标量分别设置。改变限制器会改变组分梯度及方差 |
| 分区 PDF 输运 | 中心插值与 TVD 限制 | 以相邻两侧斜率判断局部附加扩散。同组标量共用隐式行，各自保留右端项和收敛判据 |
| 通用压力基时间离散 | `backward_euler`、`cn_be` | CN/BE 对动量采用中点格式，质量、组分和总能采用后向欧拉。外迭代次数与时间精度分开考察 |
| 密度基面重构 | `muscl` 配 HLLC，必要时采用 HLLE | 在光滑区保留线性变化，在极值附近限制斜率。状态失去正性时按适用路径降阶重试或减小步长 |
| 密度基高阶通量 | `supersonic` 下可选 `teno` | TENO5 按光滑性筛选模板。法向重构和横向积分各有邻格要求，近壁与粗细交界需检查实际选阶 |
| 线性方程组 | BiCGStab、FGMRES、PCG 或外部后端 | 算法受矩阵和求解路径约束。GTMC 用带 BoomerAMG 预条件的 HYPRE IJ GMRES(50) 求压力修正 |

在均匀直角网格上，[MUSCL 默认斜率](src/discrete_trace_detail.hpp)由左右差分和中心差分共同限制。左右斜率异号时取零。同号时，设两侧斜率为 $s_L$ 和 $s_R$，重构斜率的绝对值取 $2|s_L|$、 $2|s_R|$ 和 $|s_L+s_R|/2$ 中的最小值，符号与两侧斜率相同。这样构造的左右面态决定了对流对标量峰值和梯度的影响。

[分区输运](src/pdf_transport_detail.hpp)的 TVD 限制器读取两层邻区，紧凑线性系统使用一层。可复用的矩阵和 DILU 分解按场和输运遍次组织。比较算法效率时应同时记录线性求解次数、累计迭代数、化学积分工作量和推进的物理时间。详见[离散公式与停止判据](docs/schemes.md)。

<a id="combustion"></a>

## 2　湍流燃烧与小尺度混合

### 2.1　亚网格输运

大涡模拟（LES）直接求解滤波尺度以上的流动。标量 $q$ 的密度加权滤波值（Favre 滤波值）为 $\widetilde q=\overline{\rho q}/\bar\rho$。未解析运动对动量和标量输运的作用需要分别封闭。速度场决定涡黏度，而组分扩散和小尺度混合还取决于所选的标量模型。

在[直角网格上的 Vreman 模型](src/turb_vreman.cpp)中，记 $a_{ij}=\partial u_j/\partial x_i$， $\Delta_i$ 为各坐标方向的滤波宽度， $b_{ij}=\sum_k\Delta_k^2 a_{ki}a_{kj}$。亚网格运动黏度为

```math
\nu_t=C_v\sqrt{\frac{B}{\sum_{ij}a_{ij}^2}},
\qquad B=\sum_{i<j}\left(b_{ii}b_{jj}-b_{ij}^2\right) .
```

当速度梯度为零时取 $\nu_t=0$。传给以动力黏度为输入的模型时，使用 $\mu_t=\rho\nu_t$。在拉伸网格上，三个方向的宽度分别参与计算。比较不同网格下的小尺度混合时，应同时记录滤波尺度和涡黏度。

**组分扩散。** 采用定施密特数模型时，质量传递系数为 $\rho D_{\mathrm{eff}}=\mu/Sc+\mu_t/Sc_t$。采用混合物平均扩散时，程序按局部温度、压力和组成查询各组分扩散率，以质量平均速度修正通量，使组分扩散质量通量之和为零。各组分焓不同，扩散携带的净焓流仍可非零。更换模型时，应同时核对[组分通量](src/flow_diffusion.cpp)和[扩散携焓](src/flow_mixture_enthalpy_diffusion_detail.hpp)。[Wang Y D 等（2025）](https://doi.org/10.1063/5.0265866)在氢气燃烧模拟中分别计算各组分的扩散系数，并修正欧拉随机场方程中的随机输运项，以描述差异扩散的影响。

### 2.2　滤波化学源项

| 封闭方法 | 如何计算反应 | 适合考察的问题 |
|---|---|---|
| 均值有限速率 `finite_rate_mean` | 用单元的代表状态积分化学反应 | 给定机理在当前温度和配比下的响应 |
| 部分搅拌反应器 `pasr_algebraic_v1` | 由混合与化学时间尺度估计反应份额 | 混合时间尺度的选取怎样影响平均反应强度 |
| 输运 PDF `esf_tpdf` | 分别输运随机场的组分和焓，逐场计算反应后取集合平均 | 组分与温度相关性、小尺度混合和局部熄火 |

表中的名称供通用 `case.json` 使用。选用欧拉随机场法（ESF）时，物理场数可取 2～64 之间的偶数。若在该选项下只设一个场，程序按[模型选择规则](docs/models.md)转入 PaSR。分区 GTMC 的场数和混合模型由 `input.d` 及配套文件指定。

在[代数 PaSR 模型](src/chem_combustion.cpp)中， $\tau_{\mathrm{mix}}=C_z\Delta^2/(2D_{\mathrm{eff}})$。对净消耗的物种，取质量浓度之和与消耗速率之和的比值估计 $\tau_{\mathrm{chem}}$。反应份额为 $\tau_{\mathrm{chem}}/(\tau_{\mathrm{chem}}+\tau_{\mathrm{mix}})$。

### 2.3　欧拉随机场与 IEM

ESF 在每个网格单元内储存 $N_f$ 组组分和焓，形成等权样本。对某个标量 $q$，集合均值和方差分别为

```math
\langle q\rangle_s=\frac{1}{N_f}\sum_{s=1}^{N_f}q_s ,
\qquad \sigma_q^2=\frac{1}{N_f}\sum_{s=1}^{N_f}(q_s-\langle q\rangle_s)^2 .
```

程序由各随机场的组分和焓恢复温度，分别计算各场的化学源项，再求集合平均。比较不同模型的反应率时，应统一采用单位质量或单位体积的源项。

[IEM 模型](src/pdf_mix_iem.cpp)使各场标量向给定目标值松弛。当控制因子为 1 时，单位体积混合源项为

```math
S_s=\beta(q_{\rm tar}-q_s),
\qquad \beta=\frac{C_d(\mu+\mu_t)}{2V^{2/3}} .
```

$\mu$ 和 $\mu_t$ 分别为分子和亚网格动力黏度。 $\beta$ 的单位为 kg/(m³·s)，除以密度后才具有频率的量纲。通用 ESF 取 $C_d=2/C_z$，松弛目标为传给混合模型的标量均值。原分区 IEM 直接读取 $C_d$，以先完成输运的辅助场为目标，将松弛项计入输运方程。比较模型时要核对目标值和施加时刻。

<a id="mixing"></a>

### 2.4　湍流-化学递归（TCR）混合模型

在 [Wang Y D 等提出的 TCR 混合模型](https://doi.org/10.1016/j.cja.2026.104123)中，滤波单元内的标量分布由混合区和分离区内的分布按质量加权得到。混合状态参数 $\kappa$ 表示混合区的质量占比。在混合子步中，混合区内的标量向 Favre 均值松弛，分离区内的标量保持原值。

![由随机场确定反应物占比和反应率比值，结合混合历史确定混合状态参数，再将小尺度混合项代入 ESF 方程更新随机场。](docs/architecture/tcr-zh.svg)

[多层分区方法](https://doi.org/10.1016/j.proci.2026.106128)将混合状态参数与总反应物占比 $\eta$ 和反应率比值 $R$ 联系起来。 $R$ 为滤波反应率与均匀混合反应率之比。混合状态参数方程和第 $s$ 个随机场中标量 $q$ 的小尺度混合项分别为

```math
(1-\eta)\kappa^2-\kappa+\eta R=0,
\qquad m_s=-\frac{\kappa^{1/3}}{2\tau_{\mathrm{mix}}}(q_s-\widetilde q).
```

式中， $\widetilde q$ 为标量的 Favre 均值， $\tau_{\mathrm{mix}}$ 为未分区混合时间尺度。当方程有两个物理解时，[程序](src/pdf_mix_tcr.cpp)根据流体微团的混合历史选择分支。将小尺度混合项代入 ESF 方程，更新各随机场的组分和焓，再由更新后的随机场计算下一时刻的 $\eta$ 和 $R$。

混合区内的混合时间尺度为 $\kappa^{2/3}\tau_{\mathrm{mix}}$。在未分区混合时间尺度和标量偏差相同的条件下， $\kappa$ 越小，混合区内的混合频率越高。但参与混合的质量占比也越小，因此整个单元内的标量方差衰减得更慢。

### 2.5　热物性、化学积分与物种顺序

[气相机理接口](docs/mechanisms.md)将输入流股、机理物种和输运分量按名称对应。配气采用质量比或摩尔比，进入输运前换算为质量分数。反应级数、分子量、焓基准及热表温区均影响积分结果。闭合物种的位置可能与机理文件中的次序不同。

GTMC 的 [JL4 表](examples/gtmc/jl4.yaml)含 CH₄、O₂、CO₂、CO、H₂O、H₂ 和 N₂。表中有 5 条速率记录，氢气氧化反应及其逆向反应分列。程序保留指定的分数级数、负级数及低浓度下的速率处理。预处理用 Python Cantera 读取物性和反应记录，运行时由[专用速率核](src/chem_rates_detail.hpp)和 [DVODE](src/chem_dvode_detail.hpp) 积分。

原分区的 JL4 反应器在一次积分区间内保持传入的温度和密度不变，积分后再按焓和新组成更新热力学状态。程序根据相邻单元的流体标记、燃料含量和温度筛选需要积分的场。温度条件为 $600\,\mathrm K\le T<3200\,\mathrm K$。该温区控制是否调用反应器，热物性反演另有温度范围。密度基的[定容反应器](src/chem_volume.cpp)则按内能约束恢复温度。比较两种积分结果前，先确定约束的是哪一种能量及其参考状态。

<a id="spray"></a>

## 3　气液交换、复杂边界与自适应网格

### 3.1　液滴运动和蒸发

拉格朗日喷雾模块用液滴包表示一组液滴。喷嘴流量决定给定时间段内应喷入的质量。程序按液滴包的实际质量和代表的液滴数核算液相存量，更新液滴包的位置、速度、温度和直径，将相间交换量分配到气相。共用工程输入可选用 [Abramzon–Sirignano 气膜模型](src/evap_transfer.cpp)。[液滴破碎](src/breakup_parcel.cpp)属于相应原生模型，统一喷射入口当前不启用破碎。

检查一段时间内的蒸发量时，从累计喷入量中减去液相存量的增量、流出量和沉积量。将所得质量与气相接收的蒸气质量比较。燃料蒸气还会被反应消耗，末态燃料存量不足以反推累计蒸发量。动量和能量核算还要计入相间力、液滴焓及动能，区分开口输运、壁面作用和相间交换。参阅[气液交换记录](docs/combustor.md)与[喷雾恢复](docs/restart.md#spray-native)。

### 3.2　边界面与浸没边界

- **质量流量入口。** 先按有效通流面积分配质量流量。对支持的密度基入口，已知静温、组分和方向，用法向质量通量和内侧声学关系求正压力根。同一边界态决定动量、总焓和组分通量。斜射时动能按完整速度计算。
- **出口。** 压力和流量由所选边界关系共同决定。可能出现回流时，应给出外侧温度和组成，并分别统计排出量和回流量。两者相减才是净流量。
- **壁面。** 滑移壁保留压力产生的法向力。黏性无滑移壁还传递切向动量，定温壁另有导热。绝热壁仍可改变气体动量。
- **浸没边界。** [局部重构](src/mesh_ibm_reconstruction.cpp)使用几何关系和流体侧数据确定近壁状态。重构方法及其验证结果见 [Wang Y D 等（2024）](https://doi.org/10.1063/5.0195598)。已有分区网格沿用原有标记。外部体网格离散为整格气固标记后，要重新核对薄壁两侧的连通性、孔口面积和实际流量。

### 3.3　AMReX 与并行计算

可选 [CPU AMReX](docs/schemes.md#amrex) 在直角网格上组织单层多块、固定两层和动态加密。粗网格覆盖全域，细网格解析局部梯度。反应流两层同步推进时，各 Runge–Kutta 级用细面通量的面积平均值更新相邻粗单元，再将细格守恒量回写到被覆盖的粗格。局部降阶后要采用实际接受的通量，否则两侧会记录不同的输运量。

[MPI 分区通信](src/mpi_halo.cpp)交换模板所需的邻格状态。计算全域库存时只统计本进程拥有的有效单元，多层网格还要排除被细层覆盖的粗格。用 [amr_view](docs/schemes.md#amr-view) 读取最细有效格或投影到固定格时，应说明采用的空间分辨率。重划网格改变局部滤波宽度，研究混合模型时要在共同尺度上比较实际混合项和方差变化。

对异温多组分接触，守恒量平均后再以单一温度反演，可能产生原状态中没有的压力起伏。部分 CPU 组合提供[未解析内能矩](docs/models.md#未解析内能与多组分接触)来保留额外热力学信息。适用的重构格式、随机场和恢复条件见模型说明。GTMC 的静态分区网格不使用这一层级。

<a id="gtmc"></a>
<a id="quick-start"></a>
<a id="les"></a>

## 4　运行 GTMC 双旋流燃烧室

[GTMC 双旋流燃烧室](examples/gtmc/)有内、外两股旋流空气，甲烷由环形通道供入。静态网格包含 **4,392,203 个流体单元，固定使用 128 个 MPI 进程**。输入采用 Vreman 亚网格模型、四个物理随机场、TCR Scheme D 和 JL4 机理。起算时以静止空气为背景，在轴向 $y=12$ mm、半径 9 mm 处设置尺度为 3 mm 的预混热环。环中心温度为 1600 K，初始当量比为 0.70。热环只用于初始化。

<a id="build"></a>

### 4.1　编译

在 Linux 环境准备 CMake 3.21 及以上版本、C 和 C++17 编译器、GNU Fortran、MPICH 和与之匹配的双精度、混合整数 HYPRE IJ 库。将下方 `HYPRE_IJ` 改为实际的库文件绝对路径。编译和启动使用同一套 MPI。GTMC 选择 IJ 接口，另一个 HYPRE Struct 适配器保持关闭。

```sh
git clone https://github.com/windcicada/Hundun-Flow.git
cd Hundun-Flow
export HYPRE_IJ=/absolute/path/to/libHYPRE.so
python3 -B tools/dvode.py deps/dvode --fetch
cmake -S . -B build/les -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS="-ffp-contract=off -fno-fast-math" \
  -DHUNDUN_DVODE_LIBRARY="$PWD/deps/dvode/libdvode.a" \
  -DHUNDUN_GFORTRAN_LIBRARY="$(gfortran -print-file-name=libgfortran.so)" \
  -DHUNDUN_COAST_IJ_LIBRARY="$HYPRE_IJ"
cmake --build build/les --target hundun --parallel 4
export PATH="$PWD/build/les:$PATH"
hundun --version
```

[DVODE 构建脚本](tools/dvode.py)的 `--fetch` 选项下载并校验所需的 Netlib 源文件。离线构建可按脚本清单把文件放入 `deps/dvode` 并去掉 `--fetch`。已有库时直接指定静态库路径。沿用 `SRC/EXEC` 目录的用户可通过 [config.mk.example](config.mk.example) 配置依赖和 `EXEDIR`，详见[编译与部署](docs/build.md)。

### 4.2　生成输入并运行

在仓库根目录激活独立的 Python 环境。准备输入时无需分配 MPI 进程。脚本将新建 `work/gtmc`，请选用尚不存在的目录。

```sh
python3 -m pip install numpy "cantera==3.1.0"
python3 -B examples/prepare.py gtmc "$PWD/work/gtmc"
```

[准备脚本](examples/prepare.py)展开分区网格，生成热力学与反应记录，并打印下面的并行命令。JL4 使用 Python Cantera 3.1.0 准备输入，这个算例的运行程序无需链接通用 C++ Cantera 后端。在各进程均能访问的文件系统上预留数 GiB 空间，取得 128 进程的计算资源后执行

```sh
mpiexec -n 128 hundun run "$PWD/work/gtmc/input/input.d" \
  --solver-mode coast --output "$PWD/work/gtmc/out" \
  --steps 1 --restart-interval 0 --acoustic
```

`--steps 1` 指定推进一步，`--restart-interval 0` 关闭原生检查点写出。可加 `--trace-stages` 查看各阶段实际执行情况。首步主要检查分区、供气、模型选择和写出。点火能否维持以及火焰的时均结构需要另行研究。

<details>
<summary>GTMC 输入、网格和输出目录</summary>

```text
work/gtmc/
├── input/
│   ├── input.d          initial.d          boundary_conditions.d
│   ├── ibm_mesh.d       rng_seed.d         vtk_output.d      probe.d
│   ├── tcr_scheme_d.d   tcr_da_selection.d tcr_weak_rate.d
│   ├── Decomp/
│   ├── runtime_mesh/
│   └── Fuels/methane/jl4/
│       ├── chemistry.d
│       ├── therm.d
│       └── linkfile.d
└── out/
    ├── screen
    ├── monitor/timing.dat
    └── Visit/solution.visit
```

| 文件或目录 | 检查内容 |
|---|---|
| [input.d](examples/gtmc/deck/input.d) | 两轮流动外迭代，步长上限 $4\times10^{-7}$ s，增长上限 1.20，四场 PDF，DVODE，HYPRE IJ |
| [initial.d](examples/gtmc/deck/initial.d) · [boundary_conditions.d](examples/gtmc/deck/boundary_conditions.d) | 热环位置和温度、空气通道、燃料环、出口和壁面 |
| [ibm_mesh.d](examples/gtmc/deck/ibm_mesh.d) · [grid/](examples/gtmc/grid/) | `runtime_mesh` 保存实际坐标与分区标记，`Decomp` 提供兼容的分区信息 |
| [tcr_scheme_d.d](examples/gtmc/deck/tcr_scheme_d.d) · [rng_seed.d](examples/gtmc/deck/rng_seed.d) | 混合控制和初始随机种子。续算时还需随机数状态及选根历史 |
| [vtk_output.d](examples/gtmc/deck/vtk_output.d) · [probe.d](examples/gtmc/deck/probe.d) | 选择场输出与探针。公开输入关闭探针与时均统计 |

</details>

### 4.3　沿一个时间步检查结果

[分区驱动](src/app_coast.cpp)读入算例后，按[时间步调度](src/app_step.cpp)更新流动与燃烧状态。对这套输入，建议依次检查以下记录。

| 阶段 | 程序做什么 | 可观察的结果 |
|---|---|---|
| 步首 | 恢复或初始化各场，更新边界、黏度和候选步长 | `RUN solver_mode=coast step=0`、实际步长与 CFL |
| 随机场输运 | 先输运辅助场，再推进四个物理场，各场两遍，每遍七个组分和一个比焓 | `pdf` 中 5 × 2 × 8 对应 80 次线性求解，累计迭代数另列 |
| 小尺度混合 | 选根，更新物理场组分和焓 | `TCR SCHEME D` 的历史与分支计数，`TCR VOLUME MEAN` 的方差预测和重算值 |
| 化学与物性 | 对满足条件的场积分，回填平均化学增量，反演温度和密度 | `active`、`vode`、`rhs`、`jac` 依次统计活跃反应器数、积分步数、右端项与雅可比矩阵计算次数 |
| 流动修正 | 求动量、混合分数和压力修正，更新面流量和载体密度 | 逐轮压力残差、`COAST CONTINUITY` 和 `COAST DOMAIN MASS BALANCE` |
| 步末 | 提交状态、记录计时并写出结果 | `COMPLETED steps=1`、`monitor/timing.dat`、`Visit/solution.visit` |

[边界文件](examples/gtmc/deck/boundary_conditions.d)给出内侧 8 路、外侧 12 路空气，每路 0.9125 g/s，合计 **18.25 g/s**。甲烷环另供 **0.696667 g/s**。核对全域质量时，浸没面的燃料供给只能计一次。分区流量表以 g/s 计，全域质量收支以 kg/s 计。首条记录若显示 `storage_valid=0`，说明尚无上一条库存样本，应从下一条有效记录检查储量变化。

### 4.4　从检查点恢复

如需核对续算，可用下面的两步连续运行代替上面的一步运行。它在第 1、2 步分别写档。第二条运行命令从第 1 步恢复，独立推进至第 2 步。

```sh
casefile="$PWD/work/gtmc/input/input.d"
mpiexec -n 128 hundun run "$casefile" --solver-mode coast --acoustic \
  --steps 2 --restart-interval 1 --output "$PWD/work/gtmc/first"
mpiexec -n 128 hundun run "$casefile" --solver-mode coast --acoustic \
  --restart "$PWD/work/gtmc/first/coast.1" \
  --steps 1 --restart-interval 0 --output "$PWD/work/gtmc/resumed"
```

`coast.1` 是清单，须保留同目录的分区状态文件。比较两次第 2 步的物理时间、质量、速度、温度、组分及根历史。两次运行保持程序、分区、机理、压力处理方法和出口条件一致。[原生检查点](docs/restart.md#gas-pressure)保存续算所需的时间历史，VisIt 场文件用于后处理。

<a id="case"></a>

## 5　接入自己的燃烧室

新算例可通过[共用工程输入](docs/combustor.md)描述燃烧室、燃料和机理。`setup.json` 给出物理条件，`prepare` 生成所选求解器的原生输入和运行设置。对现有模型支持的网格、流股与机理，修改输入后重新准备即可。

| 输入项 | 物理定义与检查方法 |
|---|---|
| `mesh`、`boundaries` | 坐标用 m。确定进出口的实际通流面、外法向和壁面热条件。对[外部体网格](docs/combustor.md#cartesian-geometry)先查体积、连通性及离散后的有效面积 |
| `mechanism` | 指定含 NASA7 热表、反应和输运数据的独立 YAML、相名和闭合物种。检查各流股和初态是否落在热表范围内 |
| `streams` | 用 `mass` 或 `mole` 指明组成基准。`combustibles` 只列可燃组分，稀释剂仍计入混合物组成 |
| `initial` 与出口 `backflow` | 指定绝压 Pa、温度 K、速度 m/s 和流股。回流状态取出口外侧气体的热力学条件 |
| `transport` | 选定物性、定施密特数或混合物平均扩散。改变组分通量时同步检查能量方程 |
| `solver`、`run` | 选择 `pressure` 或 `density`，给出步数、最大步长、写出周期和输出目录。步长单位为 s |

按[构建说明](docs/build.md)启用 `HUNDUN_ENABLE_REACTING_CANTERA=ON`，用 `HUNDUN_CANTERA_PACKAGE_ROOT` 指定匹配的 Cantera 3.2.0 C++ 依赖。准备完整的 `setup.json` 后，在仓库以外的算例目录中设置分区所需的进程数 `NP`，执行

```sh
hundun prepare setup.json --output prepared
mpiexec -n "$NP" hundun start prepared
```

外部 VTK 网格可先用[网格与启动工具](tools/combustor_run.py)的 `--prepare-only` 检查几何。[建例与启动说明](docs/combustor.md#run-input)给出文件组织与启动方式。比较两种算法时，优先核对初始组分质量、总能、入口总焓和边界面积，再对齐相同的物理时刻。跨算法传递初场和同算法重启动应分别记录。

## 6　结果读回与统计

### 6.1　场变量

用 VisIt 打开 `out/Visit/solution.visit`，从日志核对物理时刻。以下名称对应 GTMC 的[分区输出](src/io_coast_visit.cpp)。积分前剔除重复分区点、虚单元和固体，按实际体积加权。

| 字段 | 量纲和含义 |
|---|---|
| `01_Velocity`、`02_Density` | 速度向量（m/s）、密度（kg/m³） |
| `02_Static_pressure`、`02_Temperature` | 绝对静压（Pa）、温度（K）。求解器内部的表压另有参考值 |
| `03_Y_CH4`、`03_Y_O2` 等 | 组分质量分数。内部比摩尔数转换为质量分数后写出 |
| `04_Heat_release_rate` | 单位体积释热率（W/m³）。对体积积分得到功率 |
| `06_TCR_kappa`、`06_TCR_online_eta`、`06_TCR_online_root_status` | 混合状态参数、总反应物占比和求根状态。结合状态码区分有效根与默认值 |
| `07_IBM_cell_type` | 浸没边界单元标记，用于识别流体与边界邻域 |

### 6.2　区分三种平均

同一时刻对物理随机场取平均，反映一个单元内的标量分布。对不同时间步的已接受状态取平均，反映流场随时间的变化。对某一时刻的截面或体积取平均，则需按面积、体积或研究问题要求的质量流量加权。

在支持[在线统计](docs/coast.md#samples)的分区计算中，变步长的普通时间平均和密度加权时间平均分别为

```math
\langle q\rangle_t=\frac{\sum_n q_n\Delta t_n}{\sum_n\Delta t_n},
\qquad \langle q\rangle_{\rho,t}=
\frac{\sum_n\rho_n q_n\Delta t_n}{\sum_n\rho_n\Delta t_n} .
```

比较速度、温度和组分剖面时，应给出起止物理时间、有效样本数和平均方式。检查反应量时，区分区间内实际消耗的燃料质量与某一帧的瞬时反应速率。后者的稀疏采样可能遗漏较短的反应过程。

### 6.3　怎样判断结果是否可信

| 现象 | 优先核对 |
|---|---|
| 线性求解收敛，进出口流量仍不相等 | 查域内储量变化和浸没面供给，再看逐格余差绝对值之和，避免局部正负误差抵消 |
| 时均温度接近，燃料消耗率差异明显 | 对齐时间窗，核对联合分布、反应准入条件、积分约束和机理物种顺序 |
| 加密后火焰结构改变 | 同时核对有效孔口面积、滤波宽度、局部限制器和实际混合项 |
| 改模型后续算结果立即偏移 | 对照步首状态、随机数序列、根历史、压力基准及模型标识，定位首次变化的子步 |

<a id="source"></a>

## 7　源码结构与命名

[include/](include/) 放公共声明，[src/](src/) 放实现和模块私有头文件。文件名前缀对应职责，按下表即可从方程找到实现。[tests/](tests/) 给出数值和集成检验，[tools/](tools/) 提供建例、读回和开发工具。

| 前缀 | 作用 | 代表文件 |
|---|---|---|
| `app_` | 程序入口、算例准备、时间步调度 | [app_step.cpp](src/app_step.cpp) · [app_prepare.cpp](src/app_prepare.cpp) |
| `io_` | 输入解析、分区档、可视化和恢复 | [io_coast_case.cpp](src/io_coast_case.cpp) · [io_restart.cpp](src/io_restart.cpp) |
| `data_` | 注册场、历史、工作区和计算顺序 | [data_plan_build.cpp](src/data_plan_build.cpp) · [data_plan_graph.cpp](src/data_plan_graph.cpp) |
| `mesh_` | 网格度量、浸没边界重构、分层调度 | [mesh_ibm_reconstruction.cpp](src/mesh_ibm_reconstruction.cpp) · [mesh_amrex.cpp](src/mesh_amrex.cpp) |
| `bc_` | 边界条件及虚单元状态 | [bc_compile.cpp](src/bc_compile.cpp) · [bc_coast.cpp](src/bc_coast.cpp) |
| `discrete_` | 插值、限制器、扩散与黎曼通量 | [discrete_diffusion.cpp](src/discrete_diffusion.cpp) · [discrete_hllc.cpp](src/discrete_hllc.cpp) |
| `flow_` | 动量、焓、连续性和压力修正 | [flow_cn_step.cpp](src/flow_cn_step.cpp) · [flow_storage.cpp](src/flow_storage.cpp) |
| `supersonic_` | 总能守恒推进和声学试验 | [supersonic_step.cpp](src/supersonic_step.cpp) · [supersonic_acoustic.cpp](src/supersonic_acoustic.cpp) |
| `turb_` | 亚网格应力与涡黏度 | [turb_vreman.cpp](src/turb_vreman.cpp) · [turb_lilly.cpp](src/turb_lilly.cpp) |
| `pdf_` | 随机场输运、混合模型及根历史 | [pdf_trial_transport.cpp](src/pdf_trial_transport.cpp) · [pdf_mix_registry.cpp](src/pdf_mix_registry.cpp) |
| `chem_` | 反应速率、反应器和积分 | [chem_rates_detail.hpp](src/chem_rates_detail.hpp) · [chem_volume.cpp](src/chem_volume.cpp) |
| `thermo_` | 状态反演、热物性与组分扩散 | [thermo_state.cpp](src/thermo_state.cpp) · [thermo_diffusion_detail.hpp](src/thermo_diffusion_detail.hpp) |
| `spray_` | 液滴包运动、穿面事件与源项 | [spray_advance.cpp](src/spray_advance.cpp) · [spray_events.cpp](src/spray_events.cpp) |
| `evap_` | 液滴受热、气膜传质和蒸发 | [evap_transfer.cpp](src/evap_transfer.cpp) |
| `breakup_` | 破碎与子液滴状态 | [breakup_parcel.cpp](src/breakup_parcel.cpp) |
| `linsys_` | 线性算子、迭代与预条件 | [linsys_bicgstab.cpp](src/linsys_bicgstab.cpp) · [linsys_ij.cpp](src/linsys_ij.cpp) |
| `mpi_` | 邻区数据交换和全局归约 | [mpi_halo.cpp](src/mpi_halo.cpp) · [mpi_reduce.cpp](src/mpi_reduce.cpp) |
| `device_` | 可选设备后端和专用计算核 | [device_cuda.cu](src/device_cuda.cu) · [device_flow.cu](src/device_flow.cu) |

文件名以小写下划线分词。`pdf_mix_<model>.cpp` 集中实现一种小尺度混合模型，`*_detail.hpp` 保存模块私有实现。类型用 `PascalCase`，函数和局部变量用 `snake_case`，私有数据成员用尾随下划线，编译期常量用 `kPascalCase`。详见[命名规范](docs/development/naming-and-style.md)和[完整源码索引](docs/files.md)。

**跟踪一次模型调用。** 从 [main.cpp](src/main.cpp) 的 MPI 初始化进入[运行选择](src/app_driver.cpp)。原分区输入经 [app_coast.cpp](src/app_coast.cpp) 调用 [app_step.cpp](src/app_step.cpp)。通用压力基算例由 [app_case.cpp](src/app_case.cpp) 组织配置，再经 [app_trial.cpp](src/app_trial.cpp) 推进。两者共用[方程调度接口](src/app_equations_detail.hpp)。密度基由 [app_supersonic.cpp](src/app_supersonic.cpp) 组织守恒量更新。修改物性或反应模型后，要沿实际调用路径确认新值何时进入方程。

<a id="skill"></a>

## 8　增加模型与使用 AI Skill

[AI Skill](docs/ai-skill/index.md) 是面向编程智能体的操作指南，可与 [AGENTS.md](AGENTS.md) 一起交给协作者。根据任务选读[安装与构建](docs/ai-skill/installation-and-build.md)、[配置模型](docs/ai-skill/model-setup.md)、[运行与监控](docs/ai-skill/running-and-monitoring.md)和[解释结果](docs/ai-skill/interpreting-results.md)。这些文档不参与求解器运行。

修改混合模型时，可通过 `pdf_mix_registry.cpp` 追踪组分与焓的更新过程。比较不同模型时应使用相同的混合前随机场，分别记录混合前后的均值和方差，以及下一化学子步的净燃料消耗量。

新增模型时，按[扩展指南](docs/development/extension-guide.md)检查输入解析、登记、状态分配、分区通信和实际调用。若模型依赖历史，还需区分试算和提交，核对拒步后的状态及原生恢复后的下一步。新增编译单元在 [CMakeLists.txt](CMakeLists.txt) 登记。以下命令检查目录与模块约束，数值验收则用与改动直接相关的可观测量。

```sh
python3 -B tools/check_architecture.py --base HEAD
cmake -P cmake/tests/current_source_layout_test.cmake
```

### 可复用的数值检验

| 修改的算法 | 可从已有测试中复用的判据 |
|---|---|
| 亚网格应力 | [速度梯度不变量](tests/unit/physics_vreman_test.cpp)用于检查零梯度、滤波宽度和涡黏度的关系 |
| TCR 分支选择 | [混合状态参数方程检验](tests/unit/models_tcr_test.cpp)检查物理解的个数、混合历史对分支选择的影响及分支转换 |
| 出口声学条件 | [行波检验](tests/unit/flow_acoustic_test.cpp)用已知传播方向的压力脉冲，区分出口反射和域内数值色散 |
| 液滴跨区 | [MPI 迁移检验](tests/mpi/models_spray_migration_test.cpp)核对液滴包的归属、位置及试算撤销后的状态 |

## 方法文献与使用说明

### 湍流燃烧与浸没边界

1. Wang Y D, Wang F, Jin J, Wei D. [Recursive micro-mixing modeling incorporating a multi-layer partitioned approach](https://doi.org/10.1016/j.proci.2026.106128). *Proceedings of the Combustion Institute*, 2026, 42, 106128.
2. Wang Y D, Wang F, Lei S N, Jin J, Wei D, Feng F, Liao P. [A turbulence-chemistry recursive mixing model for TPDF simulations and its appraisal](https://doi.org/10.1016/j.cja.2026.104123). *Chinese Journal of Aeronautics*, 2026, 39(8), 104123.
3. Wang Y D, Wang F, Lei S N, Jin J, Wei D, Feng F, Liao P. [Dual-modification transported probability density function framework for hydrogen combustion simulation: Resolving differential diffusion effects](https://doi.org/10.1063/5.0265866). *Physics of Fluids*, 2025, 37(4), 045165.
4. Wang Y D, Wang F, Zhou J W, Jin J. [An improved immersed boundary method with local flow pattern reconstruction and its validation](https://doi.org/10.1063/5.0195598). *Physics of Fluids*, 2024, 36(4), 045145.

**会议交流**　王煜栋、王方、金捷在中国化学会第四届全国燃烧化学学术会议（贵阳，2025）介绍了[湍流-化学递归混合模型及其检验](https://img.chemsoc.org.cn/web/2025/04/%E4%BC%9A%E8%AE%AE%E6%89%8B%E5%86%8C%282%29.pdf#page=8)（口头报告 2-O-07）和[一种考虑多标量混合的多层部分搅拌反应器模型](https://img.chemsoc.org.cn/web/2025/04/%E4%BC%9A%E8%AE%AE%E6%89%8B%E5%86%8C%282%29.pdf#page=11)（墙报 P-03）。

### 数值方法与基础模型

| 方法 | 可对照的工作 |
|---|---|
| 亚网格应力 | [Vreman，2004](https://doi.org/10.1063/1.1785131) 的涡黏度模型及其速度梯度不变量 |
| 欧拉随机场 | [随机场法求解亚网格 PDF 输运方程](https://doi.org/10.1016/j.combustflame.2007.04.003) |
| 可压缩通量与高阶离散 | [HLLC 接触波](https://doi.org/10.1007/BF01414629)与 [TENO 模板选择](https://doi.org/10.1016/j.jcp.2015.10.037) |
| 自适应网格 | [Berger 和 Colella，1989](https://www.sciencedirect.com/science/article/pii/0021999189900351) 的局部网格加密与守恒处理 |

引用计算结果时，请记录程序提交号、求解路径、模型参数、机理版本、网格和统计区间。文献给出模型和数值方法的理论依据，具体实现与可用组合以对应版本的源码为准。

[运行参数](docs/run.md) · [命令行](docs/api/cli.md) · [输入字段](docs/input-schema.md) · [设备与版本范围](docs/release.md) · [可选 CUDA 后端](docs/gpu.md)

[贡献指南](CONTRIBUTING.md) · [开发者签署](DCO.md) · [Apache-2.0](LICENSE) · [版权声明](NOTICE) · [第三方依赖](THIRD_PARTY.md)
