# 三维随机场的生成速率

启用 `HUNDUN_ENABLE_REACTING_CANTERA` 的构建可在 [气相输入](mechanisms.md)的 `reaction` 对象中选择 `"representation": "direct_cantera"` 和 `"rates": "generated"`。支持已有的 ESF 和定温、定密度分裂 PaSR 路径。省略 `rates` 时使用原有提供方。显式选择生成速率而构建、模型或机理不支持时，程序在推进前报错。

## 生效条件

- 输入提供机理 YAML、文件 SHA-256、相名、组分映射、机理对应的物性和输运数据。物性表按相的物种顺序排列。组分输运以名称确定变量，余量组分从其余输运方程确定。燃料由算例另行指定。
- 机理必须为单相理想气体，采用共同参考压力的 NASA7，反应类型限于[生成器](../tools/gas_codegen.py)支持的 Arrhenius、第三体、Lindemann 和 Troe。带有自定义级数延拓或专用煤油动力学的输入须使用相应原生实现。原 COAST 链接 JL4 使用原生动力学。
- 根进程需有 Python、Cantera、NumPy、PyYAML 以及生成共享库的 C++17 编译器。工具位置、解释器、编译器和共享缓存分别可由 `HUNDUN_GAS_TOOLS`、`HUNDUN_GAS_PYTHON`、`HUNDUN_GAS_CXX`、`HUNDUN_GAS_CACHE` 指定。所有进程须能读同一库。

## 计算和恢复

[计划装配](../src/data_plan_build.cpp)时，根进程按机理、相、平台和生成器身份准备库。首次构建对照 Python Cantera 的反应进度、热物性、净产率和定温浓度接口。各进程在[加载](../src/app_gas.cpp)时核对摘要和接口。在 [C++ Cantera 后端](../src/chem_cantera.cpp)中继续核对相、物种序列、分子量及反应数。启动行 `GAS_RATES` 记录实际库、缓存和编译信息。执行计划中的 `reaction_model` 标识为 `generated_material_cvode`。

[材料反应器](../src/chem_molar_detail.hpp)从本区间起点的压力、焓和质量分数恢复温度和密度，沿用原 CVODE 积分控制。积分变量为组分比摩尔数，单位 kmol/kg。给定温度下，工作区保存高低压 Arrhenius 系数、Troe 温度因子和逆平衡常数。后者使用求解器连续焓定义下的参考态吉布斯函数。每次求右端按当前比摩尔数乘起始密度获得浓度，更新碰撞体、降压修正和质量作用项。第三体总摩尔浓度遵循主相的运算顺序，先按每个试探态的质量分数和分子量求混合物平均分子量，再用密度除以该值。反应器独立积分，终点按原压力和焓闭合。独立 `hundun gas` 命令仍使用其恒压绝热约束。

牛顿试探浓度按 [Cantera 3.2 的计量规则](https://github.com/Cantera/cantera/blob/v3.2.0/include/cantera/kinetics/StoichManager.h)处理。对可展开为一至三个单位因子的整数计量项，单个负值保留符号，两个及以上负值使乘积为零，重复因子逐个计入。一般级数项中，任一非零级数对应的浓度非正时，该项为零。试探值规则不修改求解器状态。原有 JL4 的试探处理由物种、反应通道、级数和显式延拓条目共同识别。

改变入口配比可复用同一速率库，实际机理、生成库和算例指纹共同约束精确恢复。生成器源码属于缓存键的一部分。升级生成器后，旧版独立反应器 JSON 应配合原生成器和原缓存恢复。未选择生成速率的原生三维算例不依赖此库。
