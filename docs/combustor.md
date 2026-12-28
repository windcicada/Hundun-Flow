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
  "pressure": {
    "molecular_schmidt": 0.71,
    "turbulent_schmidt": 0.9,
    "transport": "wilke_reference"
  },
  "run": {
    "output": "../pressure-out",
    "steps": 2,
    "max_dt": 1e-07,
    "restart_interval": 1,
    "output_interval": 1
  }
}
```

```bash
hundun prepare setup.json --output pressure
mpiexec -n 2 hundun run pressure --config pressure/run.json
```

准备目录必须是新目录。输出目录按 `run.json` 所在目录解析。比较密度基时，把 `solver` 改为 `density`，把 `run.output` 改为 `../density-out`，再运行以下命令。

```bash
hundun prepare setup.json --output density
mpiexec -n 2 hundun run density --config density/run.json
```

## 更换网格、燃料与机理

- 网格尺寸按 x、y、z 顺序给出，长度和可选的 `origin_m` 用 m。每个方向的 `-` 和 `+` 面分别是坐标较小和较大的一侧。周期面成对设置。
- `basis` 可选 `mass` 或 `mole`。给相对量时要列出参与混合的所有组分，程序归一化后按物种名映射。`combustibles` 只列可燃组分。温度用 K，压力是绝对压力，单位 Pa，速度按全局坐标给出，单位 m/s。
- 入口和出口回流都给出**指向流体域内**的参考速度。出口的 `backflow.pressure_pa` 是背压。`slip` 和 `no_slip` 表示静止滑移壁与静止绝热无滑移壁。
- 改用 GRI30 时，将 `mechanism` 改为 `{"file":"gri30.yaml","phase":"gri30","closure":"N2"}`。例如摩尔比为 `{"CH4":0.7,"H2":0.3,"O2":1.55,"N2":5.828}` 的预混入口，声明 `"combustibles":["CH4","H2"]`。同步核对初温与回流温度是否位于物性区间。无需改动组分个数、物种编号或重编程序。
- `material.json` 列出所用机理的 SHA-256、输运顺序、闭合组分、分子量和各流股的质量分数。新建时生成独立的 `mechanism.yaml`。更换机理后重新准备新目录。旧档转换还需要单独确认物种、元素、能量与历史兼容性。

## 数值方法和适用范围

| 项目 | `pressure` | `density` |
| --- | --- | --- |
| 原生输入 | `case.json` 和 `thermophysics.d` | `supersonic.json` |
| 更新方法 | CN/BE，压力修正与焓方程 | 全速域 MUSCL、SSP-RK3，守恒总能 |
| 入口 | 指定速度和温度，由压力系统求静压 | 外部状态与内部出射特征共同确定 |
| 化学 | 平均组分有限速率，按区间积分 | 定容积分与输运分裂 |
| 分子输运 | `wilke_reference` 用机理参考温度处的纯物种常数和 Wilke 混合，组分用 Schmidt 数 | 随状态查询混合平均输运 |
| 接续 | 使用该目录的原生 `Restart` | 指定同算例的 `Restart/s步号` |

压力基示例中 `wilke_reference` 供接口核对。其纯物种黏度和导热系数取 300 K，超出机理区间时取最近端点，不能用于对温度依赖敏感的比较。两路线共用气相定义，允许离散、热力学约束与扩散响应不同。切换方法需从共同物理初态另建算例。压力基入口至少需要一个压力出口。此处不改变既有分区输入、原生启动、喷雾和 AMR 的使用方法。

## 接口维护

[读入器](../src/io_combustor.cpp) 只解析公共物理量，[压力基](../src/io_pressure_case.cpp)和[密度基](../src/io_density_case.cpp)分别落实离散所需字段。新燃料名称和配比不应成为分支条件。`HUNDUN_GAS_MATERIAL_V1` 指向反应配置已经标识的同一机理，按原相的两侧比热核验 NASA7 分段。内部广播前缀 26 只在携带机理导出的比热证据时使用。既有 `HUNDUN_THERMOPHYSICS_V1` 仍走原表检查。

可用 `python3 -B tests/integration/combustor.py /path/to/hundun new-work-directory /path/to/h2o2.yaml` 比较两种原生输入中的物种序、初态、入口与回流。
