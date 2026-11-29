# OPTIMET-3D Deploy — 球形纳米粒子簇多重散射仿真环境

在 Ubuntu / WSL2 上一键编译并跑通 [OPTIMET-3D](https://github.com/OPTIMET/OPTIMET)
（UCL 的 MSM 多重散射矩阵求解器），配套 XML 算例与 Python 后处理，用于金属球形粒子的
消光/散射光谱与论文级电场剖面。

> 本仓库只包含 **构建脚本、工具链适配补丁、Python 后处理与示例算例**；求解器源码在编译时
> 由 `scripts/build.sh` 自动从上游克隆并打补丁，不随仓库分发。

---

## 1. 这是什么

OPTIMET-3D 对每个球做精确 Mie 多极展开（`nmax` 可调），球间用平移加法定理耦合，
表面边界条件解析满足。相比点偶极离散偶极近似（DDA），表面场与高阶多极更准确，适合球形簇/阵列。

- **求解器本体**：C++11，串行，仅球形粒子；XML 输入，HDF5 / `.dat` 输出。
- **本仓库提供**：系统依赖安装脚本、上游源码适配补丁、CMake 构建脚本、HDF5 场剖面与截面的 Python 后处理、可直接运行的示例 XML。

## 2. 环境要求

| 项 | 要求 |
|---|---|
| 操作系统 | Ubuntu / Debian（含 WSL2 Ubuntu-24.04）；**原生 Linux** 可直接用，纯 Windows 需先装 WSL2 或 Docker |
| 编译器 | g++（C++11）、CMake ≥ 3.16、make、git |
| 系统库 | Boost、Eigen3、HDF5、GSL、F2C（`install_deps.sh` 自动装） |
| Python | ≥ 3.10，仅后处理需要：numpy、h5py、scipy、matplotlib（见 `requirements.txt`） |

> 编译产物是 **Linux ELF**，不能在 Windows 原生运行；Python 后处理可在任意装有 Python 的系统上跑。

## 3. 快速开始

### 3.1 安装系统依赖（需 root）

```bash
sudo bash scripts/install_deps.sh
```

### 3.2 编译求解器

```bash
bash scripts/build.sh
```

脚本会自动完成：
1. 若 `./optimet` 不存在，浅克隆上游 OPTIMET（直连失败自动走 `gh-proxy.com` 代理）；
2. 应用 `patch/optimet_port.diff` 工具链适配补丁；
3. 获取 GreatCMakeCookOff CMake 模块；
4. CMake 配置（`dompi=OFF doarshp=OFF HUNTER_ENABLED=OFF`）并 `make`。

产物：`optimet/build/Optimet3D`。

> 指定源码目录：`bash scripts/build.sh /path/to/optimet`。

### 3.3 运行示例

```bash
BIN=optimet/build/Optimet3D

# 水背景 20nm 金球：光谱扫描（出 Absorption/ScatteringCS_FF.dat）
$BIN examples/water_single_au.xml

# 双金球：单波长场剖面（出 *_FF.h5）
$BIN examples/dimer_au.xml

# 13 球六边形密排阵列：场剖面（出 *_FF.h5）
$BIN examples/cluster13_au.xml

# 7 球六边形晶胞（中心 1 + 周围 6）：场剖面（出 *_FF.h5，小网格专供 Python 重建）
$BIN examples/hex_cell_au.xml
```

### 3.4 Python 后处理

```bash
pip install -r requirements.txt

# 场剖面云图（HDF5 + 配套 XML）
python postprocess/optimet_fieldmap.py <Case_FF.h5> <Case.xml> --out fieldmap

# 光谱扫描 .dat -> 效率因子曲线（--radius 单位 nm）
python postprocess/plot_optimet_spectrum.py <AbsorptionCS_FF.dat> <ScatteringCS_FF.dat> --radius 20

# 截面效率因子表 + 峰位
python postprocess/compare_optimet.py <AbsorptionCS_FF.dat> <ScatteringCS_FF.dat> --radius 20

# 探查 HDF5 / 截面结构
python postprocess/inspect_h5.py <Case_FF.h5>
python postprocess/inspect_cs.py <Case_FF.h5>

# 路线 B：系数导出 + Python 独立重建（打过补丁的二进制会在 h5 写 Coefficients 组）
python postprocess/check_vswf_reference.py <Case_FF.h5>            # VSWF 基函数回归自检
python postprocess/check_reconstruction.py <Case_FF.h5> <Case.xml> # 重建 E/H 逐点对比自检

# 7 球六边形晶胞全流程：生成几何 -> 求解 -> 批量重建出图（线性 + 对数）
python postprocess/gen_hex_cell.py --out HexCell.xml
$BIN HexCell.xml
python postprocess/plot_hex_cell.py HexCell_FF.h5
```

作为库调用，可在任意场点/截面独立重建，不受 C++ 落盘网格限制：

```python
from optimet_reconstruct import CoefficientModel
model = CoefficientModel("Case_FF.h5")
E, H = model.field_at(x_nm, y_nm, z_nm)   # 笛卡尔复三分量

# 批量向量化：整幅截面一次传入（等长数组），比逐点循环快约 10 倍
import numpy as np
E, H = model.fields_batch(x_nm_array, y_nm_array, z_nm_array)  # (N,3)
```

**性能（双球 nmax=2，zy 平面 50×195 = 9750 点，本机实测）：**
逐点 `field_at` 约 5.1 s；批量 `fields_batch` 约 0.48 s（约 2.0 万点/秒），加速约 10.7 倍。
同规模外推到 C++ `setFields` 网格（39390 点）约 20.6 s，而 C++ 内置重建约 111 s。
批量接口与逐点接口结果一致（相对误差 ~1e-13），且对 C++ 落盘场中位相对误差 ~1e-5。

7 球六边形晶胞（`examples/hex_cell_au.xml`）的 y=0 截面场重建示例，球隙等离激元热点峰值 |E/E0|² ≈ 45.8：

![7球六边形晶胞电场](docs/hex_cell_FF.png)

复刻规格与系数 schema 见 [docs/coefficient_export_spec.md](docs/coefficient_export_spec.md)。

## 4. 目录结构

```
optimet_deploy/
├── README.md                     本文件
├── LICENSE                       上游 GPL-3.0 许可证
├── THIRD_PARTY_NOTICES.md        第三方归属（CookOff MIT / pugixml MIT）
├── requirements.txt              Python 后处理依赖
├── docs/
│   ├── coefficient_export_spec.md  多极系数导出与 Python 场复刻规格
│   └── hex_cell_FF.png            7 球六边形晶胞示例电场图
├── patch/
│   └── optimet_port.diff         工具链适配 + 系数导出补丁（5 文件）
├── scripts/
│   ├── install_deps.sh           root 安装系统库
│   ├── apply_patch.sh             给上游源码打补丁
│   ├── build.sh                   克隆(可选)+补丁+配置+编译
│   └── package.sh                 把补丁后源码打成离线 tar.gz
├── postprocess/
│   ├── optimet_fieldmap.py        场剖面 turbo 云图
│   ├── optimet_vswf.py            VSWF 基函数 Python 复刻（路线 B）
│   ├── optimet_reconstruct.py     系数读取 + E/H 场独立重建（路线 B）
│   ├── check_vswf_reference.py    VSWF 基函数回归自检
│   ├── check_reconstruction.py    重建场逐点对比自检
│   ├── gen_cluster_xml.py         13 球阵列几何 -> XML
│   ├── gen_hex_cell.py            7 球六边形晶胞几何 -> XML
│   ├── plot_hex_cell.py           六边形晶胞批量场重建出图
│   ├── compare_optimet.py         截面效率因子换算
│   ├── plot_optimet_spectrum.py   光谱出图
│   ├── inspect_h5.py              HDF5 结构探查
│   └── inspect_cs.py              截面数据探查
└── examples/
    ├── water_single_au.xml        20nm 金球水背景光谱扫描
    ├── dimer_au.xml               100nm 双球单波长场剖面
    ├── cluster13_au.xml           13 球 r=15nm 密排阵列场剖面
    └── hex_cell_au.xml            7 球六边形晶胞场剖面
```

## 5. 输入 XML 速查

XML 由多个并列顶层元素组成（非单一根）；长度单位 nm，角度单位度。

- **求解阶数**：`<harmonics nmax="4"/>`。
- **入射波**：`<source type="planewave"><wavelength value="nm"/><propagation theta phi/><polarization .../></source>`。
- **背景介质**：`<background type="relative"><epsilon value.real="ε_m" value.imag="0"/>…`（相对介电常数；水 ≈ 1.7689）。
- **球**：`<object type="sphere"><cartesian x y z/><properties radius="nm"/><epsilon type="GoldModel|relative|SiliconModel">…`。
- **场输出**：`<output type="field"><grid type="cartesian"><x/y/z min max steps/></grid></output>`。
- **截面扫描**：`<output type="response"><scan type="A+E"><wavelength initial final stepsize/></scan></output>`。

阵列几何可用生成器产出：

```bash
# 13 球六边形密排簇
python postprocess/gen_cluster_xml.py --radius 15 --spacing 35 --wavelength 490 --nmax 4 --out my_cluster.xml

# 7 球六边形晶胞（中心 1 + 周围 6）
python postprocess/gen_hex_cell.py --radius 15 --spacing 35 --wavelength 490 --nmax 4 --out HexCell.xml
```

## 6. 适配补丁内容（`patch/optimet_port.diff`）

相对上游 `a362944`，修复三处现代工具链兼容问题（不改物理）：

1. `srcAna/fortran.c`：机器常数函数形参 `long*` → `integer*`，修复 64 位 f2c 下 `d1mach` 解引用脏值崩溃。
2. `srcAna/Bessel.h`：`zbesj_/zbesh_` 整数参数 `long int*` → `int*`，匹配 amos.c 的 `integer*` 签名。
3. `srcAna/Excitation.cpp`、`srcAna/Result.cpp`：耦合矩阵 `CompoundIterator` 索引显式 `(int)` 转换，绕过 Eigen 3.4 切片重载误判。

另含 `srcAna/Simulation.cpp`：

- 阶段计时探针（Coefficients / solve / setFields 三段 stderr 打印），仅性能诊断；
- **FF 多极系数导出**：解完后把散射/内部/入射系数与几何、背景参数写入 h5 的
  `Coefficients` 组（含 `RefVSWF` 诊断基准），供 Python 侧独立重建场，schema 见
  [docs/coefficient_export_spec.md](docs/coefficient_export_spec.md)。

## 7. 已知限制

- **仅球形粒子**：纳米棒/立方体/非球形需另选 BEM/FDTD 路线（`doarshp` 分支依赖 MPI+Trilinos，本包未编译）。
- **内置场后处理偏慢**：`setFields` 逐点逐球重建 AuxCoefficients。双球约 111 s、13 球 81² 网格约 364 s；大阵列先降低网格步数。绕过方式：补丁已把多极系数导出到 h5，用 `optimet_reconstruct.py` 在 Python 侧按解析 VSWF 任意截面/场点重建（无需 C++ 逐点落盘）。批量接口 `fields_batch` 向量化整幅截面，双球 zy 平面 9750 点约 0.48 s，比逐点循环快约 10.7 倍；基函数与总场均通过双球 h5 逐点自检。
- **金模型**：`GoldModel` 为内置 5 极点拟合；与其他简化 Drude-Lorentz 模型的峰位会有偏差。`relative` 模式只给单波长复 ε，光谱扫描时不随波长自动变。
- **截面**：`field` 模式不写截面；截面只在 `response` 扫描模式落 `.dat`。
- **Belos 警告可忽略**：配置时提示找不到 Belos/Trilinos 属未启用的非球形/并行分支，不阻断 `Configuring done`。

## 8. 许可与致谢

- 求解器上游：[OPTIMET/OPTIMET](https://github.com/OPTIMET/OPTIMET)，GPL-3.0，Copyright UCL。
- 第三方归属详见 [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)。
- 上游手册：<https://www.ee.ucl.ac.uk/~uceenp0/documents/OPTIMET-Manual.pdf>
