# 多极系数导出与 Python 场复刻规格（路线 B）

> 目标：让求解器把各球多极散射/内部系数与入射系数导出到 HDF5，Python 侧按同一套
> VSWF 形式在任意场点重建 E/H 场，绕开 C++ `setFields` 逐点重建的瓶颈。
> 本文所有结论均来自上游源码 `srcAna/`，附文件:行索引。

---

## 1. 现状数据流

- 求解器是独立 C++ 可执行文件，**无 Python 绑定**；命令行跑 `Optimet3D case.xml`，落 `*_FF.h5`。
- 现有 Python 后处理只读取 h5 里 C++ 已重建好的场网格（`Field_E/H` 三分量 real/imag + `ABS/abs`），
  不做任何 Mie/VSWF 物理计算。
- 多极系数在 C++ 内部解完后**不写盘**；本规格要把它们导出。

## 2. 系数容器（`Result.h:53-56`）

| 成员 | 含义 | 尺寸 |
|---|---|---|
| `scatter_coef` | FF 场外散射系数 | `2 · pMax · NO`，`Vector<complex<double>>` |
| `internal_coef` | FF 球内系数 | 同上 |
| `scatter_coef_SH` / `internal_coef_SH` | 二次谐波（本路线暂不导） | — |

- `pMax = nMax(nMax+2) = Tools::iteratorMax(nMax)`（`Simulation.cpp:326`）。
- `NO = geometry.objects.size()`。

### 系数布局（`Result.cpp:156-157`）

对球 `j`，段起点 `j · 2·pMax`：

- 前半 `[0, pMax)`：**M 通道**系数 `c1`
  `c1(j,p) = scatter_coef[j·2pMax + compound]`
- 后半 `[pMax, 2pMax)`：**N 通道**系数 `c2`
  `c2(j,p) = scatter_coef[pMax + j·2pMax + compound]`

## 3. 通道索引映射（`CompoundIterator.h:24-31`，`CompoundIterator.cpp:38-45,62`）

```
compound = n(n+1) - m - 1          # n ≥ 1，m ∈ [-n, n]
反解:  n = floor(sqrt(compound+1))
       m = -(compound+1) + n(n+1)
pMax = nMax(nMax+2)
```

遍历顺序：`n` 递增；同一 `n` 内 `m` 从 `+n` 递减到 `-n`。
首项 `compound=0 → (n=1, m=1)`。

## 4. 单点场重建公式（`Result.cpp` `getEHFields`）

### 4.1 场外点（`checkInner(R) < 0`，`Result.cpp:124-165`）

**入射场**（regular VSWF = `j_n`，波数 `waveK`）：

```
E_inc = Σ_p [ M_p(R)·dataIncAp[p] + N_p(R)·dataIncBp[p] ]
H_inc = Σ_p [ N_p(R)·dataIncAp[p] + M_p(R)·dataIncBp[p] ] · iZ
```

**散射场**（对每球 `j`，`Rrel = R - R_j`，radiative VSWF = `h_n^(1)`）：

```
E_sca = Σ_j Σ_p [ M_p(Rrel)·c1(j,p) + N_p(Rrel)·c2(j,p) ]
H_sca = Σ_j Σ_p [ N_p(Rrel)·c1(j,p) + M_p(Rrel)·c2(j,p) ] · iZ
```

总场 `E = E_inc + E_sca`，`H = H_inc + H_sca`。

- 波阻抗因子 `iZ = consCmi / sqrt(μ/ε) = -i / sqrt(μ/ε)`（`Result.cpp:113`）。
  注意此处 `μ, ε` 是**绝对**参数：`μ=μ0·μr`、`ε=ε0·εr`，故
  `sqrt(μ/ε) = η0·sqrt(μr/εr)`，真空波阻抗 `η0=sqrt(μ0/ε0)=μ0 c≈376.73 Ω`
  （`constants.cpp:20-22`）。导出的只有相对 `εr/μr`，Python 侧必须补回 `η0`，
  否则 `H` 场会偏大 `η0` 倍（实测约 376 倍）。
- **投影顺序（易错）**：C++ `AuxCoefficients.M(p)/N(p)` 内部已经过
  `Tools::toProjection(R, …)` 存为**笛卡尔**矢量（`AuxCoefficients.cpp:332-337`）。
  Python 复刻时 M/N 先在球坐标构造：入射场在全局球坐标叠加后用全局 `(θ,φ)` 投影一次；
  散射场必须**每个球各自在局部 `(θ_rel,φ_rel)` 投影成笛卡尔**，再累加到全局笛卡尔。
  不同球局部坐标系不同，不能把各球散射场放回同一个球坐标再统一投影。
- 入射系数 `dataIncAp / dataIncBp`，`Excitation` public 成员（`Excitation.h:43-44`），CompoundIterator 索引。

### 4.2 球内点（`intInd ≥ 0`，`Result.cpp:213-231`）

- 用 `internal_coef`；波数 `k0 · sqrt(ε_r μ_r)`，其中真空波数 `k0 = waveK / sqrt(ε_b μ_b)`，
  regular VSWF；
- 公式结构同上，M/N 与系数配对关系见 `Result.cpp:224-231`。

## 5. VSWF 实现要点（`AuxCoefficients.cpp`）

- 归一化 `dn[n] = sqrt((2n+1)/(4π·n(n+1)))`（`:36`）。
- Wigner `d^m_n(θ)` 递推 `VIGdVIG`（`:217-290`）：含 `(-1)^m`、`m<0` 对称、极点 `1e-6` 偏移防 NaN。
- 角向 `Cn`（`:54-82`）/ `Bn`（`:84-106`）三分量 `(rrr, the, phi)`。
- `Mn`（`:108-130`）：`dm·dn·exp(imφ)·j_n(kr)·Cn`，`dm=(-1)^m`。
- `Nn`（`:180-214`）：
  ```
  Nn = (1/kr)·dm·dn·exp(imφ)·[ n(n+1)·j_n·Pn + (kr·j_n' + j_n)·Bn ]
  ```
- 球贝塞尔类型：`regular=true → Bessel (j_n)`；`false → Hankel1 (h_n^(1))`（`:300`）。
- **通道从 `n=1` 起**：C++ 内层循环 `if (n != 0)` 显式跳过 `n=0`（`:329`）。
  Python 复刻时 `n` 起始应为 `max(1, |m|)`；若让 `n=0` 进入，`compound=-1` 会被
  Python 列表负索引解析成最后一个通道并覆盖，造成 `m=-nMax` 通道全零。
- `Nn` 的径向项 `n(n+1)·data·Pn` 只进 `rrr` 分量：`Pn.the=Pn.phi=0`（`:41-52`），
  不能把标量径向项广播到 θ/φ 分量。
- 分量最后经 `Tools::toProjection` 投影到输出坐标系（`:332-337`）。

### 5.1 球贝塞尔定义（`Bessel.h:119-130`）

- `data[n] = sqrt(π/(2z)) · J_{n+1/2}(z)`，即标准球贝塞尔 `j_n(z)`；汉克尔 `h_n^(1)=j_n+i y_n`。
- 导数递推 `ddata[n] = -data[n+1] + (n/z) data[n]`，即 `j_n'(z) = n/z·j_n(z) − j_{n+1}(z)`。
- Python 对应：`scipy.special.spherical_jn(n,z)` / `spherical_yn(n,z)`；导数用同一递推。

### 5.2 球坐标→笛卡尔投影（`Tools.cpp:277-288`）

VSWF 先在球坐标 `(E_r, E_θ, E_φ)` 构造，再 `toProjection` 转笛卡尔 `(E_x, E_y, E_z)`：

```
E_x = sinθ cosφ·E_r + cosθ cosφ·E_θ − sinφ·E_φ
E_y = sinθ sinφ·E_r + cosθ sinφ·E_θ + cosφ·E_φ
E_z = cosθ·E_r − sinθ·E_θ
```

## 5.3 实测导出值（双球 nmax=2, λ=568nm, 真空背景）

- `pMax = nMax(nMax+2) = 8`；`scatter_coef/internal_coef` 长度 `2·pMax·NO = 32`；`incident_Ap/Bp` 长度 8。
- `waveK = 1.1062e7 rad/m`（=2π/568nm，真空）；球心 `[0,0,0]`、`[0,0,210]` nm；半径 100nm。
- 金 `ε_r ≈ -7.084 + 2.108i`；背景 `ε_r=μ_r=1`。
- 坐标/半径导出单位 nm（内部 m ×1e9）；`waveK` 为 rad/m；Python 重建时场点先 nm→m 再与 `waveK` 组 `kr`。

## 6. 常数与单位（`constants.cpp`）

- `consPi`、`consC=299792458`、`consMu0=4π·1e-7`、`consEpsilon0=1/(μ0 c²)`、`consFrnmTom=1e-9`、`consCmi=-i`。
- `waveK = excitation->waveK`；`omega = c·wavenumber`；`lambda = 2π/k`（`Excitation.h:99-103`）。
- XML 长度单位 nm；源码内部乘 `consFrnmTom` 转 m（`Reader.cpp:668`）。

## 7. 导出 HDF5 schema（`_FF.h5` 新增 group `Coefficients`）

数据集均平铺在 `Coefficients/` 下；复数拆 `real`/`imag` 两个 `H5T_NATIVE_DOUBLE`
数据集（沿用 `OutputGrid.cpp:76-89,183-187` 范式）。

| 数据集 | 形状 | 说明 |
|---|---|---|
| `nMax` | 标量 | 多极截断阶数 |
| `NO` | 标量 | 球数 |
| `pMax` | 标量 | `nMax(nMax+2)` |
| `waveK/{real,imag}` | 标量 | 背景波数 rad/m |
| `lambda_nm` | 标量 | 入射波长 nm |
| `bground_eps_r/{real,imag}` | 标量 | 背景相对介电常数 |
| `bground_mu_r/{real,imag}` | 标量 | 背景相对磁导率 |
| `center_nm` | `(NO,3)` | 球心 x/y/z（nm） |
| `radius_nm` | `(NO,)` | 外接球半径 nm |
| `eps_r/{real,imag}` | `(NO,)` | 各球相对介电常数 |
| `mu_r/{real,imag}` | `(NO,)` | 各球相对磁导率 |
| `scatter_coef/{real,imag}` | `2·pMax·NO` | 散射系数，布局见 §2 |
| `internal_coef/{real,imag}` | `2·pMax·NO` | 球内系数 |
| `incident_Ap/{real,imag}` | `(pMax,)` | 入射 M 通道系数 |
| `incident_Bp/{real,imag}` | `(pMax,)` | 入射 N 通道系数 |

### 7.1 诊断组 `RefVSWF`（回归自检基准）

在固定场外参考点 `(ref_x_nm, ref_y_nm, ref_z_nm)` 上，C++ 各导出一组 regular 与
Hankel 的 M/N 笛卡尔三分量（扁平 `[3p+0]=x, [3p+1]=y, [3p+2]=z`），供 Python 复刻
逐通道比对：

| 数据集 | 形状 | 说明 |
|---|---|---|
| `ref_x_nm / ref_y_nm / ref_z_nm` | 标量 | 参考点坐标 nm |
| `M_reg / N_reg/{real,imag}` | `3·pMax` | regular（`j_n`）M/N |
| `M_han / N_han/{real,imag}` | `3·pMax` | radiative（`h_n^(1)`）M/N |

该组不参与场重建，仅用于 `postprocess/check_vswf_reference.py` 回归自检；
若二进制未含此诊断导出，自检脚本会提示跳过。

## 8. C++ 改动点（任务 #13）

- 位置：`Simulation.cpp::field_simulation`，`setFields`（`:360`）之后、`oFile_FF.close()`（`:367`）之前。
- 复用 `Output.outputFile`（`hid_t`，public，`Output.h:47`）直接 `H5Gcreate/H5Dcreate/H5Dwrite`。
- `Vector<complex<double>>` 为 Eigen 列主序（`Types.in.h:47`），`.data()` 取连续复数内存，再拆实虚部写盘。
- 几何来源：`run.geometry->objects[j].vR / radius / elmag.epsilon_r / elmag.mu_r`；背景 `run.geometry->bground`。
- 入射系数：`run.excitation->dataIncAp / dataIncBp / waveK`。
- 诊断组 `RefVSWF`：在固定场外参考点构造 regular 与 Hankel `AuxCoefficients`，
  把各通道 M/N 笛卡尔三分量写盘，供 Python 基函数回归自检（§7.1）。
- 本路线只导 FF；SH 分支暂不处理。
- 改动纳入 `patch/optimet_port.diff`（`patch -p1` 应用，见 `scripts/apply_patch.sh`）。

## 9. Python 复刻步骤（任务 #14、#15）

实现位于 `postprocess/`：

- `optimet_vswf.py`：通道索引、Wigner `d^m_n(θ)` 递推、球贝塞尔/汉克尔、M/N VSWF、
  球→笛卡尔投影。
- `optimet_reconstruct.py`：`CoefficientModel` 读 h5 系数，`field_at(x,y,z)` 重建单点
  E/H（入射全局投影；散射各球局部投影后笛卡尔累加；球内走 `internal_coef`）。

复刻要点：

1. 关联勒让德 / Wigner `d^m_n(θ)`：对齐 `VIGdVIG` 递推、`(-1)^m` 与 `m<0` 对称归一化。
2. 球贝塞尔 `j_n`、汉克尔 `h_n^(1)=j_n+i y_n`（`scipy.special.spherical_jn / spherical_yn`）。
3. M / N VSWF 归一化与分量严格对齐 §5；`n` 从 1 起，N 径向项只进 rrr。
4. 入射场用导出的 `dataIncAp/Bp`；散射项在各球局部系（`Rrel`），入射项在全局系；
   球内点走 `internal_coef`。
5. H 场 `iZ` 必须含真空波阻抗 `η0`（见 §4.1）。

## 10. 校验方案（任务 #16）

- **基函数级**：`postprocess/check_vswf_reference.py` 对比 h5 `RefVSWF` 与 Python
  regular/Hankel M/N，逐通道笛卡尔分量相对误差。双球算例实测 `max rel ≈ 1e-15`。
- **总场级**：`postprocess/check_reconstruction.py` 抽样网格逐点对比 Python 重建
  E/H 与 h5 `Field_E/Field_H`，分球内/球外统计。双球算例实测 E/H 中位相对误差 0，
  最大 `|E|` 相对误差 `1e-4`、`|H|` `2e-4`，复三分量相位一致。
- **单球**：Python 重建远场截面 vs 解析 Mie 效率因子；近场逐点对比 h5 `Field_E/ABS/abs`。
- 注意区分球内/球外点；极点（θ=0/π）按源码 `1e-6` 偏移处理。严格位于 z 轴（x=y=0）
  的点 φ 未定义，球坐标投影退化，仅模长可靠，分量方向需取邻近非轴点。

## 11. 源码位置索引

| 主题 | 文件:行 |
|---|---|
| 系数容器 | `srcAna/Result.h:53-56` |
| 单点重建 | `srcAna/Result.cpp:74-165`（场外）、`:213-231`（球内） |
| 系数布局 | `srcAna/Result.cpp:156-157` |
| 索引映射 | `srcAna/CompoundIterator.h:24-31`、`.cpp:38-45,62` |
| VSWF | `srcAna/AuxCoefficients.cpp:31-214,217-343` |
| 常数 | `srcAna/constants.cpp:19-30` |
| 入射系数 | `srcAna/Excitation.h:43-46,99-103` |
| 几何/材料 | `srcAna/Geometry.h:39-41`、`srcAna/Scatterer.h:96-101`、`srcAna/ElectroMagnetic.h:63-66` |
| 主流程/写盘 | `srcAna/Simulation.cpp:319-377`、`srcAna/OutputGrid.cpp:76-89,160-187`、`srcAna/Output.h:47` |
| 类型 | `srcAna/Types.in.h:35-52` |
