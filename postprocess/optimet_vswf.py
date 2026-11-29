"""
optimet_vswf.py
================
OPTIMET-3D 矢量球面波函数（VSWF）Python 复刻，对照上游
``srcAna/AuxCoefficients.cpp``、``Bessel.h``、``Tools.cpp``。

用途：读取求解器导出的多极系数（见 docs/coefficient_export_spec.md）后，
在任意场点独立重建 E/H 场。本模块不链接求解器，纯 numpy/scipy 实现。

坐标系与归一化均与上游逐一对齐；校验以双球 h5 落盘场为准（任务 #16）。

约定
----
- 球坐标分量顺序 ``(rrr, the, phi)``；投影后笛卡尔 ``(x, y, z)``。
- ``regular=True``  用正则球贝塞尔 ``j_n``（入射场 / 球内场）；
  ``regular=False`` 用第一类球汉克尔 ``h_n^(1)``（散射场）。
- 通道索引 compound = n(n+1) - m - 1，n≥1，m∈[-n,n]。
"""

from __future__ import annotations

import math
import numpy as np

from scipy.special import spherical_jn, spherical_yn

PI = np.pi

# 上游 BESSEL_TYPE 枚举（Bessel.h:35）
BESSEL = 0
HANKEL1 = 1


# ---------------------------------------------------------------------------
# 通道索引映射（CompoundIterator.h:24-31, .cpp:38-45,62）
# ---------------------------------------------------------------------------

def iterator_max(nmax: int) -> int:
    """pMax = nMax(nMax+2)，通道总数。"""
    return nmax * (nmax + 2)


def compound_to_nm(compound: int):
    """compound -> (n, m)。反解见 CompoundIterator.cpp:43-44。"""
    n = int(math.floor(math.sqrt(compound + 1)))
    m = -(compound + 1) + n * (n + 1)
    return n, m


def nm_to_compound(n: int, m: int) -> int:
    """(n, m) -> compound。"""
    return n * (n + 1) - m - 1


# ---------------------------------------------------------------------------
# 球贝塞尔 / 球汉克尔（Bessel.h:119-130）
# ---------------------------------------------------------------------------

def _sph_bessel(kind: int, z: complex, nmax: int):
    """返回 ``(data[0..nmax], ddata[0..nmax])``。

    data 为球贝塞尔 j_n 或球汉克尔 h_n^(1)；
    导数递推 ``ddata[n] = -data[n+1] + (n/z) data[n]``。
    """
    n = np.arange(nmax + 1)
    z = complex(z)

    if abs(z.real) < 1e-12 and abs(z.imag) < 1e-12:
        data = np.zeros(nmax + 1, dtype=complex)
        ddata = np.zeros(nmax + 1, dtype=complex)
        if kind == BESSEL:
            data[0] = 1.0
        return data, ddata

    jn = spherical_jn(n, z)
    if kind == BESSEL:
        data = jn.astype(complex)
        data1 = spherical_jn(n + 1, z).astype(complex)
    else:
        yn = spherical_yn(n, z)
        data = jn + 1j * yn
        data1 = spherical_jn(n + 1, z) + 1j * spherical_yn(n + 1, z)

    ddata = -data1 + (n / z) * data
    return data, ddata


# ---------------------------------------------------------------------------
# Wigner d 函数递推（AuxCoefficients.cpp:217-290 VIGdVIG）
# ---------------------------------------------------------------------------

def _wigner_d(nmax: int, m: int, theta: float):
    """返回 ``(W[0..nmax], dW[0..nmax])``，d^m_n(θ) 及其对 θ 导数。"""
    neg = m < 0
    mab = abs(m)

    vig_the = (PI - theta) if neg else theta
    if abs(theta) < 1e-10 or abs(theta - PI) < 1e-10:
        vig_the = vig_the + 1e-6  # 极点防 NaN，对齐上游 :228
    x = math.cos(vig_the)
    sin_t = math.sin(vig_the)

    W = np.zeros(nmax + 1)
    dW = np.zeros(nmax + 1)

    if mab == 0:
        W[0] = 1.0
    else:
        W[mab] = (2.0 ** (-mab)
                  * math.sqrt(math.factorial(2 * mab)) / math.factorial(mab)
                  * (1.0 - x) ** (mab / 2.0)
                  * (1.0 + x) ** (mab / 2.0))

    s = mab
    if mab == 0 and nmax > 0:
        W[1] = x * W[0]
        s = 1

    for k in range(s, nmax):
        W[k + 1] = ((2 * k + 1) * x * W[k]
                    - math.sqrt(k * k - mab * mab) * W[k - 1]) \
                   / math.sqrt((k + 1) * (k + 1) - mab * mab)
        dW[k] = ((k * math.sqrt((k + 1) ** 2 - mab * mab) * W[k + 1]) / (2 * k + 1)
                 - ((k + 1) * math.sqrt(k * k * (k * k - mab * mab)) * W[k - 1])
                   / (k * (2 * k + 1))) / sin_t

    if nmax > 0:
        wn = ((2 * nmax + 1) * x * W[nmax]
              - math.sqrt(nmax * nmax - mab * mab) * W[nmax - 1]) \
             / math.sqrt((nmax + 1) ** 2 - mab * mab)
        dW[nmax] = ((nmax * math.sqrt((nmax + 1) ** 2 - mab * mab) * wn) / (2 * nmax + 1)
                    - ((nmax + 1) * math.sqrt(nmax ** 2 * (nmax ** 2 - mab * mab))
                       * W[nmax - 1]) / (nmax * (2 * nmax + 1))) / sin_t

    if neg:
        # 上游 :283-286：c = 1/(-1)^i；W *= c，dW *= -c
        for i in range(nmax + 1):
            c = 1.0 / ((-1.0) ** i)
            W[i] *= c
            dW[i] *= -c

    return W, dW


def _dn_symbol(nmax: int):
    """dn[n] = sqrt((2n+1)/(4π n(n+1)))，AuxCoefficients.cpp:36。"""
    dn = np.zeros(nmax + 1)
    for i in range(1, nmax + 1):
        dn[i] = math.sqrt((2.0 * i + 1.0) / (4.0 * PI * i * (i + 1)))
    return dn


# ---------------------------------------------------------------------------
# 单个 (n, m) 通道的 M / N 球坐标分量
# ---------------------------------------------------------------------------

def _angular_CB(m, theta, W, dW):
    """构造 Cn / Bn 角向分量（AuxCoefficients.cpp:54-106）。

    返回 (Cn, Bn)，每个为形状 (nmax+1, 3) 的复数数组，分量 (r, θ, φ)。
    """
    nmax = len(W) - 1
    Cn = np.zeros((nmax + 1, 3), dtype=complex)
    Bn = np.zeros((nmax + 1, 3), dtype=complex)

    sin_t = math.sin(theta)
    near_pole = abs(theta) < 1e-10 or abs(theta - PI) < 1e-10

    for i in range(nmax + 1):
        if m == 0:
            A = 0.0
        elif near_pole:
            A = m / math.cos(theta) * dW[i]
        else:
            A = m / sin_t * W[i]

        # Cn: r=0, θ=iA, φ=-dW
        Cn[i, 1] = 1j * A
        Cn[i, 2] = -dW[i]
        # Bn: r=0, θ=dW, φ=iA
        Bn[i, 1] = dW[i]
        Bn[i, 2] = 1j * A

    return Cn, Bn


def compute_vswf(theta: float, phi: float, kr: complex, regular: bool,
                 nmax: int):
    """计算给定点（相对某球心的球坐标 θ,φ；kr = waveK·r）的全部通道 M/N。

    返回
    ----
    M, N : list[np.ndarray]
        长度 pMax，每项形状 (3,) 复数，球坐标分量 ``(r, θ, φ)``，
        按 compound 索引对齐上游 ``_M[p] / _N[p]``。
    """
    kind = BESSEL if regular else HANKEL1
    data, ddata = _sph_bessel(kind, kr, nmax)
    dn = _dn_symbol(nmax)
    pmax = iterator_max(nmax)

    M = [np.zeros(3, dtype=complex) for _ in range(pmax)]
    N = [np.zeros(3, dtype=complex) for _ in range(pmax)]

    # 按 m 分组：同一 m 的 Wigner/Cn/Bn/Pn 只算一次
    for m in range(-nmax, nmax + 1):
        W, dW = _wigner_d(nmax, m, theta)
        Cn, Bn = _angular_CB(m, theta, W, dW)

        dm = (-1.0) ** m
        exp_imphi = complex(math.cos(m * phi), math.sin(m * phi))

        # C++ :328-329 显式跳过 n=0（VSWF 从 n=1 起）；m=0 时起始 n=1。
        for n in range(max(1, abs(m)), nmax + 1):
            comp = nm_to_compound(n, m)

            # Mn = dm·dn·exp(imφ)·data·Cn（:121-127）
            c_mn = dm * dn[n] * exp_imphi
            M[comp] = c_mn * data[n] * Cn[n]

            # Nn = (1/kr)·dm·dn·exp(imφ)·[n(n+1) data Pn + (kr ddata+data) Bn]（:199-210）
            # 注意 Pn.the = Pn.phi = 0（:41-52），径向 n(n+1)data·Pn 只进 rrr 分量。
            if abs(kr) > 1e-12:
                common = dm * dn[n] * exp_imphi / kr
                radial_r = n * (n + 1) * data[n] * W[n]
                tang = (kr * ddata[n] + data[n]) * Bn[n]
                N_comp = common * tang
                N_comp[0] += common * radial_r
                N[comp] = N_comp
            else:
                N[comp] = np.zeros(3, dtype=complex)

    return M, N


def to_cartesian(theta: float, phi: float, e_sph: np.ndarray) -> np.ndarray:
    """球坐标分量 -> 笛卡尔 (x,y,z)，对齐 Tools.cpp:277-288。"""
    sr, cr = math.sin(theta), math.cos(theta)
    sp, cp = math.sin(phi), math.cos(phi)
    er, et, ep = e_sph
    ex = sr * cp * er + cr * cp * et - sp * ep
    ey = sr * sp * er + cr * sp * et + cp * ep
    ez = cr * er - sr * et
    return np.array([ex, ey, ez], dtype=complex)
