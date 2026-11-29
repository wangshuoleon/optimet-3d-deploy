"""
optimet_reconstruct.py
======================
基于 OPTIMET 导出的多极系数，在 Python 侧独立重建 E/H 场。

读取 ``*_FF.h5`` 中 ``Coefficients`` 组（见
docs/coefficient_export_spec.md），按上游 ``Result::getEHFields`` 同一套
VSWF 形式叠加入射场与各球散射场；球内点用内部系数重建。

坐标系 / 单位
--------------
- 场点接口用 **nm**（与 XML 网格一致）；内部算 ``kr`` 时转 m。
- 导出 ``waveK`` 为背景波数 rad/m；真空波数 ``k0 = waveK / sqrt(ε_b μ_b)``。
- 输出笛卡尔复三分量 ``(Ex, Ey, Ez)``，入射幅值归一化以求解器为准。

用法（库调用）
--------------
    from optimet_reconstruct import CoefficientModel
    model = CoefficientModel("TwoParticlesAu_FF.h5")
    E, H = model.field_at(x_nm, y_nm, z_nm)
"""

from __future__ import annotations

import math
import numpy as np
import h5py

from optimet_vswf import (compute_vswf, compute_vswf_batch, to_cartesian,
                          to_cartesian_batch)

NM_TO_M = 1e-9
_I = complex(0.0, -1.0)  # consCmi = -i

# SI 真空常数（对齐 constants.cpp:20-22），用于波阻抗中的 η0=√(μ0/ε0)=μ0 c。
_MU0 = 4.0 * np.pi * 1e-7
_C_LIGHT = 299792458.0
_EPS0 = 1.0 / (_MU0 * _C_LIGHT * _C_LIGHT)
_ETA0 = float(np.sqrt(_MU0 / _EPS0))  # ≈ 376.7303 Ω


def _cart_to_sph(x: float, y: float, z: float):
    r = math.hypot(math.hypot(x, y), z)
    if r < 1e-15:
        return 0.0, 0.0, 0.0
    theta = math.acos(np.clip(z / r, -1.0, 1.0))
    phi = math.atan2(y, x)
    return r, theta, phi


def _cart_to_sph_batch(R: np.ndarray):
    """R: (N,3) 笛卡尔；返回 r, theta, phi，各 (N,)。"""
    r = np.linalg.norm(R, axis=1)
    safe_r = np.where(r < 1e-15, 1.0, r)
    theta = np.arccos(np.clip(R[:, 2] / safe_r, -1.0, 1.0))
    phi = np.arctan2(R[:, 1], R[:, 0])
    theta = np.where(r < 1e-15, 0.0, theta)
    return r, theta, phi


def _sum_mn_batch(M: np.ndarray, N: np.ndarray, c1: np.ndarray,
                  c2: np.ndarray):
    """向量化系数叠加。M,N: (npts,pmax,3)；c1,c2: (pmax,)。返回 E,H (npts,3)。"""
    E = np.sum(M * c1[None, :, None] + N * c2[None, :, None], axis=1)
    H = np.sum(N * c1[None, :, None] + M * c2[None, :, None], axis=1)
    return E, H


class CoefficientModel:
    """从 h5 系数组构造的多极场重建模型。"""

    def __init__(self, h5_path: str):
        with h5py.File(h5_path, "r") as f:
            c = f["Coefficients"]
            self.nmax = int(round(c["nMax"][0]))
            self.NO = int(round(c["NO"][0]))
            self.pmax = int(round(c["pMax"][0]))
            self.waveK = complex(c["waveK/real"][0], c["waveK/imag"][0])
            self.lambda_nm = float(c["lambda_nm"][0])

            self.eps_b = complex(c["bground_eps_r/real"][0], c["bground_eps_r/imag"][0])
            self.mu_b = complex(c["bground_mu_r/real"][0], c["bground_mu_r/imag"][0])

            self.center_nm = c["center_nm"][()].reshape(self.NO, 3)
            self.radius_nm = c["radius_nm"][()]
            self.eps_r = self._read_complex(c, "eps_r")
            self.mu_r = self._read_complex(c, "mu_r")

            self.scatter = self._read_complex(c, "scatter_coef").reshape(self.NO, 2 * self.pmax)
            self.internal = self._read_complex(c, "internal_coef").reshape(self.NO, 2 * self.pmax)
            self.Ap = self._read_complex(c, "incident_Ap")
            self.Bp = self._read_complex(c, "incident_Bp")

        # 真空波数 k0 = waveK / sqrt(ε_b μ_b)
        self.k0 = self.waveK / np.sqrt(self.eps_b * self.mu_b)
        # 背景波阻抗因子 iZ = -i/η；η = η0·√(μr/εr)（Result.cpp:113，μ/ε 为绝对参数）。
        self.iZ_b = _I / (_ETA0 * np.sqrt(self.mu_b / self.eps_b))

    @staticmethod
    def _read_complex(grp, name: str) -> np.ndarray:
        re = grp[f"{name}/real"][()]
        im = grp[f"{name}/imag"][()]
        return re + 1j * im

    def _inside_sphere(self, x_nm: float, y_nm: float, z_nm: float):
        """返回球内球下标；场外返回 -1。"""
        for j in range(self.NO):
            dx = x_nm - self.center_nm[j, 0]
            dy = y_nm - self.center_nm[j, 1]
            dz = z_nm - self.center_nm[j, 2]
            if dx * dx + dy * dy + dz * dz <= self.radius_nm[j] ** 2:
                return j
        return -1

    # -- 单点场重建 ---------------------------------------------------------

    def _sum_mn(self, M, N, c1, c2):
        """E_sph = Σ M·c1 + N·c2；H_sph = Σ (N·c1 + M·c2)·iZ。"""
        E = np.zeros(3, dtype=complex)
        H = np.zeros(3, dtype=complex)
        for comp in range(self.pmax):
            E += M[comp] * c1[comp] + N[comp] * c2[comp]
            H += (N[comp] * c1[comp] + M[comp] * c2[comp])
        return E, H

    def field_at(self, x_nm: float, y_nm: float, z_nm: float):
        """重建单点 E/H，返回笛卡尔复三分量 ``(E, H)``。

        入射场在全局球坐标叠加后投影；散射场各球在**局部**球坐标叠加，
        先投影成局部笛卡尔再累加（不同球局部坐标系不同，不能在球坐标混加）。
        对齐 C++：``AuxCoefficients.M(p)/N(p)`` 内部已 ``toProjection`` 为笛卡尔。
        """
        inside = self._inside_sphere(x_nm, y_nm, z_nm)

        if inside >= 0:
            E, H = self._field_inside(inside, x_nm, y_nm, z_nm)
            return E, H

        R = np.array([x_nm, y_nm, z_nm]) * NM_TO_M

        # 入射场（全局坐标，正则 j_n）
        r_g, th_g, ph_g = _cart_to_sph(*R)
        M_inc, N_inc = compute_vswf(th_g, ph_g, self.waveK * r_g, True, self.nmax)
        E_inc, H_inc = self._sum_mn(M_inc, N_inc, self.Ap, self.Bp)
        E_cart = to_cartesian(th_g, ph_g, E_inc)
        H_cart = to_cartesian(th_g, ph_g, H_inc * self.iZ_b)

        # 散射场（各球局部坐标，汉克尔 h_n^(1)）：局部投影后笛卡尔累加
        for j in range(self.NO):
            Rj = self.center_nm[j] * NM_TO_M
            Rrel = R - Rj
            r_rel, th_rel, ph_rel = _cart_to_sph(*Rrel)
            if r_rel < 1e-15:
                continue
            M_j, N_j = compute_vswf(th_rel, ph_rel, self.waveK * r_rel, False, self.nmax)
            c1 = self.scatter[j, :self.pmax]
            c2 = self.scatter[j, self.pmax:]
            E_j, H_j = self._sum_mn(M_j, N_j, c1, c2)
            E_cart += to_cartesian(th_rel, ph_rel, E_j)
            H_cart += to_cartesian(th_rel, ph_rel, H_j * self.iZ_b)

        return E_cart, H_cart

    def _field_inside(self, j: int, x_nm: float, y_nm: float, z_nm: float):
        """球内点：内部系数 + 球内波数，正则 VSWF（Result.cpp:211-232）。"""
        R = np.array([x_nm, y_nm, z_nm]) * NM_TO_M
        Rj = self.center_nm[j] * NM_TO_M
        Rrel = R - Rj
        r_rel, th_rel, ph_rel = _cart_to_sph(*Rrel)

        k_in = self.k0 * np.sqrt(self.eps_r[j] * self.mu_r[j])
        M_in, N_in = compute_vswf(th_rel, ph_rel, k_in * r_rel, True, self.nmax)
        c1 = self.internal[j, :self.pmax]
        c2 = self.internal[j, self.pmax:]
        E_in, H_in = self._sum_mn(M_in, N_in, c1, c2)

        iZ_obj = _I / (_ETA0 * np.sqrt(self.mu_r[j] / self.eps_r[j]))
        E = to_cartesian(th_rel, ph_rel, E_in)
        H = to_cartesian(th_rel, ph_rel, H_in * iZ_obj)
        return E, H

    # -- 批量场重建 ---------------------------------------------------------

    def fields_batch(self, x_nm, y_nm, z_nm):
        """批量重建 N 个场点的 E/H。

        参数 ``x_nm, y_nm, z_nm`` 为等长数组（nm）；返回 ``E, H``，
        形状 (N,3) 笛卡尔复数。与逐点 :meth:`field_at` 同一套公式，
        结果应一致（见 check_reconstruction.py）。
        """
        x = np.asarray(x_nm, dtype=float)
        y = np.asarray(y_nm, dtype=float)
        z = np.asarray(z_nm, dtype=float)
        P_nm = np.stack([x, y, z], axis=1)          # nm，用于球内判定
        R = P_nm * NM_TO_M                          # m，用于场计算
        npts = x.shape[0]

        # 各点球内/球外标记（-1 为球外）
        inside = np.full(npts, -1, dtype=int)
        for j in range(self.NO):
            d = P_nm - self.center_nm[j]
            msk = np.sum(d * d, axis=1) <= self.radius_nm[j] ** 2
            inside[msk] = j

        # 球外总场：先对全部点算，球内点随后覆盖。
        r_g, th_g, ph_g = _cart_to_sph_batch(R)
        M_inc, N_inc = compute_vswf_batch(th_g, ph_g, self.waveK * r_g,
                                          True, self.nmax)
        E_inc, H_inc = _sum_mn_batch(M_inc, N_inc, self.Ap, self.Bp)
        E_cart = to_cartesian_batch(th_g, ph_g, E_inc)
        H_cart = to_cartesian_batch(th_g, ph_g, H_inc * self.iZ_b)

        for j in range(self.NO):
            Rj = self.center_nm[j] * NM_TO_M
            r_rel, th_rel, ph_rel = _cart_to_sph_batch(R - Rj)
            M_j, N_j = compute_vswf_batch(th_rel, ph_rel,
                                          self.waveK * r_rel,
                                          False, self.nmax)
            c1 = self.scatter[j, :self.pmax]
            c2 = self.scatter[j, self.pmax:]
            E_j, H_j = _sum_mn_batch(M_j, N_j, c1, c2)
            E_cart += to_cartesian_batch(th_rel, ph_rel, E_j)
            H_cart += to_cartesian_batch(th_rel, ph_rel, H_j * self.iZ_b)

        # 球内点覆盖：内部系数 + 球内波数，正则 VSWF。
        for j in range(self.NO):
            msk = inside == j
            if not np.any(msk):
                continue
            Rj = self.center_nm[j] * NM_TO_M
            r_rel, th_rel, ph_rel = _cart_to_sph_batch(R[msk] - Rj)
            k_in = self.k0 * np.sqrt(self.eps_r[j] * self.mu_r[j])
            M_in, N_in = compute_vswf_batch(th_rel, ph_rel,
                                            k_in * r_rel, True, self.nmax)
            c1 = self.internal[j, :self.pmax]
            c2 = self.internal[j, self.pmax:]
            E_in, H_in = _sum_mn_batch(M_in, N_in, c1, c2)
            iZ_obj = _I / (_ETA0 * np.sqrt(self.mu_r[j] / self.eps_r[j]))
            E_cart[msk] = to_cartesian_batch(th_rel, ph_rel, E_in)
            H_cart[msk] = to_cartesian_batch(th_rel, ph_rel, H_in * iZ_obj)

        return E_cart, H_cart
