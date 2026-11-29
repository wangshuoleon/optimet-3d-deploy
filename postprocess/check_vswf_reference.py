"""
check_vswf_reference.py
=======================
回归自检：把 Python 复刻的 VSWF 与求解器在固定参考点导出的基函数逐项对比。

前提：h5 的 ``Coefficients/RefVSWF`` 组存在（打过系数导出补丁的求解器才会写；
见 docs/coefficient_export_spec.md）。若该组缺失，说明二进制未含诊断导出，
本检查无法运行——不影响正常场重建。

用法
----
    python check_vswf_reference.py <Case_FF.h5>
"""
from __future__ import annotations

import argparse
import math

import numpy as np
import h5py

from optimet_vswf import compute_vswf, compound_to_nm, to_cartesian


def _read_complex(grp, name):
    return grp[f"{name}/real"][()] + 1j * grp[f"{name}/imag"][()]


def _compare(label, ref_arr, py_list, pmax):
    worst = []
    for p in range(pmax):
        n, m = compound_to_nm(p)
        diff = np.abs(ref_arr[p] - py_list[p])
        scale = np.maximum(np.abs(ref_arr[p]), 1e-12)
        rel = float(np.max(diff / scale))
        worst.append((rel, p, n, m))
    worst.sort(key=lambda t: -t[0])
    print(f"  {label:8s} max rel err = {worst[0][0]:.3e}")
    for rel, p, n, m in worst[:3]:
        if rel > 1e-6:
            print(f"      worst comp={p} n={n} m={m:+d} rel={rel:.3e}")
    return worst[0][0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("h5", help="OPTIMET *_FF.h5 with Coefficients/RefVSWF")
    args = ap.parse_args()

    f = h5py.File(args.h5, "r")
    if "Coefficients/RefVSWF" not in f:
        print("h5 中无 Coefficients/RefVSWF 组：当前二进制未导出参考基函数，跳过。")
        f.close()
        return

    c = f["Coefficients"]
    ref = c["RefVSWF"]
    nmax = int(round(c["nMax"][0]))
    pmax = int(round(c["pMax"][0]))
    waveK = complex(c["waveK/real"][0], c["waveK/imag"][0])

    rx = ref["ref_x_nm"][0] * 1e-9
    ry = ref["ref_y_nm"][0] * 1e-9
    rz = ref["ref_z_nm"][0] * 1e-9
    r = math.hypot(math.hypot(rx, ry), rz)
    th = math.acos(np.clip(rz / r, -1, 1))
    ph = math.atan2(ry, rx)

    Mref = _read_complex(ref, "M_reg").reshape(pmax, 3)
    Nref = _read_complex(ref, "N_reg").reshape(pmax, 3)
    MrefH = _read_complex(ref, "M_han").reshape(pmax, 3)
    NrefH = _read_complex(ref, "N_han").reshape(pmax, 3)

    print(f"reference point = ({rx*1e9:.0f}, {ry*1e9:.0f}, {rz*1e9:.0f}) nm, "
          f"theta={math.degrees(th):.2f} deg, phi={math.degrees(ph):.2f} deg")

    Mpy, Npy = compute_vswf(th, ph, waveK * r, True, nmax)
    Mpy = [to_cartesian(th, ph, v) for v in Mpy]
    Npy = [to_cartesian(th, ph, v) for v in Npy]
    Mh, Nh = compute_vswf(th, ph, waveK * r, False, nmax)
    Mh = [to_cartesian(th, ph, v) for v in Mh]
    Nh = [to_cartesian(th, ph, v) for v in Nh]

    err = [
        _compare("M_reg", Mref, Mpy, pmax),
        _compare("N_reg", Nref, Npy, pmax),
        _compare("M_han", MrefH, Mh, pmax),
        _compare("N_han", NrefH, Nh, pmax),
    ]
    f.close()

    if max(err) < 1e-6:
        print("\nVSWF 自检通过：Python 基函数与 C++ 参考一致。")
    else:
        print("\nVSWF 自检未通过：存在大于 1e-6 的通道偏差。")


if __name__ == "__main__":
    main()
