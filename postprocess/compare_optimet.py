"""
compare_optimet.py
==================
读取 OPTIMET response 扫描输出的吸收/散射截面 .dat，换算效率因子 Q 并打印峰位。

用法
----
    python compare_optimet.py <AbsorptionCS_FF.dat> <ScatteringCS_FF.dat> --radius 20
"""
import argparse
import numpy as np


def load(name):
    a = np.loadtxt(name)
    return a[:, 0] * 1e9, a[:, 1]  # wavelength m -> nm


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("abs_dat", help="AbsorptionCS_FF.dat")
    ap.add_argument("sca_dat", help="ScatteringCS_FF.dat")
    ap.add_argument("--radius", type=float, required=True, help="sphere radius (nm)")
    args = ap.parse_args()

    wl, abs_ = load(args.abs_dat)
    _, sca = load(args.sca_dat)
    ext = abs_ + sca

    r = args.radius * 1e-9
    geo = np.pi * r ** 2
    print(f"{'λ(nm)':>7} {'C_abs':>11} {'C_sca':>11} {'C_ext':>11} "
          f"{'Q_ext':>7} {'Q_abs':>7} {'Q_sca':>7}")
    for w, a, s, e in zip(wl, abs_, sca, ext):
        print(f"{w:7.0f} {a:11.3e} {s:11.3e} {e:11.3e} "
              f"{e/geo:7.3f} {a/geo:7.3f} {s/geo:7.3f}")
    i = np.argmax(ext)
    print(f"\npeak λ = {wl[i]:.0f} nm, Q_ext = {ext[i]/geo:.3f}")


if __name__ == "__main__":
    main()
