"""绘制 OPTIMET 扫描截面的效率因子光谱 Q_ext/Q_abs/Q_sca。

用法:
    python plot_optimet_spectrum.py <AbsorptionCS_FF.dat> <ScatteringCS_FF.dat> \
        --radius 20 [--out spectrum.png] [--title "..."]
"""
import argparse
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def load(name):
    a = np.loadtxt(name)
    return a[:, 0] * 1e9, a[:, 1]  # wavelength m -> nm


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("abs_dat")
    ap.add_argument("sca_dat")
    ap.add_argument("--radius", type=float, required=True, help="sphere radius (nm)")
    ap.add_argument("--out", default=None)
    ap.add_argument("--title", default="OPTIMET-3D: Au sphere, GoldModel")
    args = ap.parse_args()

    wl, abs_ = load(args.abs_dat)
    _, sca = load(args.sca_dat)
    ext = abs_ + sca

    r = args.radius * 1e-9
    geo = np.pi * r ** 2

    fig, ax = plt.subplots(figsize=(7, 5))
    ax.plot(wl, ext / geo, "-o", label=r"$Q_{ext}$", color="#b22222")
    ax.plot(wl, abs_ / geo, "-s", label=r"$Q_{abs}$", color="#1f77b4")
    ax.plot(wl, sca / geo, "-^", label=r"$Q_{sca}$", color="#2ca02c")
    ax.set_xlabel("wavelength (nm)")
    ax.set_ylabel("efficiency factor")
    ax.set_title(args.title)
    ax.legend()
    ax.grid(alpha=0.3)

    out = args.out or "optimet_spectrum.png"
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("saved:", out)


if __name__ == "__main__":
    main()
