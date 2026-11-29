"""
plot_hex_cell.py
================
读取 7 球六边形晶胞的系数 h5，用批量接口 fields_batch 在切过球心的
y=0 截面重建电场，输出 |E/E0|^2 的线性与对数 turbo 云图（白色球轮廓）。

球几何直接取自 h5 的 center/radius，无需配套 XML；含计时与物理自检。

用法
----
    python plot_hex_cell.py HexCell_FF.h5 [--nx 181] [--nz 181]
                         [--xmin -70] [--xmax 70] [--zmin -65] [--zmax 65]
                         [--out prefix]
"""
from __future__ import annotations
import argparse
import os
import time

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.colors import LogNorm

from optimet_reconstruct import CoefficientModel


def add_spheres(ax, model):
    for j in range(model.NO):
        cx, cy, cz = model.center_nm[j]
        ax.add_patch(Circle((cx, cz), model.radius_nm[j], fill=False,
                            edgecolor="white", linewidth=1.4))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("h5")
    ap.add_argument("--nx", type=int, default=181)
    ap.add_argument("--nz", type=int, default=181)
    ap.add_argument("--xmin", type=float, default=-70.0)
    ap.add_argument("--xmax", type=float, default=70.0)
    ap.add_argument("--zmin", type=float, default=-65.0)
    ap.add_argument("--zmax", type=float, default=65.0)
    ap.add_argument("--out", default=None, help="输出前缀（默认用 h5 名）")
    args = ap.parse_args()

    model = CoefficientModel(args.h5)
    print(f"loaded: NO={model.NO}, nmax={model.nmax}, pmax={model.pmax}, "
          f"lambda={model.lambda_nm:.1f} nm")

    xs = np.linspace(args.xmin, args.xmax, args.nx)
    zs = np.linspace(args.zmin, args.zmax, args.nz)
    Xg, Zg = np.meshgrid(xs, zs, indexing="xy")
    # y 取极小偏移，避开严格 z 轴 phi 退化，视觉上仍是 y=0 平面
    Yg = np.full_like(Xg, 1e-4)
    xv, yv, zv = Xg.ravel(), Yg.ravel(), Zg.ravel()
    print(f"grid points: {xv.size}")

    t0 = time.perf_counter()
    E, H = model.fields_batch(xv, yv, zv)
    dt = time.perf_counter() - t0
    print(f"fields_batch: {dt:.3f} s ({xv.size/dt:,.0f} pts/s)")

    E2 = np.sum(np.abs(E) ** 2, axis=1).reshape(args.nz, args.nx)
    edge = np.concatenate([E2[0, :], E2[-1, :], E2[:, 0], E2[:, -1]])
    print(f"edge |E/E0|^2 median={np.median(edge):.4f} (近场含散射，略偏离1)")
    iz, ix = np.unravel_index(E2.argmax(), E2.shape)
    print(f"max |E/E0|^2 = {E2.max():.3f} at (x,z)=({xs[ix]:.1f}, {zs[iz]:.1f}) nm")

    base = args.out or os.path.splitext(args.h5)[0]
    out_lin, out_log = base + ".png", base + "_log.png"
    title = f"{model.NO}-sphere hexagonal cell  $\\lambda$={model.lambda_nm:.0f} nm"

    fig, ax = plt.subplots(figsize=(7.2, 6.4))
    im = ax.pcolormesh(xs, zs, E2, cmap="turbo", shading="gouraud",
                       vmin=0, vmax=np.percentile(E2, 99))
    add_spheres(ax, model)
    ax.set_aspect("equal")
    ax.set_xlabel("x (nm)"); ax.set_ylabel("z (nm)")
    ax.set_title(title + f"  (peak {E2.max():.1f})", fontsize=11)
    cb = fig.colorbar(im, ax=ax, shrink=0.88); cb.set_label(r"$|E/E_0|^2$")
    fig.savefig(out_lin, dpi=200, bbox_inches="tight"); plt.close(fig)
    print(f"saved: {out_lin}")

    fig, ax = plt.subplots(figsize=(7.2, 6.4))
    im = ax.pcolormesh(xs, zs, np.maximum(E2, 1e-3), cmap="turbo",
                       shading="gouraud", norm=LogNorm(vmin=0.1, vmax=E2.max()))
    add_spheres(ax, model)
    ax.set_aspect("equal")
    ax.set_xlabel("x (nm)"); ax.set_ylabel("z (nm)")
    ax.set_title(title + "  [log scale]", fontsize=11)
    cb = fig.colorbar(im, ax=ax, shrink=0.88); cb.set_label(r"$|E/E_0|^2$ (log)")
    fig.savefig(out_log, dpi=200, bbox_inches="tight"); plt.close(fig)
    print(f"saved: {out_log}")


if __name__ == "__main__":
    main()
