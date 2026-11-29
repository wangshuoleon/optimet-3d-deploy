"""
optimet_fieldmap.py
===================
OPTIMET-3D 后处理：读取 .h5 场剖面，在指定平面绘制电场分布云图。

与 DDA 版 field_map.py 的区别
-----------------------------
- 场数据来自 OPTIMET 多重散射求解器的 HDF5 输出（解析 Mie 多极展开）。
- HDF5 结构（Field_E）：
    ABS/abs            : |E| 三分量模长，shape (nx, ny, nz)
    X|Y|Z/{real,imag}  : 笛卡尔复分量
- 坐标轴顺序 (X, Y, Z)；网格范围/步数与球几何从配套 XML 重建。

用法
----
    python optimet_fieldmap.py <case.h5> <case.xml> [--quantity intensity]
"""

from __future__ import annotations
import os
import sys
import argparse
import xml.etree.ElementTree as ET

import numpy as np
import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import rcParams
from matplotlib.patches import Circle

rcParams["font.family"] = "DejaVu Sans"
rcParams["font.size"] = 12
rcParams["axes.linewidth"] = 1.2

OUT = os.path.dirname(os.path.abspath(__file__))


def _grid_axis(node, tag):
    """Read <x|y|z min= max= steps=> from a grid element."""
    el = node.find(tag)
    lo = float(el.attrib["min"])
    hi = float(el.attrib["max"])
    n = int(el.attrib["steps"])
    return np.linspace(lo, hi, n)


def parse_xml(xml_path: str):
    """Return (axes dict {x,y,z}, spheres list of (cx, cy, cz, r))."""
    # OPTIMET XML has several sibling top-level elements; wrap in a virtual root.
    with open(xml_path, "r", encoding="utf-8") as fh:
        text = fh.read()
    root = ET.fromstring(f"<root>{text}</root>")

    axes = None
    grid = root.find(".//output/grid")
    if grid is not None:
        axes = {t: _grid_axis(grid, t) for t in ("x", "y", "z")}

    spheres = []
    for obj in root.findall(".//geometry/object"):
        if obj.attrib.get("type") != "sphere":
            continue
        cart = obj.find("cartesian")
        prop = obj.find("properties")
        cx = float(cart.attrib["x"])
        cy = float(cart.attrib["y"])
        cz = float(cart.attrib["z"])
        r = float(prop.attrib["radius"])
        spheres.append((cx, cy, cz, r))

    return axes, spheres


def load_field(h5_path: str, component: str = "E"):
    """Load |field| magnitude array shape (nx, ny, nz) from HDF5."""
    f = h5py.File(h5_path, "r")
    grp = f[f"Field_{component}"]
    abs_arr = grp["ABS/abs"][()]
    f.close()
    return abs_arr


def plot_slice(h5_path: str, xml_path: str, out_name: str | None = None,
               quantity: str = "intensity", plane: str = "xz",
               vmax_pct: float = 95.0, y_index: int | None = None):
    """
    Plot a 2D field slice from an OPTIMET HDF5 output.

    Parameters
    ----------
    quantity : "intensity" -> |E/E0|^2 ; "amplitude" -> |E/E0|
    plane    : "xz" (default; OPTIMET examples output an xz cut)
    """
    axes, spheres = parse_xml(xml_path)
    abs_arr = load_field(h5_path, "E")  # |E|, incident E0 = 1

    if axes is None:
        # fall back to index axes if XML lacks a grid
        nx, ny, nz = abs_arr.shape
        axes = {"x": np.arange(nx), "y": np.arange(ny), "z": np.arange(nz)}

    x = axes["x"]
    z = axes["z"]
    ny = abs_arr.shape[1]
    iy = ny // 2 if y_index is None else y_index

    slice_abs = abs_arr[:, iy, :]  # shape (nx, nz)

    if quantity == "intensity":
        field = slice_abs ** 2
        cb_label = r"$|E/E_0|^2$"
    else:
        field = slice_abs
        cb_label = r"$|E/E_0|$"

    fig, ax = plt.subplots(figsize=(7, 6))
    vmax = max(np.percentile(field, vmax_pct), 1.0)
    im = ax.pcolormesh(x, z, field.T, cmap="turbo",
                       shading="gouraud", vmin=0, vmax=vmax)

    # sphere outlines: project onto the plotting plane
    for cx, cy, cz, r in spheres:
        circ = Circle((cx, cz), r, fill=False, edgecolor="white", linewidth=1.5)
        ax.add_patch(circ)

    ax.set_aspect("equal")
    ax.set_xlabel("x (nm)")
    ax.set_ylabel("z (nm)")
    ax.set_title(os.path.splitext(os.path.basename(h5_path))[0], fontsize=12)
    cb = fig.colorbar(im, ax=ax, shrink=0.85)
    cb.set_label(cb_label, fontsize=12)

    if out_name is None:
        out_name = os.path.splitext(os.path.basename(h5_path))[0] + "_fieldmap"
    out = os.path.join(OUT, f"{out_name}.png")
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"saved: {out}")
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("h5")
    ap.add_argument("xml")
    ap.add_argument("--out", default=None)
    ap.add_argument("--quantity", choices=["intensity", "amplitude"],
                    default="intensity")
    ap.add_argument("--y-index", type=int, default=None)
    args = ap.parse_args()
    plot_slice(args.h5, args.xml, out_name=args.out, quantity=args.quantity,
               y_index=args.y_index)
