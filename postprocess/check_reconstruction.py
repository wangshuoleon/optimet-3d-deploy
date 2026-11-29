"""
check_reconstruction.py
=======================
回归自检：用导出的多极系数在 Python 侧重建 E/H 场，与 h5 中 C++ 落盘场
逐点对比，分球内/球外统计相对误差。

用法
----
    python check_reconstruction.py <Case_FF.h5> <Case.xml> [--stride 2]
"""
from __future__ import annotations

import argparse
import xml.etree.ElementTree as ET

import numpy as np
import h5py

from optimet_reconstruct import CoefficientModel


def _grid_axis(node, tag):
    el = node.find(tag)
    return np.linspace(float(el.attrib["min"]), float(el.attrib["max"]),
                       int(el.attrib["steps"]))


def _stats(rel):
    rel = np.asarray(rel)
    if len(rel) == 0:
        return "n=0"
    return (f"n={len(rel)} median={np.median(rel):.4f} "
            f"mean={rel.mean():.4f} max={rel.max():.4f}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("h5", help="OPTIMET *_FF.h5 with Coefficients group")
    ap.add_argument("xml", help="matching OPTIMET case XML")
    ap.add_argument("--stride", type=int, default=2, help="网格抽样步长")
    args = ap.parse_args()

    with open(args.xml, encoding="utf-8") as fh:
        root = ET.fromstring(f"<root>{fh.read()}</root>")
    grid = root.find(".//output/grid")
    xax = _grid_axis(grid, "x")
    yax = _grid_axis(grid, "y")
    zax = _grid_axis(grid, "z")

    model = CoefficientModel(args.h5)
    f = h5py.File(args.h5, "r")

    absE = f["Field_E/ABS/abs"][()]
    absH = f["Field_H/ABS/abs"][()]

    buckets = {"E": {"in": [], "out": []}, "H": {"in": [], "out": []}}
    worst = []

    for ix in range(0, len(xax), args.stride):
        for iy in range(0, len(yax), max(1, len(yax) // 2)):
            for iz in range(0, len(zax), args.stride):
                x, y, z = xax[ix], yax[iy], zax[iz]
                E, H = model.field_at(float(x), float(y), float(z))
                inside = model._inside_sphere(float(x), float(y), float(z)) >= 0
                tag = "in" if inside else "out"

                e_py = float(np.linalg.norm(E))
                e_h5 = float(absE[ix, iy, iz])
                rE = abs(e_py - e_h5) / max(e_h5, 1e-6)
                buckets["E"][tag].append(rE)

                h_py = float(np.linalg.norm(H))
                h_h5 = float(absH[ix, iy, iz])
                rH = abs(h_py - h_h5) / max(h_h5, 1e-6)
                buckets["H"][tag].append(rH)

                worst.append((max(rE, rH), x, z, e_h5, e_py, inside))

    for qty in ("E", "H"):
        print(f"\n[{qty} field]")
        print(f"  outside: {_stats(buckets[qty]['out'])}")
        print(f"  inside : {_stats(buckets[qty]['in'])}")

    worst.sort(key=lambda t: -t[0])
    print("\nworst 6 points (x, z, |E|_h5, |E|_py, rel, inside):")
    for rel, x, z, e_h5, e_py, ins in worst[:6]:
        print(f"  x={x:7.1f} z={z:7.1f} h5={e_h5:.4f} py={e_py:.4f} "
              f"rel={rel:.3f} in={ins}")

    f.close()
    e_out = max(np.median(buckets["E"]["out"]), np.median(buckets["E"]["in"]))
    h_out = max(np.median(buckets["H"]["out"]), np.median(buckets["H"]["in"]))
    if e_out < 1e-3 and h_out < 1e-3:
        print("\n重建自检通过：E/H 中位相对误差均小于 1e-3。")
    else:
        print("\n重建自检提示：存在大于 1e-3 的中位偏差，请检查系数/网格。")


if __name__ == "__main__":
    main()
