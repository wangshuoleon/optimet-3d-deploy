"""
gen_hex_cell.py
===============
生成 7 球六边形晶胞（中心 1 + 周围 6）的 OPTIMET-3D XML，
默认水背景金球、490 nm，参数与 gen_cluster_xml.py 的 13 球算例一致。

C++ 落盘网格刻意设小（路线 B 用 plot_hex_cell.py / fields_batch 自建精细
场，不依赖该网格）；多极系数完整导出，与网格无关。

用法
----
    python gen_hex_cell.py [--out HexCell.xml] [--radius 15] [--spacing 35]
                           [--wavelength 490] [--nmax 4]
"""
from __future__ import annotations
import argparse
import os
import numpy as np


def build_hex_cell(spacing_nm: float):
    """7-sphere hexagonal cell lying in the xz plane (y=0)."""
    a = spacing_nm
    centers = [(0.0, 0.0, 0.0)]  # 中心球
    for k in range(6):
        ang = np.deg2rad(k * 60.0)
        centers.append((a * np.cos(ang), 0.0, a * np.sin(ang)))
    return np.array(centers)


def write_xml(centers, radius_nm, wavelength_nm, nmax, path,
              eps_bg=1.7689):
    L = []
    L.append('<simulation>')
    L.append(f'  <harmonics nmax="{nmax}" />')
    L.append('  <ACA compression="no" />')
    L.append('</simulation>')
    L.append('<source type="planewave">')
    L.append(f'  <wavelength value="{wavelength_nm}" />')
    L.append('  <propagation theta="90.0" phi="0.0" />')
    L.append('  <polarization Etheta.real="1.0" Etheta.imag="0.0" '
             'Ephi.real="0.0" Ephi.imag="0.0" />')
    L.append('  <SHsources condition="no" />')
    L.append('</source>')
    L.append('<geometry>')
    L.append('  <background type="relative">')
    L.append(f'    <epsilon value.real="{eps_bg:.4f}" value.imag="0.0" />')
    L.append('    <mu value.real="1.0" value.imag="0.0" />')
    L.append('  </background>')
    for x, y, z in centers:
        L.append('  <object type="sphere">')
        L.append(f'    <cartesian x="{x:.3f}" y="{y:.3f}" z="{z:.3f}" />')
        L.append(f'    <properties radius="{radius_nm:.3f}" />')
        L.append('    <epsilon type="GoldModel">')
        L.append('      <parameters a.real="1.0" a.imag="0.0" '
                 'b.real="-1.0" b.imag="0.0" d.real="1.0" d.imag="0.0" />')
        L.append('    </epsilon>')
        L.append('    <mu type="relative" value.real="1.0" value.imag="0.0" />')
        L.append('  </object>')
    L.append('</geometry>')
    # 小网格：仅让 setFields 跑通，系数导出与网格无关
    L.append('<output type="field">')
    L.append('  <grid type="cartesian">')
    L.append('    <x min="-5.0" max="5.0" steps="3" />')
    L.append('    <y min="-0.1" max="0.1" steps="2" />')
    L.append('    <z min="-5.0" max="5.0" steps="3" />')
    L.append('  </grid>')
    L.append('</output>')
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")
    print(f"wrote {path}: {len(centers)} spheres, r={radius_nm} nm, "
          f"spacing={centers[1, 0]:.1f} nm, lambda={wavelength_nm} nm")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="HexCell.xml")
    ap.add_argument("--radius", type=float, default=15.0)
    ap.add_argument("--spacing", type=float, default=35.0)
    ap.add_argument("--wavelength", type=float, default=490.0)
    ap.add_argument("--nmax", type=int, default=4)
    args = ap.parse_args()

    centers = build_hex_cell(args.spacing)
    out = os.path.abspath(args.out)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    write_xml(centers, args.radius, args.wavelength, args.nmax, out)
