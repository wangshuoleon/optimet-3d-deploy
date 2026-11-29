"""
gen_cluster_xml.py
==================
从六边形密排几何生成 OPTIMET-3D 阵列 XML（水背景金球，场剖面输出）。

用法
----
    python gen_cluster_xml.py [--out path.xml] [--radius 15] [--spacing 35]
                              [--wavelength 490] [--nmax 4]
"""
from __future__ import annotations
import argparse
import os
import numpy as np


def build_hex_cluster(radius_nm: float, spacing_nm: float):
    """13-sphere hexagonal close-packed cluster, lying in the xz plane."""
    a = spacing_nm
    dy = a * np.sqrt(3.0) / 2.0
    rows = [
        ( 2*dy, [0.0]),
        ( 1*dy, [-a, 0.0, a]),
        ( 0.0,  [-1.5*a, -0.5*a, 0.5*a, 1.5*a]),
        (-1*dy, [-1.5*a, -0.5*a, 0.5*a, 1.5*a]),
        (-2*dy, [0.0]),
    ]
    centers = []
    for z, xs in rows:
        for x in xs:
            centers.append((x, 0.0, z))
    return np.array(centers), radius_nm


def write_xml(centers, radius_nm, wavelength_nm, nmax, path,
              eps_bg=1.7689, grid_pad=18.0):
    xs = centers[:, 0]
    zs = centers[:, 2]
    xlo, xhi = xs.min()-grid_pad, xs.max()+grid_pad
    zlo, zhi = zs.min()-grid_pad, zs.max()+grid_pad
    nx = nz = 81

    lines = []
    lines.append('<simulation>')
    lines.append(f'  <harmonics nmax="{nmax}" />')
    lines.append('  <ACA compression="no" />')
    lines.append('</simulation>')
    lines.append('<source type="planewave">')
    lines.append(f'  <wavelength value="{wavelength_nm}" />')
    lines.append('  <propagation theta="90.0" phi="0.0" />')
    lines.append('  <polarization Etheta.real="1.0" Etheta.imag="0.0" '
                 'Ephi.real="0.0" Ephi.imag="0.0" />')
    lines.append('  <SHsources condition="no" />')
    lines.append('</source>')
    lines.append('<geometry>')
    lines.append('  <background type="relative">')
    lines.append(f'    <epsilon value.real="{eps_bg:.4f}" value.imag="0.0" />')
    lines.append('    <mu value.real="1.0" value.imag="0.0" />')
    lines.append('  </background>')
    for x, y, z in centers:
        lines.append('  <object type="sphere">')
        lines.append(f'    <cartesian x="{x:.3f}" y="{y:.3f}" z="{z:.3f}" />')
        lines.append(f'    <properties radius="{radius_nm:.3f}" />')
        lines.append('    <epsilon type="GoldModel">')
        lines.append('      <parameters a.real="1.0" a.imag="0.0" '
                     'b.real="-1.0" b.imag="0.0" d.real="1.0" d.imag="0.0" />')
        lines.append('    </epsilon>')
        lines.append('    <mu type="relative" value.real="1.0" value.imag="0.0" />')
        lines.append('  </object>')
    lines.append('</geometry>')
    lines.append('<output type="field">')
    lines.append('  <grid type="cartesian">')
    lines.append(f'    <x min="{xlo:.1f}" max="{xhi:.1f}" steps="{nx}" />')
    lines.append(f'    <y min="-0.1" max="0.1" steps="2" />')
    lines.append(f'    <z min="{zlo:.1f}" max="{zhi:.1f}" steps="{nz}" />')
    lines.append('  </grid>')
    lines.append('</output>')

    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"wrote {path}: {len(centers)} spheres, r={radius_nm} nm, "
          f"lambda={wavelength_nm} nm")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=None)
    ap.add_argument("--radius", type=float, default=15.0)
    ap.add_argument("--spacing", type=float, default=35.0)
    ap.add_argument("--wavelength", type=float, default=490.0)
    ap.add_argument("--nmax", type=int, default=4)
    args = ap.parse_args()

    centers, r = build_hex_cluster(args.radius, args.spacing)
    out = args.out or "Cluster13.xml"
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    write_xml(centers, r, args.wavelength, args.nmax, out)
