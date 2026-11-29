"""探查 OPTIMET HDF5 中 CS_Abs/CS_Ext/CS_Sca 截面 group（field 模式通常为空）。

用法:
    python inspect_cs.py <Case_FF.h5>
"""
import argparse
import h5py


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("h5", help="OPTIMET *_FF.h5 field output")
    args = ap.parse_args()

    f = h5py.File(args.h5, "r")
    for k in ["CS_Abs", "CS_Ext", "CS_Sca"]:
        if k not in f:
            print(k, ": (absent)")
            continue
        g = f[k]
        print(k, "keys=", list(g.keys()), "attrs=", dict(g.attrs))
        for dk in g.keys():
            print("   ", dk, g[dk].shape, g[dk][()])
    f.close()


if __name__ == "__main__":
    main()
