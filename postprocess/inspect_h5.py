"""递归打印 OPTIMET HDF5 输出的数据集结构与抽样值。

用法:
    python inspect_h5.py <Case_FF.h5>
"""
import argparse
import h5py
import numpy as np


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("h5", help="OPTIMET *_FF.h5 field output")
    args = ap.parse_args()

    f = h5py.File(args.h5, "r")

    def show(name, obj):
        if isinstance(obj, h5py.Dataset):
            print(f"{name:30s} shape={obj.shape} dtype={obj.dtype} "
                  f"val={obj[()].ravel()[:4]}")
        else:
            print(f"{name:30s} GROUP")

    f.visititems(show)
    f.close()


if __name__ == "__main__":
    main()
