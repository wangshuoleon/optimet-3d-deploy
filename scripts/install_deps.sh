#!/bin/bash
# =============================================================================
# OPTIMET-3D 系统依赖安装（Debian/Ubuntu，含 WSL Ubuntu-24.04）
# 需 root 执行：  sudo bash scripts/install_deps.sh
# 只装编译所需的系统库；C++ 包不联网拉取（Hunter 已在编译阶段关闭）。
# =============================================================================
set -e

apt-get update -y
apt-get install -y --no-install-recommends \
  build-essential \
  cmake \
  libboost-dev \
  libeigen3-dev \
  libhdf5-dev \
  libgsl-dev \
  libf2c2-dev

echo "=== verify headers ==="
cmake --version | head -1
ls /usr/include/hdf5.h \
   /usr/include/gsl/gsl_version.h \
   /usr/include/eigen3 \
   /usr/include/f2c.h
