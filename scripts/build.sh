#!/bin/bash
# =============================================================================
# 一键配置并编译 OPTIMET-3D（串行、球形粒子，FF 多重散射）。
#
# 用法:
#   bash scripts/build.sh [source_dir]
# 不传参数时，源码克隆到本仓库下的 ./optimet。
#
# 流程:
#   1. 源码目录不存在 -> 浅克隆上游 OPTIMET（直连失败自动走 gh-proxy 代理），
#      并应用 patch/optimet_port.diff 适配补丁；已存在则直接使用。
#   2. 获取 GreatCMakeCookOff CMake 模块（本地缺失时克隆，失败走代理）。
#   3. CMake 配置（关闭 MPI / 非球形 / Hunter 联网拉包）并 make。
#
# 前置: 已执行 scripts/install_deps.sh 装好系统依赖。
# =============================================================================
set -e

DEPLOY="$(cd "$(dirname "$0")/.." && pwd)"
SRC=${1:-"$DEPLOY/optimet"}
UPSTREAM="https://github.com/OPTIMET/OPTIMET.git"
PROXY_UPSTREAM="https://gh-proxy.com/https://github.com/OPTIMET/OPTIMET.git"
COOKOFF_UPSTREAM="https://github.com/UCL/GreatCMakeCookOff.git"
COOKOFF_PROXY="https://gh-proxy.com/https://github.com/UCL/GreatCMakeCookOff.git"
BUILD="$SRC/build"
COOKOFF_DIR="$SRC/external/src/GreatCMakeCookOff"

# 1) 源码：缺失则克隆上游并打补丁；已存在则假定就位
if [ ! -f "$SRC/CMakeLists.txt" ]; then
  echo "=== cloning upstream OPTIMET -> $SRC ==="
  mkdir -p "$(dirname "$SRC")"
  git clone --depth 1 "$UPSTREAM" "$SRC" \
    || git clone --depth 1 "$PROXY_UPSTREAM" "$SRC"
  echo "=== applying portability patch ==="
  bash "$DEPLOY/scripts/apply_patch.sh" "$SRC"
else
  echo "=== source already present: $SRC ==="
fi

cd "$SRC"

# 2) GreatCMakeCookOff 模块（本地缺失时克隆，失败走代理）
if [ ! -d "$COOKOFF_DIR" ]; then
  echo "=== fetching GreatCMakeCookOff ==="
  mkdir -p "$SRC/external/src"
  git clone --depth 1 "$COOKOFF_UPSTREAM" "$COOKOFF_DIR" \
    || git clone --depth 1 "$COOKOFF_PROXY" "$COOKOFF_DIR"
fi

# 3) 软链到 LookUp-GreatCMakeCookOff.cmake 期望的 build 路径
mkdir -p "$BUILD/external/src"
ln -sfn "$COOKOFF_DIR" "$BUILD/external/src/GreatCMakeCookOff"

# 4) CMake 配置：关闭 MPI / 非球形 / Hunter 联网拉包
mkdir -p "$BUILD"
cd "$BUILD"
cmake \
  -DCMAKE_BUILD_TYPE=Release \
  -Ddompi=OFF \
  -Ddoarshp=OFF \
  -DHUNTER_ENABLED=OFF \
  ..

# 5) 编译
make -j"$(nproc)"

echo "=== binary ==="
ls -l Optimet3D
echo "=== done. run:  $BUILD/Optimet3D /path/to/Case.xml ==="
