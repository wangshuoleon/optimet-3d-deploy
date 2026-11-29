#!/bin/bash
# =============================================================================
# 把补丁后的 OPTIMET 源码打成 tar.gz（排除 build 产物、.git、__pycache__），
# 连同本 portable 目录一起发给他人即可离线复现。
#
# 用法:
#   bash scripts/package.sh [source_dir] [output.tar.gz]
# =============================================================================
set -e
SRC=${1:-"$(cd "$(dirname "$0")/.." && pwd)/optimet"}
OUT=${2:-"$(cd "$(dirname "$0")/.." && pwd)/optimet_src_patched.tar.gz"}
NAME=$(basename "$SRC")

tar -czf "$OUT" -C "$(dirname "$SRC")" \
  --exclude="$NAME/build" \
  --exclude='.git' \
  --exclude='__pycache__' \
  "$NAME"

echo "=== packaged ==="
ls -lh "$OUT"
