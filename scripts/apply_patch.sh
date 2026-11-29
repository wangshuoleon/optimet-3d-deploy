#!/bin/bash
# =============================================================================
# 把本机适配补丁应用到一份干净的上游 OPTIMET 源码树。
# 若你直接使用本包附带的、已打过补丁的源码，可跳过本脚本。
#
# 用法:
#   bash scripts/apply_patch.sh <optimet_source_dir>
# 例:
#   bash scripts/apply_patch.sh ./optimet
# =============================================================================
set -e
SRC=${1:?usage: apply_patch.sh <optimet_source_dir>}
PATCH="$(cd "$(dirname "$0")/.." && pwd)/patch/optimet_port.diff"

cd "$SRC"
echo "Applying $PATCH -> $SRC"
patch -p1 --batch < "$PATCH"
