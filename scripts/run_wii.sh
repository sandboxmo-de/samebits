#!/bin/sh
# Builds the determinism digest for the Wii with devkitPro's CMake toolchain and, when WII_RUN is
# set, runs it in a headless Dolphin through the runner script WII_RUN names (called with --card,
# --out, --dol, --timeout and --video), which must not open a window.
#
#   scripts/run_wii.sh [timeout seconds]
#
# The build goes to local/build-wii and the run's files to local/wii/run (osreport.txt has the
# program's output); the digest lines are printed at the end. WII_ALIGN_SCAN can name a script that
# looks for float loads at odd addresses in an ELF file, which work in Dolphin and trap on a real
# Wii.
set -eu
here=$(cd "$(dirname "$0")/.." && pwd)
timeout=${1:-600}
export DEVKITPRO=${DEVKITPRO:-/opt/devkitpro}
export DEVKITPPC=${DEVKITPPC:-$DEVKITPRO/devkitPPC}
export PATH="$DEVKITPPC/bin:$DEVKITPRO/tools/bin:$PATH"
build=$here/local/build-wii
mkdir -p "$here/local"
cmake -G "Unix Makefiles" -DCMAKE_TOOLCHAIN_FILE="$DEVKITPRO/cmake/Wii.cmake" -DCMAKE_BUILD_TYPE=Release \
  -S "$here" -B "$build" > "$build.configure.log" 2>&1 || { tail -20 "$build.configure.log"; exit 1; }
cmake --build "$build" > "$build.build.log" 2>&1 || { grep -E "error" "$build.build.log" | head -20; exit 1; }
grep -E "warning" "$build.build.log" || true
program=$build/test/samebits_determinism_wii
echo "built $program.dol"
if [ -n "${WII_ALIGN_SCAN:-}" ]; then python3 -I "$WII_ALIGN_SCAN" "$program.elf"; fi
[ -n "${WII_RUN:-}" ] || { echo "WII_RUN isn't set, so it wasn't run"; exit 0; }
card=$here/local/wii/card
out=$here/local/wii/run
rm -rf "$card" "$out"
mkdir -p "$card/apps/samebits"
cp "$program.dol" "$card/apps/samebits/boot.dol"
python3 -I "$WII_RUN" --card "$card" --out "$out" --dol "$card/apps/samebits/boot.dol" --timeout "$timeout" --video Null \
  > "$out.log" 2>&1 || true
grep -E "samebits (digest|determinism|wii)" "$out/osreport.txt" || { echo "no output; see $out"; exit 1; }
