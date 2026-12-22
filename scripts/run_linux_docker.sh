#!/bin/sh
# Builds samebits and runs all its tests under ctest on Linux, in a docker image that has gcc,
# cmake and ninja (LINUX_IMAGE or the first argument). Nothing is installed: the source is mounted
# read-only, and the build happens inside the container and goes away with it.
#
# The first build has the defaults. One more has SB_FX=OFF and one SB_F64=OFF, and one each is made
# at -O0 and at -O3 with link-time optimization. The f64 module is also built with GCC's GNU mode,
# no samebits flags and -mcpu=native or -march=native, where GCC would fuse multiplies and adds if
# the module's sources didn't stop it. The fx generator's checks run too, when the image has
# python3.
#
#   scripts/run_linux_docker.sh [image]
#
# The log goes to local/linux-ctest.log.
set -eu
here=$(cd "$(dirname "$0")/.." && pwd)
image=${1:-${LINUX_IMAGE:?give a docker image with gcc, cmake and ninja}}
mkdir -p "$here/local"
docker run --rm --network none -v "$here":/samebits:ro "$image" sh -euc '
    gcc --version | head -1
    uname -m
    build() {
      dir=$1; shift
      cmake -S /samebits -B "$dir" -G Ninja "$@" >/dev/null
      cmake --build "$dir" 2>&1 | grep -E "warning|error" || true
      (cd "$dir" && ctest --output-on-failure | tail -12)
      "$dir/test/sb_test_determinism"
    }
    build /tmp/b -DCMAKE_BUILD_TYPE=Release
    /tmp/b/test/sb_test_trig -v | tail -8
    /tmp/b/test/sb_test_exp -v
    /tmp/b/test/sb_test_fx -v
    /tmp/b/test/sb_test_f64 -v
    echo "== SB_FX=OFF"
    build /tmp/fxoff -DCMAKE_BUILD_TYPE=Release -DSB_FX=OFF
    echo "== SB_F64=OFF"
    build /tmp/f64off -DCMAKE_BUILD_TYPE=Release -DSB_F64=OFF
    echo "== -O0"
    build /tmp/o0 -DCMAKE_BUILD_TYPE=None -DCMAKE_C_FLAGS=-O0 -DCMAKE_CXX_FLAGS=-O0
    echo "== -O3 -flto"
    build /tmp/o3 -DCMAKE_BUILD_TYPE=None "-DCMAKE_C_FLAGS=-O3 -flto" "-DCMAKE_CXX_FLAGS=-O3 -flto"
    native=-march=native
    [ "$(uname -m)" = aarch64 ] && native=-mcpu=native
    echo "== f64 without samebits flags, gcc -std=gnu99 -O2 $native"
    mkdir -p /tmp/f64raw && cd /tmp/f64raw
    gcc -std=gnu99 -O2 $native -I/samebits/include -c /samebits/src/f64/*.c
    echo "fused instructions in the objects: $(objdump -d *.o | grep -cE "fn?m(add|sub|la|ls)")"
    gcc -std=gnu99 -O2 -I/samebits/include -I/samebits/test /samebits/test/f64/test_f64.c *.o -lm -o t && ./t
    if command -v python3 >/dev/null; then
      echo "== scripts/gen_fx_tables.py --check"
      python3 -I /samebits/scripts/gen_fx_tables.py --check
    fi
  ' 2>&1 | tee "$here/local/linux-ctest.log"
