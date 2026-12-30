#!/usr/bin/env bash
# Run multi-image CAF build + tests for GaussJacobiQuad.
# Expects repo root as CWD and OpenCoarrays+MPICH on PATH / LIBRARY_PATH.
set -euo pipefail

export GJP_CAF_FCFLAGS="${GJP_CAF_FCFLAGS:--fcoarray=lib}"
export GJP_CAF_LDFLAGS="${GJP_CAF_LDFLAGS:--lcaf_mpi -lmpifort -lmpi}"

echo "== CAF toolchain =="
gfortran --version | head -1
command -v cafrun
command -v fpm

# Build both archives with the same wrap and compiler as the single-image tests.
build=bbdir-caf
if [[ -n "${RGSAFEMATH_DIR:-}" ]]; then
  export FPM_FFLAGS="-I$RGSAFEMATH_DIR ${FPM_FFLAGS:-}"
  export FPM_LDFLAGS="-L$RGSAFEMATH_DIR ${FPM_LDFLAGS:-}"
  build=
else
  meson setup "$build" -Dfcoarray=lib --force-fallback-for=rgsafemath,rgsafemath_f90
  ninja -C "$build" subprojects/rgsafemath/librgsafemath.a \
    subprojects/rgsafemath/fortran/librgsafemath_f90.a
fi

sh ci/fpm.sh "$build" build
sh ci/fpm.sh "$build" test

# The driver prints CORRECT before checking tolerances. Require its exit status
# as well as the requested number of images, including after MPI_Finalize.
run_caf() {
  local nimg=$1 mode=$2 method=$3
  shift 3
  local output
  if ! output=$(sh ci/fpm.sh "$build" run gjp_bench_caf --runner "cafrun -n $nimg" \
      -- "$mode" "$method" "$@" 2>&1); then
    printf '%s\n' "$output" >&2
    return 1
  fi
  printf '%s\n' "$output"
  if ! grep -Eq "CORRECT mode=$mode method=$method nimg= *$nimg " <<< "$output"; then
    echo "missing result for mode=$mode method=$method nimg=$nimg" >&2
    return 1
  fi
}

echo "== multi-image single rec_caf nimg=2 =="
run_caf 2 single rec_caf 128 0.5 0.5 1 0

echo "== multi-image single of the other divided methods nimg=3 =="
for method in sturm_caf glr_caf algo665_dc_caf; do
  run_caf 3 single "$method" 300 0.5 -0.5 1 0
done
run_caf 3 single bogaert_caf 300 0.0 0.0 1 0

echo "== multi-image batch gw nimg=2 =="
run_caf 2 batch gw 32 16 0.5 0.0 1 0

echo "== multi-image batch algo665 nimg=2 =="
run_caf 2 batch algo665 32 16 0.5 0.0 1 0

echo "== multi-image batch rec nimg=4 =="
run_caf 4 batch rec 32 16 0.5 0.0 1 0

echo "CAF multi-image CI OK"
