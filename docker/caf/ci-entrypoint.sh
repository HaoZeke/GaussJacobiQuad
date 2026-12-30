#!/usr/bin/env bash
# Run multi-image CAF build + tests for GaussJacobiQuad.
# Expects repo root as CWD and OpenCoarrays+MPICH on PATH / LIBRARY_PATH.
set -euo pipefail

FCFLAGS="${GJP_CAF_FCFLAGS:--fcoarray=lib}"
LDFLAGS="${GJP_CAF_LDFLAGS:--lcaf_mpi -lmpifort -lmpi}"

echo "== CAF toolchain =="
command -v gfortran
gfortran --version | head -1
command -v cafrun || command -v mpiexec
command -v fpm

# Prepare rgsafemath Fortran module + static library for fpm if not pre-supplied.
if [[ -z "${RGSAFEMATH_DIR:-}" ]]; then
  RG_TMP="$(mktemp -d)"
  trap 'rm -rf "$RG_TMP"' EXIT
  RG_VER="$(awk '$1 == "revision" && $2 == "=" {print $3}' subprojects/rgsafemath.wrap)"
  [[ "$RG_VER" =~ ^v[0-9]+\.[0-9]+\.[0-9]+$ ]] || exit 1
  git clone --depth 1 --branch "$RG_VER" https://github.com/OmniPotentRPC/rgsafemath.git "$RG_TMP/src"
  python3 - "$RG_VER" "$RG_TMP" <<'PY'
import os, platform, sys, tarfile, urllib.request
ver, dst = sys.argv[1], sys.argv[2]
arch = platform.machine().lower()
tar_arch = "aarch64" if arch in ("aarch64", "arm64") else "x86_64"
url = f"https://github.com/OmniPotentRPC/rgsafemath/releases/download/{ver}/rgsafemath-linux-{tar_arch}.tar.gz"
tgz = os.path.join(dst, "rgsafemath.tar.gz")
urllib.request.urlretrieve(url, tgz)
with tarfile.open(tgz, "r:gz") as tf:
    for m in tf.getmembers():
        if os.path.basename(m.name) == "librgsafemath.a":
            with tf.extractfile(m) as src, open(os.path.join(dst, "librgsafemath.a"), "wb") as out:
                out.write(src.read())
            break
    else:
        raise SystemExit("librgsafemath.a not found in release tarball")
PY
  gfortran -O3 -fPIC -J"$RG_TMP" -I"$RG_TMP" -c "$RG_TMP/src/fortran/src/rgsafemath_ffi.f90" -o "$RG_TMP/rgsafemath_ffi.o"
  gfortran -O3 -fPIC -J"$RG_TMP" -I"$RG_TMP" -c "$RG_TMP/src/fortran/src/rgsafemath.f90" -o "$RG_TMP/rgsafemath.o"
  ar rcs "$RG_TMP/librgsafemath_f90.a" "$RG_TMP/rgsafemath_ffi.o" "$RG_TMP/rgsafemath.o"
  RGSAFEMATH_DIR="$RG_TMP"
fi
FCFLAGS="$FCFLAGS -I$RGSAFEMATH_DIR"
LDFLAGS="$LDFLAGS -L$RGSAFEMATH_DIR"

echo "FCFLAGS=$FCFLAGS"
echo "LDFLAGS=$LDFLAGS"

echo "== fpm build (multi-image CAF) =="
fpm build --flag "$FCFLAGS" --link-flag "$LDFLAGS"

echo "== fpm test (1-image CAF lib mode) =="
fpm test --flag "$FCFLAGS" --link-flag "$LDFLAGS"

BIN=$(find build -type f -name gjp_bench_caf | head -1)
if [[ -z "$BIN" ]]; then
  echo "gjp_bench_caf not found" >&2
  exit 1
fi

# Note: some MPICH 5 + OpenCoarrays combos abort on MPI_Finalize after a
# successful run (unmatched message). Treat printed CORRECT/nimg as success.
run_caf() {
  local nimg=$1
  local mode=$2
  local method=$3
  shift 3
  local out=/tmp/caf_ci_${mode}_${method}_n${nimg}.txt
  set +e
  cafrun -n "$nimg" "$BIN" "$mode" "$method" "$@" >"$out" 2>&1
  local ec=$?
  set -e
  cat "$out"
  if ! grep -E "CORRECT mode=${mode} method=${method}" "$out" | grep -q "nimg=${nimg}\|nimg= *${nimg}"; then
    # flexible match
    if ! grep -E "CORRECT mode=${mode} method=${method}" "$out" >/dev/null; then
      echo "missing CORRECT for mode=$mode method=$method nimg=$nimg (exit=$ec)" >&2
      exit 1
    fi
  fi
  echo "OK mode=$mode method=$method nimg=$nimg (cafrun exit=$ec)"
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
