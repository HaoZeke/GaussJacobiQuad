#!/bin/sh
# Point fpm at the same Fortran module and library as the Meson build.
set -eu

build=$1
action=$2
shift 2
fflags=${GJP_CAF_FCFLAGS:--fcoarray=single}
ldflags=${GJP_CAF_LDFLAGS:-}
if [ -n "$build" ] && [ -d "$build/subprojects/rgsafemath" ]; then
    base=$(CDPATH='' cd -- "$build/subprojects/rgsafemath" && pwd)
    mod=$(find "$base/fortran" -name rgsafemath.mod -print | head -n 1)
    if [ -z "$mod" ] || [ ! -f "$base/fortran/librgsafemath_f90.a" ] || [ ! -f "$base/librgsafemath.a" ]; then
        echo "Compile the rgsafemath Fortran module and archives in $build first." >&2
        exit 1
    fi
    # A dynamic link can select the shared library beside the static archive.
    export LD_LIBRARY_PATH="$base${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
    export DYLD_LIBRARY_PATH="$base${DYLD_LIBRARY_PATH:+:$DYLD_LIBRARY_PATH}"
    fflags="$fflags -I$(dirname "$mod")"
    ldflags="-L$base/fortran -L$base $ldflags"
fi

fflags="$fflags${FPM_FFLAGS:+ $FPM_FFLAGS}"
ldflags="$ldflags${FPM_LDFLAGS:+ $FPM_LDFLAGS}"
if [ -n "$ldflags" ]; then
    set -- --link-flag "$ldflags" "$@"
fi
exec fpm "$action" --flag "$fflags" "$@"
