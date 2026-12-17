#!/bin/sh
# A clean fpm install must ship gjp_version.mod and link a program that uses it.
set -eu
meson_build=${1:-}
root=$(CDPATH= cd -- "$(dirname "$0")/.." && pwd)
prefix=$(mktemp -d)
build=$(mktemp -d)
trap 'rm -rf "$prefix" "$build"' EXIT

fflags="-fcoarray=single"
ldflags=""
if [ -n "$meson_build" ] && [ -d "$meson_build/subprojects/rgsafemath" ]; then
    rg_mod=$(find "$meson_build/subprojects/rgsafemath/fortran" -name rgsafemath.mod | head -n 1)
    rg_f90=$(find "$meson_build/subprojects/rgsafemath/fortran" -maxdepth 2 -name librgsafemath_f90.a | head -n 1)
    if [ -f "$meson_build/subprojects/rgsafemath/librgsafemath.a" ]; then
        rg_lib="$meson_build/subprojects/rgsafemath/librgsafemath.a"
    else
        rg_lib=$(find "$meson_build/subprojects/rgsafemath" -maxdepth 2 -name librgsafemath.a | head -n 1)
    fi
    if [ -n "$rg_mod" ]; then
        fflags="$fflags -I$(dirname "$rg_mod")"
    fi
    if [ -n "$rg_f90" ]; then
        ldflags="$ldflags -L$(dirname "$rg_f90")"
    fi
    if [ -n "$rg_lib" ]; then
        ldflags="$ldflags -L$(dirname "$rg_lib")"
    fi
fi

(
    cd "$root"
    if fpm install --help 2>&1 | grep -q -- '--build-dir'; then
        if [ -n "$ldflags" ]; then
            fpm install --prefix "$prefix" --build-dir "$build" --flag "$fflags" --link-flag "$ldflags"
        else
            fpm install --prefix "$prefix" --build-dir "$build" --flag "$fflags"
        fi
    else
        if [ -n "$ldflags" ]; then
            fpm install --prefix "$prefix" --flag "$fflags" --link-flag "$ldflags"
        else
            fpm install --prefix "$prefix" --flag "$fflags"
        fi
    fi
)
mod=$(find "$prefix" -name gjp_version.mod | head -n 1)
if [ -z "$mod" ]; then
    echo "gjp_version.mod missing under $prefix" >&2
    find "$prefix" -type f >&2
    exit 1
fi
lib=$(find "$prefix" -name libGaussJacobiQuad.a | head -n 1)
if [ -z "$lib" ]; then
    echo "libGaussJacobiQuad.a missing under $prefix" >&2
    exit 1
fi
gfortran -o "$prefix/use_gjp_version" "$root/ci/use_gjp_version.f90" \
    -I"$(dirname "$mod")" "$lib"
"$prefix/use_gjp_version"
