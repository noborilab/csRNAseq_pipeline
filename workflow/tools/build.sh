#!/usr/bin/env bash
# Build a vendored tool against the libraries in the active environment.
#
#   bash workflow/tools/build.sh <bfqutils|bam2td|csrnatss> <output binary>
#
# The source is copied to a scratch directory first, so a read-only install (a container,
# a shared checkout) builds as well as a writable one. zlib, libdeflate and, for bam2td,
# htslib come from the environment's prefix: $CONDA_PREFIX when set, otherwise the prefix
# samtools runs from, which is the same conda environment whenever the pipeline's env
# file was used. The binary carries an rpath to that prefix, so it runs without the
# environment being activated. With no such prefix the system's compiler search paths
# are used, as for any other source build.
set -euo pipefail
tool="$1"
out="$2"
here="$(cd "$(dirname "$0")" && pwd)"
[[ -d "$here/$tool" ]] || { echo "no vendored source for $tool in $here" >&2; exit 1; }

prefix="${CONDA_PREFIX:-}"
if [[ -z "$prefix" ]] && command -v samtools > /dev/null; then
    prefix="$(cd "$(dirname "$(command -v samtools)")/.." && pwd)"
fi
cppflags=""
ldflags=""
if [[ -n "$prefix" && -f "$prefix/include/zlib.h" ]]; then
    cppflags="-I$prefix/include"
    ldflags="-L$prefix/lib -Wl,-rpath,$prefix/lib"
fi
cc="${CC:-}"
if [[ -z "$cc" ]]; then
    for c in cc clang gcc; do
        if command -v "$c" > /dev/null; then cc="$c"; break; fi
    done
fi
[[ -n "$cc" ]] || { echo "no C compiler found (cc, clang or gcc) to build $tool" >&2; exit 1; }

build=$(mktemp -d)
trap 'rm -rf "$build"' EXIT
cp -R "$here/$tool"/. "$build"/
echo "building $tool $(awk -F'\t' '$1 == "version" {print $2}' "$here/$tool/VENDORED") with $cc${prefix:+ against $prefix}"
case "$tool" in
    bfqutils)
        # z_dyn links the environment's zlib; an empty DEFLATE skips the bundled
        # libdeflate, which is not vendored, in favour of the environment's.
        CFLAGS="$cppflags" LDFLAGS="$ldflags" LDLIBS="-ldeflate" \
            make -C "$build" CC="$cc" release z_dyn=1 DEFLATE=
        ;;
    bam2td)
        CFLAGS="$cppflags" LDFLAGS="$ldflags" \
            make -C "$build" CC="$cc" release hts_dyn=1 z_dyn=1 deflate_dyn=1
        ;;
    csrnatss)
        # Needs only zlib. Matching HOMER's numbers relies on the default floating point
        # behaviour, so no -ffast-math or changed -ffp-contract here.
        make -C "$build" CC="$cc" release CPPFLAGS="$cppflags" LDFLAGS="$ldflags"
        ;;
esac
mkdir -p "$(dirname "$out")"
cp "$build/$tool" "$out.tmp"
mv "$out.tmp" "$out"
