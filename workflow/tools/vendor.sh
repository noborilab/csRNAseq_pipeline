#!/usr/bin/env bash
# Refresh a vendored tool from its upstream git repository.
#
#   bash workflow/tools/vendor.sh <bfqutils|bam2td|csrnatss|tssUtils> <upstream checkout> <ref>
#
# Replaces workflow/tools/<tool> with the source at <ref> (a tag, ideally) and records
# where it came from in workflow/tools/<tool>/VENDORED. Only what the build needs is
# kept: the source, the Makefile and the licence and changelog. Bundled libraries (zlib,
# libdeflate, htslib) and the header copies of them are left out, because build.sh links
# the copies in the conda environment instead, and compiling against one version's
# headers while linking another is how subtle breakage starts.
set -euo pipefail
tool="$1"
upstream="$2"
ref="$3"
here="$(cd "$(dirname "$0")" && pwd)"
keep=(LICENSE AUTHORS NEWS Makefile src)
case "$tool" in
    bfqutils) drop=(src/zlib.h src/zconf.h) ;;
    bam2td)   drop=(src/htslib src/zlib.h src/zconf.h) ;;
    csrnatss) drop=() ;;
    # An R package, installed by rule install_tssutils: only what R CMD INSTALL needs.
    tssUtils) drop=(); keep=(DESCRIPTION NAMESPACE LICENSE.md R) ;;
    *) echo "unknown tool: $tool" >&2; exit 1 ;;
esac
commit=$(git -C "$upstream" rev-parse --verify "$ref^{commit}")
if [[ -n "$(git -C "$upstream" status --porcelain --untracked-files=no -- "${keep[@]}")" ]]; then
    echo "note: $upstream has local changes; vendoring the committed $ref, not them" >&2
fi
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
git -C "$upstream" archive "$commit" "${keep[@]}" | tar -x -C "$tmp"
for path in ${drop[@]+"${drop[@]}"}; do rm -rf "${tmp:?}/$path"; done
find "$tmp" -name '*.o' -delete
rm -rf "${here:?}/$tool"
mkdir -p "$here/$tool"
cp -R "$tmp"/. "$here/$tool"/
{
    printf 'tool\t%s\n' "$tool"
    printf 'upstream\t%s\n' "$(git -C "$upstream" remote get-url origin 2>/dev/null | sed -e 's#^git@github.com:/*#https://github.com/#' -e 's#\.git$##' || echo unknown)"
    printf 'ref\t%s\n' "$ref"
    printf 'commit\t%s\n' "$commit"
    printf 'version\t%s\n' "$(git -C "$upstream" describe --tags --always "$commit")"
    printf 'kept\t%s\n' "${keep[*]}"
    if [[ ${#drop[@]} -gt 0 ]]; then printf 'omitted\t%s\n' "${drop[*]}"; fi
} > "$here/$tool/VENDORED"
echo "vendored $tool $(git -C "$upstream" describe --tags --always "$commit") ($commit)"
