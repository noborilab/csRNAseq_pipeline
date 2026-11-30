#!/usr/bin/env bash
# Print a tag directory HOMER can read.
#
#   bash plain_tagdir.sh <tag directory> <scratch directory>
#
# HOMER only reads plain <chr>.tags.tsv files. When the tag directory holds them gzipped
# (program/homer/tagdir/compress), it is unpacked into <scratch directory>/<its name> and
# that path is printed; otherwise the directory itself is printed and nothing is copied,
# so HOMER's command line is exactly what it would be without this script. Run from a
# shadow directory, the copy disappears with the job.
set -euo pipefail
src="${1%/}"
shopt -s nullglob
packed=("$src"/*.tags.tsv.gz)
if [[ ${#packed[@]} -eq 0 ]]; then
    printf '%s\n' "$src"
    exit 0
fi
dest="$2/$(basename "$src")"
mkdir -p "$dest"
for f in "$src"/*; do
    name=$(basename "$f")
    case "$name" in
        *.tags.tsv.gz) gzip -dc "$f" > "$dest/${name%.gz}" ;;
        *) cp -p "$f" "$dest/" ;;
    esac
done
printf '%s\n' "$(cd "$dest" && pwd)"
