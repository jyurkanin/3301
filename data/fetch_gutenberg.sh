#!/bin/sh
# Fetch the texts listed in data/gutenberg/ids.txt (made by cpp/pgselect from the Gutenberg catalogue) from the pglaf mirror,
# 3 connections with a pause per file, skipping files already present (attempts SFP5).
cd "$(dirname "$0")/gutenberg" || exit 1
mkdir -p raw
rm -f raw/*.part
cut -f1 ids.txt | xargs -P 3 -I{} sh -c '[ -s "raw/{}.txt" ] && exit 0; curl -sSfL --max-time 300 -A "Mozilla/5.0 (research script)" -o "raw/{}.txt.part" "https://gutenberg.pglaf.org/cache/epub/{}/pg{}.txt" && mv "raw/{}.txt.part" "raw/{}.txt" || { rm -f "raw/{}.txt.part"; echo "fail {}"; }; sleep 0.3'
echo done
