#!/bin/sh
# Fetch English reference texts (pins from open-liber-primus corpus/REFERENCE.json) and verify sha256.
set -e
cd "$(dirname "$0")/english"
curl -sSfL -o walden.txt https://gutenberg.pglaf.org/2/0/205/205-0.txt
curl -sSfL -o meditations.txt https://gutenberg.pglaf.org/2/6/8/2680/2680-0.txt
sha256sum -c <<SUMS
57720f6886eefdc9eacf8d1a492cb38287ca6d6b2fb11c440bcfd9eaa593ded9  walden.txt
974f0dc75a281bb82b1f6989e29b25619708f48d184f11d5598c4e4359354180  meditations.txt
SUMS
