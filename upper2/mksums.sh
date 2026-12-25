#!/bin/sh
# Rebuild SHA256SUMS: every shipped file of this folder (not build products, not out/, not the unpacked search).
find . -type f ! -name SHA256SUMS ! -name .gitignore ! -path './out/*' ! -name search.txt ! -name replay ! -name gen ! -path './check2/check2' | sed 's#^\./##' | LC_ALL=C sort | xargs sha256sum > SHA256SUMS
