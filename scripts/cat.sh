#!/bin/sh
# Decompress a raw file to standard output.
# Usage: scripts/cat.sh FILE [MEMBER]
#
# A .gz file is gunzipped. A .zip file is unzipped. MEMBER names the zip
# entry to read. Without it every entry is read. Other files are copied.
set -eu

case $1 in
*.gz) gzip -dc "$1" ;;
*.zip) if [ $# -gt 1 ]; then unzip -p "$1" "$2"; else unzip -p "$1"; fi ;;
*) cat "$1" ;;
esac
