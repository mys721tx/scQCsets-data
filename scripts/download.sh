#!/bin/sh
# Download the files of references.yaml into raw/ and check them.
# Usage: scripts/download.sh [BUNDLE...]
#
# Without a bundle every file is fetched. That includes the resources. A
# file in raw/ whose sha256 matches the manifest is kept. A download must match
# the manifest's sha256. An entry without one gets its sha256, md5, and
# retrieved date written into the manifest. Check such an entry against
# the checksums its source publishes before you commit it.
set -eu
cd "$(dirname "$0")/.."
. scripts/manifest.sh
mkdir -p raw

sha256() { shasum -a 256 "$1" | cut -d ' ' -f 1; }
status=0

for entry in $(entries "$@"); do
    path=$(local_path "$entry")
    url=$(field "$entry.url")
    want=$(field "$entry.sha256")
    if [ -f "$path" ] && [ -n "$want" ] && [ "$(sha256 "$path")" = "$want" ]
    then
        echo "ok        $path"
        continue
    fi
    curl -sSfL --retry 3 -o "$path.part" "$url"
    got=$(sha256 "$path.part")
    if [ -z "$want" ]; then
        mv "$path.part" "$path"
        SHA=$got MD5=$(md5 -q "$path") DAY=$(date +%Y-%m-%d) yq -i \
            "$entry.sha256 = strenv(SHA) | $entry.md5 = strenv(MD5) |
             $entry.retrieved = strenv(DAY)" "$manifest"
        echo "new       $path"
    elif [ "$got" = "$want" ]; then
        mv "$path.part" "$path"
        echo "fetched   $path"
    else
        rm -f "$path.part"
        echo "MISMATCH  $path" >&2
        status=1
    fi
done
exit "$status"
