# Helpers for reading references.yaml. Source this file from a script.
#
# Bundle IDs contain dots. Every lookup quotes its keys in brackets.

manifest=references.yaml

# Print a field of the manifest. An absent field prints nothing.
field() {
    yq -r "($1) // \"\"" "$manifest"
}

# Print the bundle IDs.
bundles() {
    yq -r '.references | keys | .[]' "$manifest"
}

# Print the yq path of every file entry of the bundles given, or of all
# bundles and resources when none is given.
entries() {
    if [ $# -eq 0 ]; then
        yq -r '.resources | keys | .[]' "$manifest" |
            sed 's/.*/.resources["&"]/'
        set -- $(bundles)
    fi
    for bundle in "$@"; do
        yq -r ".references[\"$bundle\"].files | keys | .[]" "$manifest" |
            sed "s/.*/.references[\"$bundle\"].files[\"&\"]/"
    done
}

# Print the local path in raw/ of a file entry.
local_path() {
    name=$(field "$1.file")
    [ -n "$name" ] || name=$(basename "$(field "$1.url")")
    printf 'raw/%s\n' "$name"
}

# Decompress a file entry to standard output.
read_entry() {
    member=$(field "$1.member")
    if [ -n "$member" ]; then
        scripts/cat.sh "$(local_path "$1")" "$member"
    else
        scripts/cat.sh "$(local_path "$1")"
    fi
}
