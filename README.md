# scQCsets-data

[![License: CC BY 4.0](https://img.shields.io/badge/License-CC_BY_4.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

scQCsets-data builds gene lists for single-cell transcriptomics quality
control. Its releases distribute the lists to
[scQCsets](https://github.com/mys721tx/scQCsets).

## Building

`references.yaml` lists every reference genome. Each entry gives the
assembly and its aliases, the annotation, and the mitochondrial
sequence. It also gives the source of the members, the categories, and
any caveats. Each file it needs has a URL and checksums.

The build needs `curl`, `yq`, `jq`, and BLAST+. Run these steps from the
repository root:

1. `scripts/download.sh` fetches the files into `raw/` and checks them.
2. `scripts/members.sh hgnc` and `scripts/members.sh mgi` refresh the
   HGNC and MGI snapshots. `scripts/members.sh zfin` projects them onto
   zebrafish with Alliance orthology.
3. `scripts/build.sh` writes the lists into `bundles/`.
4. `scripts/members.sh blast` finds members for species that Alliance
   does not cover. Run `scripts/build.sh` again afterwards.

## License

[Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/)
