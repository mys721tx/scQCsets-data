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

The scripts run with [uv](https://docs.astral.sh/uv/). uv installs
their Python dependencies. The BLAST step also needs BLAST+. Set
`BLAST_BIN` when `blastp` is not on the `PATH`. Run these steps from the
repository root:

1. `uv run scripts/download.py` fetches the files into `raw/` and checks
   them.
2. `uv run scripts/members.py hgnc` and `uv run scripts/members.py mgi`
   refresh the HGNC and MGI snapshots. The sources rgd, zfin, xenbase,
   flybase, wormbase, and sgd project them onto rat, zebrafish,
   Xenopus, fly, worm, and yeast with Alliance orthology. Run
   `uv run scripts/members.py SOURCE` for each.
3. `uv run scripts/build.py` writes the lists into `bundles/`.
4. `uv run scripts/members.py blast` finds members for species that
   Alliance does not cover. Run `uv run scripts/build.py` again
   afterwards.

## License

[Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/)
