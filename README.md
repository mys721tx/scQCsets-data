# scQCsets-data

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24658673.svg)](https://doi.org/10.5281/zenodo.24658673)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC_BY_4.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)

scQCsets-data builds gene lists for single-cell transcriptomics quality
control. Its releases distribute the lists to
[scQCsets](https://github.com/mys721tx/scQCsets).

## Building

`references.yaml` defines the categories, the sources of members, and
the shared files. Each reference genome has a file in `references/`. Its
path is the bundle ID. A bundle ID names the assembly by its GenBank
accession and then the source and release of the annotation. The RefSeq
and Ensembl annotations of one assembly share its folder.
`GCA_000001405.29/RefSeq-RS_2026_11` and `GCA_000001405.29/Ensembl-116`
are an example. The file gives the assembly and its aliases, the
annotation, and the mitochondrial sequence. It also gives the source of
the members, the categories, and any caveats. Each file it needs has a
URL and checksums.

The scripts run with [uv](https://docs.astral.sh/uv/). uv installs
their Python dependencies. The BLAST step also needs BLAST+. Set
`BLAST_BIN` when `blastp` is not on the `PATH`. Run these steps from the
repository root:

1. `uv run scripts/download.py` fetches the files into `raw/` and checks
   them. `uv run scripts/download.py --resources` fetches only the
   resources. The ground truth needs only them. The resources table of
   `references.yaml` gives the URL and checksums of each file. The HGNC
   REST API gives the human and mouse members of each gene group. A
   UniProt query gives the families of the human ribosomal proteins.
   Both answers are saved in `raw/`.
2. `uv run scripts/members.py hgnc` and `uv run scripts/members.py mgi`
   refresh the HGNC and MGI snapshots. The sources rgd, zfin, xenbase,
   flybase, wormbase, and sgd project them onto rat, zebrafish,
   Xenopus, fly, worm, and yeast with Alliance orthology. The yeast
   mitoribosome comes from Complex Portal instead. Orthology misses its
   subunits without a human ortholog. The source
   arabidopsis takes the ribosomal proteins of Arabidopsis thaliana from
   the tables of Lan et al. 2022 and Waltz et al. 2019. Run
   `uv run scripts/members.py SOURCE` for each. These snapshots are the
   ground truth. Each goes to `ground_truth/SOURCE/CATEGORY.tsv`. All
   of them share one set of columns. Each row pairs a gene of the source
   with a human member. The `evidence` column names where the pair comes from.
   The other columns hold what the source gives, such as Alliance support
   counts, Complex Portal complexes, or Arabidopsis families. A source
   leaves the columns it lacks empty.
3. `uv run scripts/build.py` writes the lists into `bundles/`.
4. `uv run scripts/members.py blast` finds members for species that
   Alliance does not cover. A species searches human by default.
   Its bundle can name a nearer curated bundle as `blast_reference`.
   Yeast serves Dikarya, fly serves Arthropoda, worm serves Nematoda,
   and Arabidopsis serves land plants. Run `uv run scripts/build.py`
   again afterwards.

5. `uv run scripts/check.py` writes a review report of the lists. It
   flags mito counts that differ from the clade, RefSeq and Ensembl
   lists of one assembly that disagree, and lists that are empty,
   inflated, mostly pseudogenes, or mostly unnamed. A reference lists the
   flags that were reviewed under `accepted`.
6. `uv run scripts/fixture.py` writes `fixture/genomes.tsv`. It holds
   good and bad genes of every bundle for the tests of scqcsets. Given
   bundle IDs, it writes their rows to `raw/fixture/` instead.
   `uv run scripts/fixture.py --merge` puts those rows into the fixture.

To add a genome, run `uv run scripts/add.py ACCESSION` with its RefSeq
accession, such as `GCF_000001405.40`. It writes the files of the RefSeq
annotation and of the Ensembl annotation of the same assembly into
`references/`. Read each new file and add notes on its caveats. Then run
the steps above.

`add.py` also takes a RefSeq mitochondrial genome such as `NC_012920.1`.
It gets a bundle of its own with only a mito list. Its bundle ID is
`NC_012920.1/RefSeq`. The genes keep the GeneIDs of the record.
An assembly may annotate another mitochondrial sequence or leave it out.
Its own mito list stays apart.

`uv run scripts/discover.py` lists the RefSeq accessions whose RefSeq or
Ensembl annotation `references/` lacks. It also lists the RefSeq
mitochondrial genomes of each taxon that `references/` lacks. It follows
the taxa under `track` in `references.yaml`. Pipe its output to `add.py`.

`uv run scripts/survey.py` counts the eukaryote genomes of Ensembl,
Ensembl Genomes, and RefSeq. It rolls each taxon
up to its species with the NCBI taxonomy. It downloads about 350 MB into
`raw/survey/`. It writes `survey/species.tsv` with the genomes of each
species in each source. It also writes `survey/summary.tsv` with the
species of each clade that one source or both cover. `--cached` reuses
the downloads. `--out` names another output directory.

`uv run scripts/batch.py` builds many bundles at once. It takes taxids,
bundle IDs, or `--bundles FILE`. Without them it takes every species of
`survey/species.tsv` that has a RefSeq genome.

Each bundle passes through two pools. The download pool fetches one
bundle per job. `--downloads` sets its size. The default of 2 is polite
to EBI and NCBI. The compute pool takes each bundle as soon as its files
are in `raw/`. It refreshes the bundle's members, builds its lists,
and writes its fixture rows. `--compute` sets its size. The fixture rows are merged into
`fixture/genomes.tsv` at the end.

`--fixture-only` writes the fixture rows of bundles that are already
built. It downloads only their annotations and writes only the rows.
Without bundle IDs it takes every bundle of `references/`. Its status
goes to `raw/batch/fixture.tsv`.

A bundle whose files are all in `raw/` skips the download pool. Its
compute job checks them first.

The human BLAST database is built once for the whole batch. A species
first adds its unfinished bundles in the download pool. Its bundles
then join the queue.

Each job runs the steps of `scripts/lib/jobs.py` in a process of its
own. A failed job reports the step that failed and its error. Each job
logs to `raw/batch/logs/`. `raw/batch/bundles.tsv` and
`raw/batch/status.tsv` record the bundles and species that ended. A new
run skips those that ended well. It tries the failed ones again. The
downloads of a built bundle are deleted unless `--keep-raw` is given.
Progress goes to stderr each minute.

`uv run scripts/update.py TAXID` runs the whole pipeline for one species.
It adds the species' missing annotations and RefSeq mitochondrial
genomes. It fetches their files, refreshes their members, builds their
lists, and reports their flags. It prints the paths to commit.

`.github/workflows/update.yml` runs these steps each Monday. Each new
bundle builds in its own job without keeping `raw/`. A pull request then
collects the lists and the `check.py` report for review. Merge it and
push a signed tag to release.

## Releases

Releases follow semantic versioning. A major version changes the file
layout or the list columns. A minor version adds or rebuilds lists. A
patch version fixes notes or metadata. Before version 1.0, a minor
version can also change the layout.

Pushing a tag such as `v0.1.0` runs `.github/workflows/release.yml`. It
attaches `scQCsets-data-<tag>.tar.gz` and its sha256 to a GitHub
release. The annotated tag message becomes the release notes. Zenodo
archives the release and gives it a DOI. It takes the citation metadata
from `CITATION.cff`. scqcsets pins one release by its tag and sha256.

## Development

uv manages the environment of the scripts and their tests.
`pyproject.toml` lists the dependencies. `uv.lock` pins them.
`requirements.txt` pins the same versions for pip. The pre-commit hooks
export it from `uv.lock`. Black formats the code. Ruff lints it. Run
these checks from the repository root:

```
uv sync
uv run black --check scripts tests
uv run ruff check scripts tests
uv run pytest --cov=scripts
```

After a change to the dependencies, lock them and export
`requirements.txt` again:

```
uv lock
uv export --frozen --format requirements.txt --no-hashes --no-annotate --no-emit-project --all-groups --output-file requirements.txt
```

## Commits

`.pre-commit-config.yaml` checks line endings, final newlines, links, and
file names before each commit. It also runs black and ruff. It runs gitlint
on each commit message. gitlint checks the title and the line widths.
Install the hooks once:

```
uv tool install pre-commit
pre-commit install
```

## License

The gene lists and the other data are under the
[Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/)
license. The scripts and tests are under the
[GNU General Public License, version 3 or later](https://www.gnu.org/licenses/gpl-3.0.html).
`LICENSE` holds both texts. Each code file names its license in an SPDX
line.
