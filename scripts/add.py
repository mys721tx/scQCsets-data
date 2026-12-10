# SPDX-License-Identifier: GPL-3.0-or-later
"""Write the references/ files of a RefSeq assembly and its Ensembl twin.

ACCESSION is a RefSeq assembly such as GCF_000001405.40. It can also be
a RefSeq mitochondrial genome such as NC_012920.1.

The NCBI Datasets API gives the organism, aliases, and annotation
release. The assembly report gives the mito and plastid sequences.
md5checksums.txt gives the md5 of each file.

The Ensembl REST API then looks for a genome of the same taxon with the
same GenBank accession number. Ensembl and Ensembl Genomes both count.
The Ensembl CHECKSUMS files give the BSD sums.

A bundle ID is ASSEMBLY/SOURCE-RELEASE. ASSEMBLY is the GenBank
accession of the assembly. GCA_000001405.29/RefSeq-RS_2026_11 is an
example.

The RefSeq and Ensembl annotations of one assembly sit in one folder. A
RefSeq assembly without a GenBank pair keeps its own accession.

A mitochondrial genome gets a bundle of its own with only a mito list.
Its bundle ID is ACCESSION/RefSeq. NCBI E-utilities give its organism
and its annotation as GFF3. The genes keep the GeneIDs of the record.

An assembly may use another mitochondrial sequence. Its own mito list is
kept apart.

Hemoglobin goes to vertebrates. The members table of references.yaml
gives the member source of a taxon. Any other taxon gets blast and a
proteins file.

The sha256 and retrieved fields stay empty. download.py fills them.

RefSeq annotations of NCBI live in annotation_releases/. Annotations
that RefSeq takes from FlyBase, WormBase, SGD, or TAIR live in the
latest assembly directory. Their release label comes from the
annotation name.

An annotation from any other submitter gets the date NCBI released it.
Submitter names can hold any character. One holds a slash.

release_labels in references.yaml overrides the label for some names.
--release overrides both.

An existing file is kept unless --force is given. --dry-run prints the
entries instead of writing them.

Read each new entry before you build it. Notes on caveats are written by
hand.

examples:
  uv run scripts/add.py GCF_000001405.40
  uv run scripts/add.py --dry-run --no-ensembl GCF_000001735.4
  uv run scripts/add.py --release Araport11 GCF_000001735.4
  uv run scripts/add.py NC_012920.1
"""

import functools
import http.client
import json
import re
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

from ruamel.yaml.comments import CommentedMap, CommentedSeq
from ruamel.yaml.scalarstring import DoubleQuotedScalarString

sys.path.insert(0, str(Path(__file__).resolve().parent))

import common  # noqa: E402

DATASETS = "https://api.ncbi.nlm.nih.gov/datasets/v2"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
MITO_SEARCH = (
    "{}/esearch.fcgi?db=nuccore&retmode=json&retmax=500"
    "&term=txid{}[Organism:exp]+AND+mitochondrion[filter]+AND+refseq[filter]"
)
NCBI = "https://ftp.ncbi.nlm.nih.gov/genomes/all"
ENSEMBL_REST = "https://rest.ensembl.org"
ENSEMBL = "https://ftp.ensembl.org/pub/release-{release}"
ENSEMBL_GENOMES = (
    "https://ftp.ebi.ac.uk/ensemblgenomes/pub/{division}/release-{release}"
)
VERTEBRATA = 7742
CATEGORIES = ("mito", "hemoglobin", "ribosomal", "mito_ribosomal")
MITO = re.compile(r"^(MT|Mt|MtDNA|Mito|chrM|M|mitochondrion(_genome)?)$", re.I)
PLASTID = re.compile(r"^(Pt|Pltd|API|chloroplast|plastid|apicoplast)$", re.I)
SEQUENCE_FILE = re.compile(r"\.(?:chromosome|primary_assembly)\.([^.]+)\.gff3\.gz$")


def get(url: str, attempts: int = 6) -> bytes:
    """Return the body of a URL.

    A failed request is tried again. The wait doubles after each try. It
    stops growing at a minute. A busy server such as the Ensembl FTP can
    refuse connections for longer than a few seconds. A body cut short
    resumes with an HTTP range request.
    """
    body = b""
    for attempt in range(1, attempts + 1):
        headers = {"Accept": "application/json"}
        if body:
            headers["Range"] = f"bytes={len(body)}-"
        try:
            with urllib.request.urlopen(
                common.request(url, headers), timeout=120
            ) as response:
                if response.status != 206:
                    body = b""
                return body + response.read()
        except http.client.IncompleteRead as error:
            body += error.partial
        except urllib.error.HTTPError as error:
            if error.code in (400, 404) or attempt == attempts:
                raise
        except (OSError, http.client.HTTPException):
            if attempt == attempts:
                raise
        time.sleep(min(2**attempt, 60))
    raise OSError(f"{url} failed after {attempts} attempts")


def get_json(url: str):
    return json.loads(get(url))


def listing(url: str) -> list[str]:
    """Return the entries of an FTP directory served over HTTPS."""
    html = get(url).decode("utf-8", "replace")
    return [name for name in re.findall(r'href="([^"?/][^"]*)"', html)]


def checksums(url: str) -> dict[str, str]:
    """Return the file names and values of an md5 or Ensembl checksum file."""
    found = {}
    for line in get(url).decode().splitlines():
        field = line.split()
        if len(field) == 2:
            found[field[1].removeprefix("./")] = field[0]
        elif len(field) == 3:
            # Ensembl pads the BSD sum with zeros. cksum -o 1 does not.
            found[field[2]] = f"{int(field[0])} {int(field[1])}"
    return found


def dataset_report(accession: str) -> dict:
    """Return the NCBI Datasets report of a current or replaced assembly."""
    for query in ("", "?filters.assembly_version=all_assemblies"):
        url = f"{DATASETS}/genome/accession/{accession}/dataset_report{query}"
        if reports := get_json(url).get("reports"):
            return reports[0]
    raise SystemExit(f"NCBI Datasets has no assembly {accession}")


def lineage(taxid: int) -> list[int]:
    nodes = get_json(f"{DATASETS}/taxonomy/taxon/{taxid}")["taxonomy_nodes"]
    return list(nodes[0]["taxonomy"].get("lineage", [])) + [taxid]


def release_label(info: dict, labels: dict | None = None) -> str:
    """Return the release label of the annotation_info of a dataset report.

    The label comes from the name. GCF_000001405.40-RS_2026_11 gives
    RS_2026_11. NCBI Sus scrofa Annotation Release 106 gives 106. FlyBase
    Release 6.54 gives FlyBase_6.54.

    An annotation submitted by any other submitter gives its release
    date. 2021-12-10 is one. The reference notes keep the name of the
    submitter.

    labels maps names to labels that override these.
    """
    name = info["name"]
    if labels and name in labels:
        return labels[name]
    if match := re.search(r"-(RS_\d{4}_\d{2})$", name):
        return match.group(1)
    if match := re.search(r"Annotation Release (\d+)$", name):
        return match.group(1)
    if name.startswith("Annotation submitted by "):
        return info["release_date"]
    words = [word for word in name.split() if word != "Release"]
    return "_".join(words)


def genbank_report(accession: str) -> CommentedMap:
    """Return the assembly report entry of a GenBank assembly."""
    digits = accession[4:13]
    base = f"{NCBI}/GCA/{digits[0:3]}/{digits[3:6]}/{digits[6:9]}/"
    (directory,) = [e for e in listing(base) if e.startswith(f"{accession}_")]
    directory = f"{base}{directory.rstrip('/')}/"
    md5 = checksums(f"{directory}md5checksums.txt")
    (name,) = [n for n in md5 if n.endswith("_assembly_report.txt")]
    return CommentedMap(url=f"{directory}{name}", md5=md5[name])


def refseq_directory(report: dict) -> tuple[str, bool]:
    """Return the directory of the annotation files and whether it is pinned.

    A pinned directory is an annotation release of NCBI. The latest
    directory of the assembly is used otherwise. A release can name an
    older version of the assembly. Its files then belong to that version.
    The latest directory is used instead.
    """
    accession = report["accession"]
    taxid = report["organism"]["tax_id"]
    name = report["annotation_info"]["name"]
    candidates = []
    if match := re.search(r"-RS_\d{4}_\d{2}$", name):
        candidates.append(f"{NCBI}/annotation_releases/{taxid}/{name}/")
    elif match := re.search(r"Annotation Release (\d+)$", name):
        candidates.append(f"{NCBI}/annotation_releases/{taxid}/{match.group(1)}/")
    digits = accession[4:13]
    latest = f"{NCBI}/GCF/{digits[0:3]}/{digits[3:6]}/{digits[6:9]}/"
    for pinned, base in [(True, url) for url in candidates] + [(False, latest)]:
        try:
            entries = listing(base)
        except urllib.error.HTTPError:
            continue
        if any(
            entry.startswith(f"{accession}_") and entry.endswith("_genomic.gff.gz")
            for entry in entries
        ):
            return base, pinned
        for entry in entries:
            if entry.startswith(f"{accession}_"):
                return f"{base}{entry.rstrip('/')}/", pinned
    raise SystemExit(f"no annotation directory of {accession}")


def assembly_report(url: str) -> list[list[str]]:
    rows = []
    for line in get(url).decode().splitlines():
        if line and not line.startswith("#"):
            rows.append(line.split("\t"))
    return rows


def same_sequences(first: str, second: str) -> bool:
    """Return whether two assembly reports list the same GenBank sequences.

    A GenBank sequence accession gets a new version whenever its sequence
    changes. Two assemblies with the same accessions hold the same sequences.
    """

    def sequences(url: str) -> list[str]:
        return sorted(row[4] for row in assembly_report(url) if len(row) > 4)

    return sequences(first) == sequences(second)


def organelle(rows: list[list[str]], kinds: tuple[str, ...]) -> list[str] | None:
    """Return the report row of a mitochondrion or plastid."""
    for row in rows:
        if len(row) > 6 and row[3] in kinds:
            return row
    return None


def flow(values) -> CommentedSeq:
    seq = CommentedSeq(values)
    seq.fa.set_flow_style()
    return seq


def member_source(taxid: int, manifest: dict) -> str:
    for name, source in manifest["members"].items():
        if taxid in (source.get("taxa") or []):
            return name
    return "blast"


def categories(mito: str | None, taxa: list[int]) -> CommentedSeq:
    wanted = [
        category
        for category in CATEGORIES
        if (category != "mito" or mito)
        and (category != "hemoglobin" or VERTEBRATA in taxa)
    ]
    return flow(wanted)


def with_reference(ref: CommentedMap, reference: str | None) -> CommentedMap:
    """Name the curated bundle that a blast entry searches.

    The name goes after members.
    """
    if reference and ref["members"] == "blast":
        ref.insert(list(ref).index("members") + 1, "blast_reference", reference)
    return ref


def entry(
    report: dict,
    accession: str,
    name: str,
    aliases: list[str],
    source: str,
    release: str,
    mito: str | None,
    plastid: str | None,
    members: str,
    taxa: list[int],
    notes: list[str],
    files: dict,
) -> CommentedMap:
    ref = CommentedMap()
    ref["organism"] = report["organism"]["organism_name"]
    ref["taxid"] = report["organism"]["tax_id"]
    ref["assembly"] = CommentedMap(
        accession=accession, name=name, aliases=flow([a for a in aliases if a])
    )
    # YAML reads 106 as a number and 2021-12-10 as a date. Quotes keep them text.
    quoted = re.fullmatch(r"[0-9-]+", release)
    label = DoubleQuotedScalarString(release) if quoted else release
    ref["annotation"] = CommentedMap(source=source, release=label)
    ref["mito"] = mito
    if plastid:
        ref["plastid"] = plastid
    ref["members"] = members
    ref["categories"] = categories(mito, taxa)
    if notes:
        ref["notes"] = notes
    ref["files"] = files
    return ref


def refseq_entry(report: dict, manifest: dict, release: str | None) -> tuple:
    accession = report["accession"]
    info = report["assembly_info"]
    directory, pinned = refseq_directory(report)
    md5 = checksums(f"{directory}md5checksums.txt")

    def file(suffix: str) -> CommentedMap:
        (name,) = [n for n in md5 if n.startswith(accession) and n.endswith(suffix)]
        return CommentedMap(url=f"{directory}{name}", md5=md5[name])

    report_file = file("_assembly_report.txt")
    rows = assembly_report(report_file["url"])
    notes = []
    if not pinned:
        notes.append(
            f"RefSeq takes this annotation from {report['annotation_info']['name']}. "
            "NCBI serves it from the latest assembly directory. A new release "
            "replaces the files there."
        )
    mito = None
    if row := organelle(rows, ("Mitochondrion",)):
        if row[6] != "na":
            mito = row[6]
        else:
            notes.append(
                f"The GenBank assembly includes the mitochondrial genome {row[4]}. "
                "The RefSeq annotation leaves it out. It has no mito list."
            )
    else:
        notes.append("The assembly has no mitochondrial sequence. It has no mito list.")
    row = organelle(rows, ("Chloroplast", "Plastid", "Apicoplast"))
    plastid = row[6] if row and row[6] != "na" else None

    taxid = report["organism"]["tax_id"]
    taxa = lineage(taxid)
    members = member_source(taxid, manifest)
    labels = manifest.get("release_labels") or {}
    label = release or release_label(report["annotation_info"], labels)
    bundle = refseq_bundle(report, label)
    files = CommentedMap(annotation=file("_genomic.gff.gz"))
    files["assembly_report"] = report_file
    # BLAST searches the proteins of its own targets and of the human reference.
    if members == "blast" or bundle == manifest["blast"]["human"]:
        files["proteins"] = file("_protein.faa.gz")
    ref = entry(
        report,
        accession,
        info["assembly_name"],
        [report.get("paired_accession"), info.get("synonym")],
        "RefSeq",
        label,
        mito,
        plastid,
        members,
        taxa,
        notes,
        files,
    )
    with_reference(ref, common.blast_reference(taxa, manifest))
    return bundle, ref, taxa


def refseq_bundle(report: dict, label: str) -> str:
    """Return the bundle ID of the RefSeq annotation of a dataset report."""
    return f"{report.get('paired_accession') or report['accession']}/RefSeq-{label}"


def mito_bundle(accession: str) -> str:
    """Return the bundle ID of a RefSeq mitochondrial genome."""
    return f"{accession}/RefSeq"


def summaries(ids: list[str]) -> list[dict]:
    """Return the E-utilities summaries of nuccore records."""
    url = f"{EUTILS}/esummary.fcgi?db=nuccore&retmode=json&id={','.join(ids)}"
    result = get_json(url)["result"]
    return [result[uid] for uid in result["uids"]]


def mito_records(taxid: int) -> list[str]:
    """Return the RefSeq mitochondrial genomes of a taxon.

    The taxa under it count too. A species then gets the genomes of its
    subspecies.
    """
    ids = get_json(MITO_SEARCH.format(EUTILS, taxid))["esearchresult"]["idlist"]
    if not ids:
        return []
    return sorted(
        doc["accessionversion"]
        for doc in summaries(ids)
        if doc["accessionversion"].startswith("NC_")
        and doc.get("genome") == "mitochondrion"
    )


def mito_entry(accession: str) -> tuple[str, CommentedMap]:
    """Return the bundle ID and entry of a RefSeq mitochondrial genome."""
    (doc,) = summaries([accession])
    ref = CommentedMap()
    ref["organism"] = doc["organism"]
    ref["taxid"] = int(doc["taxid"])
    ref["assembly"] = CommentedMap(
        accession=accession, name=accession, aliases=flow([])
    )
    ref["annotation"] = CommentedMap(source="RefSeq", release="mito")
    ref["mito"] = accession
    ref["members"] = None
    ref["categories"] = flow(["mito"])
    ref["notes"] = [
        f'NCBI titles the record "{doc["title"]}". It is kept apart from the '
        "assemblies of the species. Its genes keep the GeneIDs of the record."
    ]
    url = f"{EUTILS}/efetch.fcgi?db=nuccore&id={accession}&rettype=gff3&retmode=text"
    ref["files"] = CommentedMap(
        annotation=CommentedMap(url=url, file=f"{accession}.gff3")
    )
    return mito_bundle(accession), ref


def ensembl_genome(taxid: int, genbank: str) -> dict | None:
    """Return the Ensembl genome with the accession number of genbank."""
    try:
        genomes = get_json(f"{ENSEMBL_REST}/info/genomes/taxonomy/{taxid}")
    except urllib.error.HTTPError:
        return None
    number = genbank.split(".")[0]
    matches = [
        genome
        for genome in genomes
        if (genome.get("assembly_accession") or "").split(".")[0] == number
    ]
    matches.sort(key=lambda genome: genome["division"] != "EnsemblVertebrates")
    return matches[0] if matches else None


@functools.cache
def ensembl_folders(base: str, division: str) -> dict[str, str]:
    """Return the folder of each genome of an Ensembl Genomes release.

    Ensembl Genomes groups many small genomes into collections. Their
    files sit in the folder of the collection.
    """
    folders = {}
    for line in get(f"{base}/species_{division}.txt").decode().splitlines()[1:]:
        field = line.split("\t")
        if len(field) < 14:
            continue
        name = field[1]
        if match := re.match(r"(.+_collection)_core_", field[13]):
            folders[name] = f"{match.group(1)}/{name}"
        else:
            folders[name] = name
    return folders


def ensembl_entry(report: dict, refseq: CommentedMap, taxa: list[int]) -> tuple | None:
    genbank = report.get("paired_accession")
    genome = genbank and ensembl_genome(report["organism"]["tax_id"], genbank)
    if not genome:
        return None
    division = genome["division"]
    name = genome["name"]
    if division == "EnsemblVertebrates":
        release = str(get_json(f"{ENSEMBL_REST}/info/data")["releases"][0])
        base = ENSEMBL.format(release=release)
        source = "Ensembl"
        folder = name
    else:
        release = str(get_json(f"{ENSEMBL_REST}/info/eg_version")["version"])
        short = division.removeprefix("Ensembl").lower()
        base = ENSEMBL_GENOMES.format(division=short, release=release)
        source = division
        folder = ensembl_folders(base, division).get(name, name)

    gff3 = f"{base}/gff3/{folder}/"
    sums = checksums(f"{gff3}CHECKSUMS")
    (annotation,) = [
        file
        for file in sums
        if re.search(r"\.[0-9]+\.gff3\.gz$", file)
        and not re.search(r"\.(chr|abinitio|chromosome|primary_assembly)\.", file)
    ]
    sequences = [m.group(1) for file in sums if (m := SEQUENCE_FILE.search(file))]
    mito = next((s for s in sequences if MITO.match(s)), None)
    plastid = next((s for s in sequences if PLASTID.match(s)), None)
    notes = []
    if refseq["mito"] and not mito:
        notes.append("Ensembl has no mitochondrial sequence file. It has no mito list.")

    files = CommentedMap(
        annotation=CommentedMap(url=f"{gff3}{annotation}", sum=sums[annotation])
    )
    accession = genome["assembly_accession"]
    files["assembly_report"] = genbank_report(accession)
    names = [report["accession"], genome.get("assembly_ucsc")]
    names += [alias for alias in refseq["assembly"]["aliases"] if alias != accession]
    home = genbank
    if accession != genbank and not same_sequences(
        files["assembly_report"]["url"], genbank_report(genbank)["url"]
    ):
        home = accession
        notes.append(
            f"Ensembl annotates {accession}. The RefSeq assembly pairs with "
            f"{genbank}. The two hold different sequences. The entries share no "
            "aliases."
        )
        names = [genome.get("assembly_ucsc")]
    if refseq["members"] == "blast":
        pep = f"{base}/fasta/{folder}/pep/"
        peps = checksums(f"{pep}CHECKSUMS")
        (proteins,) = [file for file in peps if file.endswith(".pep.all.fa.gz")]
        files["proteins"] = CommentedMap(url=f"{pep}{proteins}", sum=peps[proteins])
    ref = entry(
        report,
        accession,
        genome["assembly_name"],
        names,
        source,
        release,
        mito,
        plastid,
        refseq["members"],
        taxa,
        notes,
        files,
    )
    with_reference(ref, refseq.get("blast_reference"))
    aliases = list(dict.fromkeys(ref["assembly"]["aliases"]))
    ref["assembly"]["aliases"] = flow(aliases)
    return f"{home}/{source}-{release}", ref


def share_aliases(refseq: CommentedMap, ensembl: CommentedMap) -> None:
    """Give the RefSeq entry the names that only Ensembl knows.

    Ensembl lists the RefSeq accession only when the two assemblies hold the
    same sequences. Only then do they share names. RefSeq pairs with one
    GenBank version. Ensembl can annotate another. That version is one of
    the names.
    """
    accession = refseq["assembly"]["accession"]
    if accession not in ensembl["assembly"]["aliases"]:
        return
    aliases = list(refseq["assembly"]["aliases"])
    for alias in [ensembl["assembly"]["accession"], *ensembl["assembly"]["aliases"]]:
        if alias and alias not in aliases and alias != accession:
            aliases.append(alias)
    refseq["assembly"]["aliases"] = flow(aliases)


def main() -> None:
    cli = common.parser(__doc__)
    cli.add_argument(
        "accessions",
        nargs="+",
        metavar="ACCESSION",
        help="A RefSeq assembly or mitochondrial genome.",
    )
    cli.add_argument(
        "--release",
        metavar="LABEL",
        help="The release label of the RefSeq bundle. It overrides the label "
        "from the annotation name.",
    )
    cli.add_argument(
        "--no-ensembl", action="store_true", help="Do not look for an Ensembl twin."
    )
    cli.add_argument(
        "--force", action="store_true", help="Overwrite existing reference files."
    )
    cli.add_argument(
        "--dry-run", action="store_true", help="Print the entries. Write nothing."
    )
    args = cli.parse_args()
    manifest = common.load_manifest()

    entries = []
    for accession in args.accessions:
        if accession.startswith("NC_"):
            entries.append(mito_entry(accession))
            continue
        report = dataset_report(accession)
        bundle, ref, taxa = refseq_entry(report, manifest, args.release)
        entries.append((bundle, ref))
        if not args.no_ensembl and (twin := ensembl_entry(report, ref, taxa)):
            entries.append(twin)
            share_aliases(ref, twin[1])

    handler = common.yaml()
    for bundle, ref in entries:
        path = common.REFERENCES / f"{bundle}.yaml"
        if args.dry_run:
            print(f"# {path.name}")
            handler.dump(ref, sys.stdout)
        elif path.exists() and not args.force:
            print(f"kept     {path}")
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            handler.dump(ref, path)
            print(f"wrote    {path}")


if __name__ == "__main__":
    main()
