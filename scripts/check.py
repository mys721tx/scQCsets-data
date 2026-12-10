# SPDX-License-Identifier: GPL-3.0-or-later
"""Write a review report of the lists in bundles/.

The report flags the lists a person should read. Each flag has a code.

flags:
  mito_counts    The protein-coding, rRNA, or tRNA genes of a mito list
                 differ from the expected counts of the clade. The expected
                 counts are in references.yaml. The lineage comes from the
                 NCBI Datasets API.
  twin_mismatch  The RefSeq and Ensembl lists of one assembly differ in
                 size by more than 10% and 2 genes.
  empty          A list has no genes.
  inflated       A list has more than 1.5 times the genes of the human
                 reference list. A bundle with a blast_reference is held
                 to that reference's list. Retrocopies often cause this.
  pseudogenes    More than a quarter of a list is pseudogenes.
  unnamed        More than half of a list other than mito has no Name.

A reference can list the codes it has already been reviewed for under
accepted. The report shows those flags apart from the new ones.

The exit status is 1 when --strict is given and a new flag is found.

examples:
  uv run scripts/check.py
  uv run scripts/check.py --out report.md --strict
"""

import json
import sys
import urllib.request
from collections.abc import Iterable
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import common  # noqa: E402

DATASETS = "https://api.ncbi.nlm.nih.gov/datasets/v2/taxonomy/taxon/{}"
CLASSES = ("protein_coding", "rRNA", "tRNA")


def lineage(taxid: int) -> list[int]:
    """Return the lineage of a taxon, or the taxon alone when offline."""
    try:
        with urllib.request.urlopen(
            common.request(DATASETS.format(taxid)), timeout=60
        ) as response:
            nodes = json.load(response)["taxonomy_nodes"]
    except OSError:
        return [taxid]
    return list(nodes[0]["taxonomy"].get("lineage", [])) + [taxid]


def biotype_class(biotype: str) -> str:
    if biotype == "protein_coding":
        return "protein_coding"
    if "rRNA" in biotype:
        return "rRNA"
    if "tRNA" in biotype:
        return "tRNA"
    return "other"


def read_lists(bundle: str, ref: dict) -> dict[str, list[list[str]]]:
    lists = {}
    for category in ref["categories"]:
        path = common.ROOT / "bundles" / bundle / f"{category}.tsv"
        lists[category] = common.read_tsv(path) if path.exists() else []
    return lists


def mito_flags(rows: list[list[str]], expected: dict | None) -> list[str]:
    if not expected:
        return []
    counts = {name: 0 for name in CLASSES}
    for row in rows:
        kind = biotype_class(row[2] if len(row) > 2 else "")
        if kind in counts:
            counts[kind] += 1
    wrong = [
        f"{name} {counts[name]} not {expected[name]}"
        for name in CLASSES
        if counts[name] != expected[name]
    ]
    if not wrong:
        return []
    return [f"mito_counts: {', '.join(wrong)} for {expected['name']}"]


def list_flags(
    category: str, rows: list[list[str]], human: int | None, against: str = "human"
) -> list[str]:
    """Return the flags of one list.

    human is the size of the list that this list is held to. against
    names that list in the flag. It is human or a curated reference.
    """
    flags = []
    if not rows:
        return [f"empty: {category}"]
    if human and category != "mito" and len(rows) > 1.5 * human:
        flags.append(
            f"inflated: {category} has {len(rows)} genes, {against} has {human}"
        )
    pseudo = sum("pseudogene" in row[2] for row in rows if len(row) > 2)
    if pseudo > len(rows) / 4:
        flags.append(f"pseudogenes: {pseudo} of {len(rows)} in {category}")
    unnamed = sum(not row[1] for row in rows if len(row) > 1)
    # Ensembl gives mitochondrial tRNAs no Name.
    if category != "mito" and unnamed > len(rows) / 2:
        flags.append(f"unnamed: {unnamed} of {len(rows)} in {category}")
    return flags


def twin(bundle: str, ref: dict, references: dict) -> str | None:
    """Return the RefSeq bundle of an Ensembl bundle's assembly.

    The annotations of one assembly share the folder of a bundle ID. Only
    the bundles of that folder are read.
    """
    if ref["annotation"]["source"] == "RefSeq":
        return None
    folder = bundle.split("/")[0]
    for other in references:
        if other == bundle or other.split("/")[0] != folder:
            continue
        candidate = references[other]
        if candidate["annotation"]["source"] != "RefSeq":
            continue
        if candidate["taxid"] == ref["taxid"]:
            return other
    return None


def check(
    manifest: dict, bundles: Iterable[str] | None = None
) -> list[tuple[str, dict, list[str], list[str]]]:
    """Return the sizes and flags of the bundles, or of every bundle."""
    references = manifest["references"]
    wanted = set(references if bundles is None else bundles)
    expectations = manifest["categories"]["mito"].get("expected") or []
    human_bundle = manifest["blast"]["human"]
    sizes_of: dict[str, dict[str, int]] = {}

    def list_sizes(bundle: str) -> dict[str, int]:
        if bundle not in sizes_of:
            lists = read_lists(bundle, references[bundle])
            sizes_of[bundle] = {k: len(v) for k, v in lists.items()}
        return sizes_of[bundle]

    lineages: dict[int, list[int]] = {}
    results = []
    for bundle in [bundle for bundle in references if bundle in wanted]:
        ref = references[bundle]
        lists = read_lists(bundle, ref)
        flags = []
        if "mito" in lists:
            taxa = lineages.setdefault(ref["taxid"], lineage(ref["taxid"]))
            expected = next((e for e in expectations if e["clade"] in taxa), None)
            flags += mito_flags(lists["mito"], expected)
        for category, rows in lists.items():
            held = ref.get("blast_reference")
            if not held or category not in references[held]["categories"]:
                held = human_bundle
            against = "human" if held == human_bundle else held
            flags += list_flags(category, rows, list_sizes(held).get(category), against)
        if (other := twin(bundle, ref, references)) is not None:
            theirs = read_lists(other, references[other])
            for category, rows in lists.items():
                if category not in theirs:
                    continue
                a, b = len(rows), len(theirs[category])
                if abs(a - b) > max(2, 0.1 * max(a, b)):
                    flags.append(f"twin_mismatch: {category} {a} here, {b} in {other}")
        accepted = set(ref.get("accepted") or [])
        new = [flag for flag in flags if flag.split(":")[0] not in accepted]
        old = [flag for flag in flags if flag.split(":")[0] in accepted]
        sizes = {category: len(rows) for category, rows in lists.items()}
        results.append((bundle, sizes, new, old))
    return results


def report(results: list) -> str:
    categories = ("mito", "hemoglobin", "ribosomal", "mito_ribosomal")
    flagged = [r for r in results if r[2]]
    lines = ["# scQCsets-data review", ""]
    lines.append(f"{len(results)} bundles. {len(flagged)} have new flags.")
    lines.append("")
    if flagged:
        lines += ["## New flags", ""]
        for bundle, _, new, _ in flagged:
            lines.append(f"- `{bundle}`")
            lines += [f"  - {flag}" for flag in new]
        lines.append("")
    lines += ["## Lists", ""]
    lines.append("| Bundle | " + " | ".join(categories) + " | Accepted |")
    lines.append("|---" * (len(categories) + 2) + "|")
    for bundle, sizes, _, old in results:
        cells = [str(sizes[c]) if c in sizes else "" for c in categories]
        accepted = "; ".join(old)
        lines.append(f"| `{bundle}` | " + " | ".join(cells) + f" | {accepted} |")
    return "\n".join(lines) + "\n"


def main() -> None:
    cli = common.parser(__doc__)
    cli.add_argument(
        "--out",
        type=Path,
        metavar="FILE",
        help="The file to write the report to. Without it the report is printed.",
    )
    cli.add_argument(
        "--strict", action="store_true", help="Exit with status 1 on new flags."
    )
    args = cli.parse_args()
    results = check(common.load_manifest())
    text = report(results)
    if args.out:
        args.out.write_text(text, encoding="utf-8")
    else:
        sys.stdout.write(text)
    if args.strict and any(new for _, _, new, _ in results):
        sys.exit(1)


if __name__ == "__main__":
    main()
