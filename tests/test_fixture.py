# SPDX-License-Identifier: GPL-3.0-or-later
import fixture
from lib import common

HEADER = "\t".join(fixture.HEADER) + "\n"


def test_parts_merge_into_the_fixture(root, monkeypatch):
    monkeypatch.setattr(fixture, "PARTS", root / "raw" / "fixture")
    common.yaml().dump({"resources": {}}, root / "references.yaml")
    for bundle in ("G/A", "G/B", "H/C"):
        path = root / "references" / f"{bundle}.yaml"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("files: {}\n")
    out = root / "fixture" / "genomes.tsv"
    out.parent.mkdir()
    out.write_text(
        HEADER
        + "G__OLD\tg0\tOld\tprotein_coding\tmito\n"
        + "G/A\tg1\tRPL5\tprotein_coding\tribosomal\n"
        + "H/C\tg9\tHBA\tprotein_coding\themoglobin\n"
    )

    def rows(bundle, ref):
        return [(bundle, "g2", "", "lncRNA", "")]

    monkeypatch.setattr(fixture, "bundle_rows", rows)
    assert fixture.write_part("G/B", {}) == 1
    assert fixture.write_part("G/A", {}) == 1
    assert (root / "raw" / "fixture" / "G" / "B.tsv").exists()
    assert not list((root / "raw" / "fixture").glob("**/*.tmp"))
    assert fixture.merge(out) == 3
    # New rows replace old ones. Unknown bundles are dropped. The order
    # follows references/.
    assert out.read_text() == (
        HEADER
        + "G/A\tg2\t\tlncRNA\t\n"
        + "G/B\tg2\t\tlncRNA\t\n"
        + "H/C\tg9\tHBA\tprotein_coding\themoglobin\n"
    )
    assert not list((root / "raw" / "fixture").glob("**/*.tsv"))
    # A merge without parts keeps the rows.
    assert fixture.merge(out) == 3
