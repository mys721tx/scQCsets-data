# SPDX-License-Identifier: GPL-3.0-or-later
import gzip

import pytest

import build
import members
from lib import common


@pytest.fixture
def root(tmp_path, monkeypatch):
    """Point the scripts at an empty repository in a temporary directory."""
    (tmp_path / "raw").mkdir()
    for module in (common, build, members):
        monkeypatch.setattr(module, "ROOT", tmp_path)
    monkeypatch.setattr(common, "RAW", tmp_path / "raw")
    monkeypatch.setattr(common, "MANIFEST", tmp_path / "references.yaml")
    monkeypatch.setattr(common, "REFERENCES", tmp_path / "references")
    return tmp_path


def write_gz(path, text):
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write(text)
    return path


def gff(*rows):
    """Return GFF3 text from rows of nine fields."""
    return "".join("\t".join(map(str, row)) + "\n" for row in rows)
