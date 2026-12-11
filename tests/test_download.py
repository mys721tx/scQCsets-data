# SPDX-License-Identifier: GPL-3.0-or-later
import download


def test_digest(tmp_path):
    path = tmp_path / "x"
    path.write_bytes(b"abc")
    assert download.digest(path, "md5") == "900150983cd24fb0d6963f7d28e17f72"


def test_drop_keys(tmp_path):
    path = tmp_path / "a.json"
    path.write_text('{"responseHeader": {"QTime": 3}, "response": {"docs": ["é"]}}')
    download.drop_keys(path, ["responseHeader"])
    assert path.read_text(encoding="utf-8") == '{"response":{"docs":["é"]}}\n'
