# SPDX-License-Identifier: GPL-3.0-or-later
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

import pytest

import download

PAYLOAD = bytes(range(256)) * 64


class Flaky(BaseHTTPRequestHandler):
    """Serve PAYLOAD. The first full response stops halfway."""

    served = 0

    def do_GET(self):
        start = 0
        if value := self.headers.get("Range"):
            start = int(value.removeprefix("bytes=").rstrip("-"))
            self.send_response(206)
            self.send_header(
                "Content-Range", f"bytes {start}-{len(PAYLOAD) - 1}/{len(PAYLOAD)}"
            )
        else:
            self.send_response(200)
        body = PAYLOAD[start:]
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        Flaky.served += 1
        if start == 0 and Flaky.served == 1:
            body = body[: len(body) // 2]
            self.close_connection = True
        self.wfile.write(body)

    def log_message(self, *args):
        pass


@pytest.fixture
def server():
    Flaky.served = 0
    try:
        httpd = ThreadingHTTPServer(("127.0.0.1", 0), Flaky)
    except PermissionError:
        pytest.skip("this environment cannot open a local port")
    thread = threading.Thread(target=httpd.serve_forever, daemon=True)
    thread.start()
    yield f"http://127.0.0.1:{httpd.server_port}/file"
    httpd.shutdown()


def test_fetch_resumes_short_transfer(server, tmp_path, monkeypatch):
    monkeypatch.setattr(download.time, "sleep", lambda seconds: None)
    path = tmp_path / "file.part"
    download.fetch(server, path)
    assert path.read_bytes() == PAYLOAD
    assert Flaky.served == 2


def test_wait_doubles_up_to_five_minutes():
    waits = [download.wait(attempt) for attempt in range(1, download.ATTEMPTS)]
    assert waits == [2, 4, 8, 16, 32, 64, 128, 256, 300]


def test_digest(tmp_path):
    path = tmp_path / "x"
    path.write_bytes(b"abc")
    assert download.digest(path, "md5") == "900150983cd24fb0d6963f7d28e17f72"


def test_drop_keys(tmp_path):
    path = tmp_path / "a.json"
    path.write_text('{"responseHeader": {"QTime": 3}, "response": {"docs": ["é"]}}')
    download.drop_keys(path, ["responseHeader"])
    assert path.read_text(encoding="utf-8") == '{"response":{"docs":["é"]}}\n'
