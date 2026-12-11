# SPDX-License-Identifier: GPL-3.0-or-later
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

import pycurl
import pytest

from lib import net

PAYLOAD = bytes(range(256)) * 64


class Flaky(BaseHTTPRequestHandler):
    """Serve PAYLOAD at /file. The first full answer stops halfway.

    The cut answer announces the full length and closes early. Any other
    path is not found.
    """

    served = 0

    def do_GET(self):
        Flaky.served += 1
        if self.path != "/file":
            self.send_error(404)
            return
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
        if start == 0 and Flaky.served == 1:
            body = body[: len(body) // 2]
            self.close_connection = True
        self.wfile.write(body)

    def log_message(self, *args):
        pass


@pytest.fixture
def server(monkeypatch):
    Flaky.served = 0
    monkeypatch.setattr(net.time, "sleep", lambda seconds: None)
    try:
        httpd = ThreadingHTTPServer(("127.0.0.1", 0), Flaky)
    except PermissionError:
        pytest.skip("this environment cannot open a local port")
    thread = threading.Thread(target=httpd.serve_forever, daemon=True)
    thread.start()
    yield f"http://127.0.0.1:{httpd.server_port}"
    httpd.shutdown()


def test_libcurl_resumes_short_transfer(server, tmp_path):
    path = tmp_path / "file.part"
    net.fetch(f"{server}/file", path)
    assert path.read_bytes() == PAYLOAD
    assert Flaky.served == 2
    assert net.get(f"{server}/file") == PAYLOAD


def test_libcurl_not_found_is_final(server):
    with pytest.raises(net.Error) as caught:
        net.get(f"{server}/missing")
    assert caught.value.code == 404
    assert Flaky.served == 1


def test_fetch_file(tmp_path, monkeypatch, capsys):
    source = tmp_path / "source.txt"
    source.write_bytes(b"genomes\n" * 100_000)
    target = tmp_path / "target.txt"
    target.write_bytes(b"stale")
    monkeypatch.setattr(net, "PROGRESS", 0)
    net.fetch(source.as_uri(), target)
    assert target.read_bytes() == source.read_bytes()
    assert "target.txt" in capsys.readouterr().err
    assert net.get(source.as_uri()) == source.read_bytes()


class Attempts:
    """Stand in for transfer. Each attempt follows the next of a script.

    A script entry is the bytes to write and the error to raise after.
    """

    def __init__(self, *script):
        self.script = list(script)
        self.offsets = []

    def __call__(self, url, sink, accept, offset, name):
        self.offsets.append(offset)
        data, error = self.script.pop(0)
        sink.write(data)
        if error:
            raise error


def partial():
    return net.Error("u", "partial", pycurl.E_PARTIAL_FILE)


@pytest.fixture
def quiet(monkeypatch):
    waits = []
    monkeypatch.setattr(net.time, "sleep", waits.append)
    return waits


def test_failed_attempt_resumes(quiet, monkeypatch, tmp_path, capsys):
    attempts = Attempts((b"ab", partial()), (b"cd", None))
    monkeypatch.setattr(net, "transfer", attempts)
    path = tmp_path / "x.part"
    net.fetch("u", path)
    assert path.read_bytes() == b"abcd"
    assert attempts.offsets == [0, 2]
    assert "x.part attempt 1 failed at 0.0 MB" in capsys.readouterr().err


def test_range_error_starts_over(quiet, monkeypatch):
    refused = net.Error("u", "no ranges", pycurl.E_RANGE_ERROR)
    attempts = Attempts((b"ab", partial()), (b"", refused), (b"abcd", None))
    monkeypatch.setattr(net, "transfer", attempts)
    assert net.get("u") == b"abcd"
    assert attempts.offsets == [0, 2, 0]


def test_not_found_is_final(quiet, monkeypatch):
    missing = net.Error("u", "404", pycurl.E_HTTP_RETURNED_ERROR, 404)
    monkeypatch.setattr(net, "transfer", Attempts((b"", missing)))
    with pytest.raises(net.Error):
        net.get("u")
    assert quiet == []


def test_get_waits_longer_after_each_refusal(quiet, monkeypatch):
    refused = net.Error("u", "refused", pycurl.E_COULDNT_CONNECT)
    monkeypatch.setattr(net, "transfer", Attempts(*[(b"", refused)] * 7))
    with pytest.raises(net.Error):
        net.get("u", attempts=7)
    assert quiet == [2, 4, 8, 16, 32, 60]


def test_retry_after_lengthens_the_wait(quiet, monkeypatch):
    busy = net.Error("u", "503", pycurl.E_HTTP_RETURNED_ERROR, 503, 120)
    flood = net.Error("u", "429", pycurl.E_HTTP_RETURNED_ERROR, 429, 10**6)
    attempts = Attempts((b"", busy), (b"", flood), (b"ok", None))
    monkeypatch.setattr(net, "transfer", attempts)
    assert net.get("u") == b"ok"
    assert quiet == [120, net.LONGEST_RETRY_AFTER]


def test_wait_doubles_up_to_five_minutes():
    waits = [net.wait(attempt) for attempt in range(1, net.ATTEMPTS)]
    assert waits == [2, 4, 8, 16, 32, 64, 128, 256, 300]


def test_error_is_an_os_error():
    assert isinstance(net.Error("u", "x"), OSError)


def test_request_ncbi_key(monkeypatch):
    monkeypatch.setenv("NCBI_API_KEY", "secret")
    url, headers = net.request("https://api.ncbi.nlm.nih.gov/datasets/v2/x")
    assert headers == ["api-key: secret"]
    assert "secret" not in url
    url, headers = net.request("https://eutils.ncbi.nlm.nih.gov/e/esearch.fcgi?db=sra")
    assert url.endswith("?db=sra&api_key=secret")
    url, headers = net.request("https://ftp.ensembl.org/pub/x", "a")
    assert headers == ["Accept: a"]
    assert "secret" not in url
    monkeypatch.delenv("NCBI_API_KEY")
    monkeypatch.setattr(net.common, "ROOT", net.Path("/nonexistent"))
    url, _ = net.request("https://eutils.ncbi.nlm.nih.gov/e")
    assert "api_key" not in url
