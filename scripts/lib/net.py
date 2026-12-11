# SPDX-License-Identifier: GPL-3.0-or-later
"""Fetch URLs with libcurl for the scripts that read the network.

get returns a short answer such as an API reply or a directory listing.
fetch writes a file to disk and reports its progress.

libcurl follows redirects. It fails a transfer that ends short of its
announced length. It also fails one that stays too slow for a minute.

A failed transfer is tried again. The next attempt resumes where the
last one stopped. A server that ignores the range makes it start over.
libcurl does not try again by itself. The wait between attempts doubles
up to a limit. A busy server such as the EBI FTP can refuse connections
for minutes. A server can also name its own wait in a Retry-After
header. The longer of the two waits wins. An answer of 400 or 404 is
final. It is not tried again.

A request to an NCBI API carries the NCBI API key when there is one.
"""

import io
import os
import time
import urllib.parse
from pathlib import Path
from typing import BinaryIO

import pycurl

from . import common
from .common import log

# The attempts and longest wait of fetch. A batch run can wait out a
# server that is down for half an hour.
ATTEMPTS = 10
LONGEST_WAIT = 300

# The attempts and longest wait of get. Its callers run while a person
# waits.
GET_ATTEMPTS = 6
GET_LONGEST_WAIT = 60

# Seconds to wait for a connection.
CONNECT_TIMEOUT = 60

# Seconds between the progress reports of fetch.
PROGRESS = 15

# A transfer slower than LOW_SPEED bytes a second for LOW_TIME seconds
# fails. It then resumes.
LOW_SPEED = 1024
LOW_TIME = 60

# The longest Retry-After wait in seconds that is kept.
LONGEST_RETRY_AFTER = 3600

# These answers do not change on a second try.
FINAL = (400, 404)


class Error(OSError):
    """A failed transfer.

    curl is the libcurl error code. code is the HTTP status of an error
    answer. It is 0 when the server sent none. retry_after is the wait in
    seconds that the server asked for. It is 0 when it asked for none.
    """

    def __init__(
        self,
        url: str,
        message: str,
        curl: int = 0,
        code: int = 0,
        retry_after: int = 0,
    ):
        super().__init__(f"{url}: {message}")
        self.url = url
        self.curl = curl
        self.code = code
        self.retry_after = retry_after


def wait(attempt: int, longest: int = LONGEST_WAIT) -> int:
    """Return the seconds to wait after an attempt."""
    return min(2**attempt, longest)


def ncbi_key() -> str:
    """Return the NCBI API key or an empty string.

    NCBI_API_KEY in the environment comes first. Otherwise the key is read
    from a line NCBI_API_KEY=KEY in .env at the top of the repository.
    .env is ignored by git. A key raises the NCBI limit from 3 to 10
    requests a second.
    """
    if key := os.environ.get("NCBI_API_KEY"):
        return key
    path = common.ROOT / ".env"
    if path.exists():
        for line in path.read_text(encoding="utf-8").splitlines():
            name, _, value = line.strip().partition("=")
            if name.strip() == "NCBI_API_KEY":
                return value.strip().strip("\"'")
    return ""


def request(url: str, accept: str | None = None) -> tuple[str, list[str]]:
    """Return the URL and headers of a request that carries the NCBI API key.

    The Datasets API takes the key in an api-key header. E-utilities takes
    it as the api_key parameter. The key is added to the request only.
    Callers that print the URL then do not print the key.
    """
    headers = [f"Accept: {accept}"] if accept else []
    key = ncbi_key()
    host = urllib.parse.urlsplit(url).hostname or ""
    if key and host == "api.ncbi.nlm.nih.gov":
        headers.append(f"api-key: {key}")
    elif key and host == "eutils.ncbi.nlm.nih.gov":
        url += ("&" if "?" in url else "?") + urllib.parse.urlencode({"api_key": key})
    return url, headers


def megabytes(size: int) -> str:
    return f"{size / 1e6:.1f} MB"


def reporter(name: str, offset: int):
    """Return a libcurl progress callback that logs every PROGRESS seconds.

    libcurl counts the bytes of this attempt. The offset adds the bytes
    of the earlier attempts.
    """
    last = time.monotonic()

    def progress(total, now, _up_total, _up_now):
        nonlocal last
        if time.monotonic() - last < PROGRESS:
            return 0
        last = time.monotonic()
        have = megabytes(offset + now)
        if total:
            log(f"  {name} {have} of {megabytes(offset + total)}")
        else:
            log(f"  {name} {have} so far")
        return 0

    return progress


def transfer(
    url: str, sink: BinaryIO, accept: str | None, offset: int, name: str | None
) -> None:
    """Write one attempt at a URL to sink from byte offset on."""
    address, headers = request(url, accept)
    curl = pycurl.Curl()
    try:
        curl.setopt(pycurl.URL, address)
        curl.setopt(pycurl.WRITEDATA, sink)
        curl.setopt(pycurl.HTTPHEADER, headers)
        curl.setopt(pycurl.FOLLOWLOCATION, True)
        curl.setopt(pycurl.FAILONERROR, True)
        curl.setopt(pycurl.CONNECTTIMEOUT, CONNECT_TIMEOUT)
        curl.setopt(pycurl.LOW_SPEED_LIMIT, LOW_SPEED)
        curl.setopt(pycurl.LOW_SPEED_TIME, LOW_TIME)
        if offset:
            curl.setopt(pycurl.RESUME_FROM_LARGE, offset)
        if name:
            curl.setopt(pycurl.NOPROGRESS, False)
            curl.setopt(pycurl.XFERINFOFUNCTION, reporter(name, offset))
        curl.perform()
    except pycurl.error as error:
        number, message = error.args
        code = retry_after = 0
        if number == pycurl.E_HTTP_RETURNED_ERROR:
            code = curl.getinfo(pycurl.RESPONSE_CODE)
            retry_after = curl.getinfo(pycurl.RETRY_AFTER)
        raise Error(url, message, number, code, retry_after) from None
    finally:
        curl.close()


def retrieve(
    url: str,
    sink: BinaryIO,
    accept: str | None,
    attempts: int,
    longest: int,
    name: str | None = None,
) -> None:
    """Write a URL to sink and try again after each failed attempt.

    name labels the progress lines. Without it nothing is logged.
    """
    for attempt in range(1, attempts + 1):
        pause = wait(attempt, longest)
        try:
            transfer(url, sink, accept, sink.tell(), name)
            return
        except Error as error:
            if error.code in FINAL or attempt == attempts:
                raise
            pause = max(pause, min(error.retry_after, LONGEST_RETRY_AFTER))
            if error.curl == pycurl.E_RANGE_ERROR:
                sink.seek(0)
                sink.truncate()
            if name:
                size = megabytes(sink.tell())
                log(f"  {name} attempt {attempt} failed at {size}. {error}")
        time.sleep(pause)


def get(
    url: str,
    accept: str | None = "application/json",
    attempts: int = GET_ATTEMPTS,
    longest: int = GET_LONGEST_WAIT,
) -> bytes:
    """Return the body of a URL."""
    buffer = io.BytesIO()
    retrieve(url, buffer, accept, attempts, longest)
    return buffer.getvalue()


def fetch(
    url: str, path: Path, accept: str | None = None, attempts: int = ATTEMPTS
) -> None:
    """Download a URL to a path. The path starts empty."""
    with open(path, "wb") as handle:
        retrieve(url, handle, accept, attempts, LONGEST_WAIT, path.name)
