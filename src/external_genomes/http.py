"""A polite HTTP client with an on-disk cache, so a rerun of the catalog repeats no request."""
import hashlib
import http.client
import json
import os
import socket
import threading
import time
import urllib.error
import urllib.request
from pathlib import Path

USER_AGENT = "chrombase-external-catalog (+https://github.com/conchoecia/chrombase)"


class Client:
    def __init__(self, cache_dir, min_interval=0.5, retries=4, timeout=60, offline=False):
        self.cache = Path(cache_dir) if cache_dir else None
        if self.cache:
            self.cache.mkdir(parents=True, exist_ok=True)
        self.min_interval = min_interval
        self.retries = retries
        self.timeout = timeout
        self.offline = offline
        self._last = 0.0
        self._lock = threading.Lock()

    def _key(self, url, data):
        return hashlib.sha256((url + "\0" + (data or "")).encode()).hexdigest()

    def get(self, url, data=None, headers=None, allow_missing=False):
        """Return the body as text, or None for a 404 or 410 when allow_missing is set.

        Other errors raise and are never cached: a server that starts refusing
        requests (403) must not leave a cache full of "missing" answers.
        """
        path = self.cache / self._key(url, data) if self.cache else None
        if path and path.exists():
            cached = json.loads(path.read_text())
            return cached["body"]
        if self.offline:
            raise LookupError(f"not in the cache and offline: {url}")
        body = self._fetch(url, data, headers or {}, allow_missing)
        if path:
            tmp = path.with_suffix(f".{threading.get_ident()}.tmp")
            tmp.write_text(json.dumps({"url": url, "data": data, "body": body}))
            os.replace(tmp, path)
        return body

    def get_json(self, url, data=None, allow_missing=False):
        headers = {"Content-Type": "application/json"} if data else {}
        body = self.get(url, data, headers, allow_missing)
        return None if body is None else json.loads(body)

    def _fetch(self, url, data, headers, allow_missing):
        for attempt in range(self.retries + 1):
            with self._lock:                         # space out request starts across threads
                wait = self._last + self.min_interval - time.monotonic()
                if wait > 0:
                    time.sleep(wait)
                self._last = time.monotonic()
            request = urllib.request.Request(url, data=data.encode() if data else None,
                                             headers={"User-Agent": USER_AGENT, **headers})
            try:
                with urllib.request.urlopen(request, timeout=self.timeout) as response:
                    return response.read().decode("utf-8", errors="replace")
            except urllib.error.HTTPError as error:
                if error.code in (404, 410) and allow_missing:
                    return None
                if error.code not in (429, 500, 502, 503, 504) or attempt == self.retries:
                    raise
            except (urllib.error.URLError, TimeoutError, socket.timeout, ConnectionError,
                    http.client.IncompleteRead):   # socket.timeout is not TimeoutError before Python 3.10
                if attempt == self.retries:
                    raise
            time.sleep(min(30, 2 * 2 ** attempt))
        raise AssertionError("unreachable")
