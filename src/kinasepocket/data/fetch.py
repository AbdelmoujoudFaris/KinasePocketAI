"""The single network boundary of the platform.

All remote access goes through :class:`Fetcher`.  Analysis modules never touch
the network; they receive already-fetched, already-cached payloads.  That makes
every external dependency auditable in one file and lets the whole platform run
in offline mode deterministically.

Privacy rule enforced here: the outgoing ``User-Agent`` is generic.  No user
name, e-mail, project name or path is ever sent to a public API.
"""

from __future__ import annotations

import dataclasses
import urllib.error
import urllib.request
from typing import Any

from ..core.config import Config
from ..core.errors import DataSourceError
from ..core.provenance import Source, utc_now
from .cache import Cache, CacheEntry

__all__ = ["FetchResult", "Fetcher"]


@dataclasses.dataclass(frozen=True, slots=True)
class FetchResult:
    """A payload plus where it came from and whether the network was used."""

    entry: CacheEntry
    from_cache: bool

    @property
    def bytes_(self) -> bytes:
        return self.entry.read_bytes()

    def text(self) -> str:
        return self.entry.read_text()

    def json(self) -> Any:
        return self.entry.read_json()

    def source(self, name: str, *, version: str | None = None, identifier: str | None = None) -> Source:
        """Provenance source describing this retrieval."""
        return Source(
            name=name,
            version=version,
            url=self.entry.url,
            identifier=identifier,
            retrieved_at=self.entry.retrieved_at,
        )


class Fetcher:
    """Cache-first HTTP client for reference databases."""

    def __init__(self, config: Config, cache: Cache | None = None) -> None:
        self.config = config
        self.cache = cache or Cache(config.cache_dir)

    def fetch(
        self,
        url: str,
        *,
        namespace: str,
        key_parts: tuple[str, ...],
        ext: str = "dat",
        accept: str | None = None,
        force_refresh: bool = False,
        max_age_days: float | None = None,
    ) -> FetchResult:
        """Return the payload for ``url``, from cache when possible.

        ``max_age_days`` refreshes an entry older than the given age when the
        network is available.  A stale entry is still returned in offline mode,
        and its age travels with it so callers can attach a caveat.
        """
        key = Cache.make_key(namespace, *key_parts)
        cached = self.cache.get(namespace, key)

        if cached is not None and not force_refresh:
            too_old = max_age_days is not None and cached.age_days > max_age_days
            if not too_old or self.config.offline:
                return FetchResult(entry=cached, from_cache=True)

        if self.config.offline:
            raise DataSourceError(
                f"offline mode: {url} is not in the cache "
                f"(namespace={namespace!r}, key={key})"
            )

        payload, content_type = self._get(url, accept=accept)
        entry = self.cache.put(
            namespace,
            key,
            payload,
            url=url,
            ext=ext,
            content_type=content_type,
            retrieved_at=utc_now(),
        )
        return FetchResult(entry=entry, from_cache=False)

    # ---------------------------------------------------------------- internal

    def _get(self, url: str, *, accept: str | None) -> tuple[bytes, str | None]:
        headers = {"User-Agent": self.config.user_agent}
        if accept:
            headers["Accept"] = accept
        request = urllib.request.Request(url, headers=headers, method="GET")
        try:
            with urllib.request.urlopen(request, timeout=self.config.request_timeout_s) as resp:
                return resp.read(), resp.headers.get("Content-Type")
        except urllib.error.HTTPError as exc:
            raise DataSourceError(f"HTTP {exc.code} for {url}: {exc.reason}") from exc
        except urllib.error.URLError as exc:
            raise DataSourceError(f"could not reach {url}: {exc.reason}") from exc
        except TimeoutError as exc:
            raise DataSourceError(
                f"timed out after {self.config.request_timeout_s}s for {url}"
            ) from exc
