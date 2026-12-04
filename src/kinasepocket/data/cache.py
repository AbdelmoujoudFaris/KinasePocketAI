"""Content-addressed cache for everything fetched from a remote database.

Two properties matter for science rather than for speed:

1. **Reproducibility** - a run can be replayed against exactly the bytes that
   were used the first time.
2. **Honest staleness** - every cached entry records the URL it came from and
   when it was retrieved, so an annotation can always be reported with its age.
   In offline mode the age is shown to the user rather than hidden.

The cache never expires entries on its own.  Callers decide what age is
acceptable for their purpose and attach a caveat when an entry is old.
"""

from __future__ import annotations

import dataclasses
import datetime as _dt
import hashlib
import json
from pathlib import Path
from typing import Any

from ..core.provenance import utc_now

__all__ = ["CacheEntry", "Cache"]


@dataclasses.dataclass(frozen=True, slots=True)
class CacheEntry:
    """A cached payload and the record of where it came from."""

    key: str
    url: str
    retrieved_at: str
    content_type: str | None
    path: Path
    sha256: str

    @property
    def age_seconds(self) -> float:
        then = _dt.datetime.fromisoformat(self.retrieved_at)
        now = _dt.datetime.now(_dt.UTC)
        return max(0.0, (now - then).total_seconds())

    @property
    def age_days(self) -> float:
        return self.age_seconds / 86400.0

    def read_bytes(self) -> bytes:
        return self.path.read_bytes()

    def read_text(self, encoding: str = "utf-8") -> str:
        return self.path.read_text(encoding=encoding)

    def read_json(self) -> Any:
        return json.loads(self.read_text())

    def to_dict(self) -> dict[str, Any]:
        return {
            "key": self.key,
            "url": self.url,
            "retrieved_at": self.retrieved_at,
            "content_type": self.content_type,
            "path": str(self.path),
            "sha256": self.sha256,
            "age_days": round(self.age_days, 3),
        }


class Cache:
    """On-disk cache keyed by a namespace plus an identifier.

    Layout::

        <root>/<namespace>/<aa>/<key>.<ext>
        <root>/<namespace>/<aa>/<key>.meta.json

    The two-character shard keeps directory sizes manageable when thousands of
    structures are cached.
    """

    def __init__(self, root: Path | str) -> None:
        self.root = Path(root)
        self.root.mkdir(parents=True, exist_ok=True)

    # ------------------------------------------------------------------ paths

    @staticmethod
    def make_key(*parts: str) -> str:
        """Stable key from arbitrary parts (case-insensitive, filesystem-safe)."""
        joined = "|".join(p.strip() for p in parts)
        digest = hashlib.sha256(joined.lower().encode("utf-8")).hexdigest()
        return digest[:32]

    def _dir(self, namespace: str, key: str) -> Path:
        return self.root / namespace / key[:2]

    def _payload_path(self, namespace: str, key: str, ext: str) -> Path:
        ext = ext.lstrip(".")
        return self._dir(namespace, key) / f"{key}.{ext}"

    def _meta_path(self, namespace: str, key: str) -> Path:
        return self._dir(namespace, key) / f"{key}.meta.json"

    # ------------------------------------------------------------------- API

    def get(self, namespace: str, key: str) -> CacheEntry | None:
        """Return the cached entry, or ``None`` when absent or inconsistent.

        An entry whose payload is missing or whose digest no longer matches is
        treated as absent rather than trusted.
        """
        meta_path = self._meta_path(namespace, key)
        if not meta_path.exists():
            return None
        try:
            meta = json.loads(meta_path.read_text(encoding="utf-8"))
            payload = Path(meta["path"])
            if not payload.exists():
                return None
            digest = hashlib.sha256(payload.read_bytes()).hexdigest()
            if digest != meta["sha256"]:
                return None
            return CacheEntry(
                key=key,
                url=meta["url"],
                retrieved_at=meta["retrieved_at"],
                content_type=meta.get("content_type"),
                path=payload,
                sha256=digest,
            )
        except (OSError, KeyError, ValueError, json.JSONDecodeError):
            return None

    def put(
        self,
        namespace: str,
        key: str,
        payload: bytes,
        *,
        url: str,
        ext: str = "dat",
        content_type: str | None = None,
        retrieved_at: str | None = None,
    ) -> CacheEntry:
        """Store ``payload`` and its provenance metadata."""
        directory = self._dir(namespace, key)
        directory.mkdir(parents=True, exist_ok=True)
        path = self._payload_path(namespace, key, ext)
        tmp = path.with_suffix(path.suffix + ".tmp")
        tmp.write_bytes(payload)
        tmp.replace(path)
        digest = hashlib.sha256(payload).hexdigest()
        entry = CacheEntry(
            key=key,
            url=url,
            retrieved_at=retrieved_at or utc_now(),
            content_type=content_type,
            path=path,
            sha256=digest,
        )
        self._meta_path(namespace, key).write_text(
            json.dumps(entry.to_dict(), indent=2), encoding="utf-8"
        )
        return entry

    def iter_entries(self, namespace: str) -> list[CacheEntry]:
        out: list[CacheEntry] = []
        base = self.root / namespace
        if not base.exists():
            return out
        for meta in base.rglob("*.meta.json"):
            key = meta.name.removesuffix(".meta.json")
            entry = self.get(namespace, key)
            if entry is not None:
                out.append(entry)
        return out

    def size_bytes(self) -> int:
        return sum(p.stat().st_size for p in self.root.rglob("*") if p.is_file())
