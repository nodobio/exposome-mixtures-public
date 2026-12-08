"""Deterministic I/O, TLS-verified HTTP provenance, SHA-256, and strict JSON utilities.

All HTTP requests use ``certifi.where()`` TLS verification (required on macOS
Python 3.12 builds), ``follow_redirects=True``, and retry with exponential
backoff. This module intentionally never issues HTTP ``HEAD`` requests because
some public scientific blob hosts stream full payloads on ``HEAD``.
"""

from __future__ import annotations

import hashlib
import json
import os
import ssl
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable, Mapping

import certifi
import httpx

DEFAULT_TIMEOUT: float = 120.0
DEFAULT_USER_AGENT: str = "exposome-mixtures/0.1.0 (academic reproducible research; Python httpx)"
RETRYABLE_STATUS_CODES: frozenset[int] = frozenset({408, 425, 429, 500, 502, 503, 504})


def utc_now_iso() -> str:
    """Return current UTC timestamp in ISO-8601 format with microsecond precision."""
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%S.%fZ")


def parse_utc_iso(stamp: str) -> datetime:
    """Parse an ISO-8601 UTC timestamp string into a timezone-aware ``datetime``."""
    normalized = stamp.strip()
    if normalized.endswith("Z"):
        normalized = normalized[:-1] + "+00:00"
    dt = datetime.fromisoformat(normalized)
    if dt.tzinfo is None:
        raise ValueError(f"Timestamp must include UTC timezone offset: {stamp!r}")
    return dt.astimezone(timezone.utc)


def sha256_bytes(data: bytes) -> str:
    """Compute lowercase hexadecimal SHA-256 digest for ``data``."""
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: str | Path, *, chunk_size: int = 1024 * 1024) -> str:
    """Compute lowercase hexadecimal SHA-256 digest of a file in streaming mode."""
    h = hashlib.sha256()
    with Path(path).open("rb") as fh:
        while True:
            buf = fh.read(chunk_size)
            if not buf:
                break
            h.update(buf)
    return h.hexdigest()


def compute_merkle_sha256(entries: Mapping[str, str]) -> str:
    """Compute deterministic root digest over sorted ``relative_path -> sha256_hex`` pairs.

    Encodes each record as ``rel_posix_utf8 + b'\\x00' + bytes.fromhex(digest_hex)``.
    """
    h = hashlib.sha256()
    for rel_posix in sorted(entries):
        digest_hex = entries[rel_posix].lower()
        h.update(rel_posix.encode("utf-8"))
        h.update(b"\x00")
        h.update(bytes.fromhex(digest_hex))
    return h.hexdigest()


def write_json_strict(
    path: str | Path,
    payload: Any,
    *,
    indent: int = 2,
    sort_keys: bool = True,
) -> str:
    """Serialize ``payload`` as strict UTF-8 JSON (``allow_nan=False``) atomically.

    Raises ``ValueError`` if any ``NaN``, ``Infinity``, or ``-Infinity`` is present.
    Returns the SHA-256 hex digest of the written bytes.
    """
    dest = Path(path)
    dest.parent.mkdir(parents=True, exist_ok=True)
    serialized = (
        json.dumps(payload, indent=indent, sort_keys=sort_keys, ensure_ascii=False, allow_nan=False)
        + "\n"
    ).encode("utf-8")
    tmp = dest.with_name(f".{dest.name}.{os.getpid()}.tmp")
    try:
        tmp.write_bytes(serialized)
        tmp.replace(dest)
    finally:
        if tmp.exists():
            tmp.unlink(missing_ok=True)
    return sha256_bytes(serialized)


def read_json_strict(path: str | Path) -> Any:
    """Load JSON rejecting non-standard ``NaN`` / ``Infinity`` constants."""

    def _reject_constant(token: str) -> Any:
        raise ValueError(f"Non-finite JSON constant {token!r} in {path}")

    text = Path(path).read_text(encoding="utf-8")
    return json.loads(text, parse_constant=_reject_constant)


def make_ssl_context() -> ssl.SSLContext:
    """Build a verified TLS context using ``certifi`` plus any configured CA bundle env var."""
    ctx = ssl.create_default_context(cafile=certifi.where())
    for env_var in ("SSL_CERT_FILE", "REQUESTS_CA_BUNDLE", "CURL_CA_BUNDLE"):
        extra_ca = os.environ.get(env_var, "").strip()
        if extra_ca and Path(extra_ca).is_file():
            ctx.load_verify_locations(cafile=extra_ca)
    return ctx


def make_httpx_client(
    *,
    timeout: float = DEFAULT_TIMEOUT,
    headers: Mapping[str, str] | None = None,
) -> httpx.Client:
    """Create a configured synchronous ``httpx.Client`` with verified TLS context."""
    merged_headers = {"User-Agent": DEFAULT_USER_AGENT}
    if headers:
        merged_headers.update(headers)
    return httpx.Client(
        verify=make_ssl_context(),
        follow_redirects=True,
        timeout=httpx.Timeout(timeout, connect=30.0),
        headers=merged_headers,
    )


def download_file(
    url: str,
    dest: str | Path,
    *,
    repo_root: str | Path | None = None,
    method: str = "GET",
    json_body: Any | None = None,
    expected_sha256: str | None = None,
    max_retries: int = 4,
    backoff_base: float = 2.0,
    timeout: float = DEFAULT_TIMEOUT,
    chunk_size: int = 1024 * 1024,
    overwrite: bool = False,
    headers: Mapping[str, str] | None = None,
) -> dict[str, Any]:
    """Download a public resource via streaming ``GET`` or ``POST`` with retry + backoff.

    Never issues ``HEAD`` requests and never records local absolute paths in the
    returned provenance dictionary.
    """
    method_upper = method.upper()
    if method_upper not in {"GET", "POST"}:
        raise ValueError(f"Unsupported HTTP method {method!r}; use 'GET' or 'POST' (never 'HEAD').")

    target = Path(dest)
    target.parent.mkdir(parents=True, exist_ok=True)
    rel_label = (
        target.resolve().relative_to(Path(repo_root).resolve()).as_posix()
        if repo_root is not None
        else target.name
    )

    if target.is_file() and target.stat().st_size > 0 and not overwrite:
        digest = sha256_file(target)
        if expected_sha256 is not None and digest != expected_sha256.lower():
            raise ValueError(
                f"Cached file checksum mismatch for {rel_label}: expected {expected_sha256}, got {digest}"
            )
        return {
            "url": url,
            "method": method_upper,
            "filename": target.name,
            "relative_path": rel_label,
            "bytes": target.stat().st_size,
            "sha256": digest,
            "retrieved_utc": utc_now_iso(),
            "status_code": 200,
            "cached": True,
        }

    tmp = target.with_name(f"{target.name}.part")
    last_err: Exception | None = None
    for attempt in range(1, max_retries + 1):
        try:
            with make_httpx_client(timeout=timeout, headers=headers) as client:
                req_kwargs: dict[str, Any] = {}
                if json_body is not None:
                    req_kwargs["json"] = json_body
                with client.stream(method_upper, url, **req_kwargs) as resp:
                    if resp.status_code in RETRYABLE_STATUS_CODES and attempt < max_retries:
                        wait = backoff_base ** (attempt - 1)
                        retry_after = resp.headers.get("Retry-After")
                        if retry_after and retry_after.isdigit():
                            wait = max(wait, float(retry_after))
                        time.sleep(min(wait, 60.0))
                        continue
                    resp.raise_for_status()
                    hasher = hashlib.sha256()
                    n_bytes = 0
                    with tmp.open("wb") as fh:
                        for chunk in resp.iter_bytes(chunk_size=chunk_size):
                            if not chunk:
                                continue
                            fh.write(chunk)
                            hasher.update(chunk)
                            n_bytes += len(chunk)
                    digest = hasher.hexdigest()
                    if expected_sha256 is not None and digest != expected_sha256.lower():
                        tmp.unlink(missing_ok=True)
                        raise ValueError(
                            f"Downloaded checksum mismatch for {rel_label}: "
                            f"expected {expected_sha256}, got {digest}"
                        )
                    tmp.replace(target)
                    return {
                        "url": url,
                        "method": method_upper,
                        "filename": target.name,
                        "relative_path": rel_label,
                        "bytes": n_bytes,
                        "sha256": digest,
                        "retrieved_utc": utc_now_iso(),
                        "status_code": resp.status_code,
                        "content_type": resp.headers.get("Content-Type", ""),
                        "cached": False,
                    }
        except (httpx.TransportError, httpx.HTTPStatusError) as exc:
            last_err = exc
            tmp.unlink(missing_ok=True)
            if isinstance(exc, httpx.HTTPStatusError):
                if exc.response.status_code not in RETRYABLE_STATUS_CODES:
                    raise
            if attempt >= max_retries:
                raise
            time.sleep(min(backoff_base ** (attempt - 1), 60.0))
        except Exception:
            tmp.unlink(missing_ok=True)
            raise

    assert last_err is not None
    raise last_err


def build_manifest_dict(
    files: Iterable[str | Path],
    *,
    repo_root: str | Path,
    records_by_rel: Mapping[str, Mapping[str, Any]] | None = None,
    extra_metadata: Mapping[str, Any] | None = None,
    timestamp_key: str = "generated_utc",
) -> dict[str, Any]:
    """Build a deterministic SHA-256 manifest dictionary using relative POSIX paths only."""
    root = Path(repo_root).resolve()
    file_entries: list[dict[str, Any]] = []
    merkle_map: dict[str, str] = {}

    for item in sorted((Path(f).resolve() for f in files), key=lambda p: p.relative_to(root).as_posix()):
        if not item.is_file():
            continue
        rel = item.relative_to(root).as_posix()
        digest = sha256_file(item)
        size = item.stat().st_size
        merkle_map[rel] = digest
        rec: dict[str, Any] = {
            "relative_path": rel,
            "bytes": size,
            "sha256": digest,
        }
        if records_by_rel and rel in records_by_rel:
            for k, v in records_by_rel[rel].items():
                if k not in {"relative_path", "bytes", "sha256"}:
                    rec[k] = v
        file_entries.append(rec)

    manifest: dict[str, Any] = {
        timestamp_key: utc_now_iso(),
        "file_count": len(file_entries),
        "total_bytes": sum(e["bytes"] for e in file_entries),
        "catalog_merkle_sha256": compute_merkle_sha256(merkle_map),
        "files": file_entries,
    }
    if extra_metadata:
        manifest.update(dict(extra_metadata))
    return manifest


def write_manifest_sha256(
    files: Iterable[str | Path],
    manifest_path: str | Path,
    *,
    repo_root: str | Path,
    records_by_rel: Mapping[str, Mapping[str, Any]] | None = None,
    extra_metadata: Mapping[str, Any] | None = None,
    timestamp_key: str = "generated_utc",
) -> dict[str, Any]:
    """Compute and atomically write a strict SHA-256 manifest JSON file."""
    manifest = build_manifest_dict(
        files,
        repo_root=repo_root,
        records_by_rel=records_by_rel,
        extra_metadata=extra_metadata,
        timestamp_key=timestamp_key,
    )
    write_json_strict(manifest_path, manifest)
    return manifest
