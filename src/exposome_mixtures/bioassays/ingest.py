"""Public bioactivity, toxicogenomics, and transcriptomics data ingestion utilities.

All HTTP downloads strictly use streaming GET or POST (never HEAD) with full TLS
certificate verification (loading ``certifi.where()`` and, when configured by the
host environment, ``SSL_CERT_FILE`` / ``REQUESTS_CA_BUNDLE``).
"""

from __future__ import annotations

import hashlib
import os
import re
import ssl
import time
from pathlib import Path
from typing import Any, Mapping

import certifi
import httpx

from exposome_mixtures.io_provenance import (
    DEFAULT_TIMEOUT,
    DEFAULT_USER_AGENT,
    RETRYABLE_STATUS_CODES,
    sha256_file,
    utc_now_iso,
    write_manifest_sha256,
)


def build_verified_ssl_context() -> ssl.SSLContext:
    """Build a strict TLS context using ``certifi`` plus optional env CA bundle."""
    ctx = ssl.create_default_context(cafile=certifi.where())
    for env_var in ("SSL_CERT_FILE", "REQUESTS_CA_BUNDLE"):
        ca_path = os.environ.get(env_var)
        if ca_path and Path(ca_path).is_file():
            ctx.load_verify_locations(cafile=ca_path)
    return ctx


def stream_download(
    url: str,
    dest: str | Path,
    *,
    repo_root: str | Path,
    method: str = "GET",
    json_body: Any | None = None,
    max_retries: int = 4,
    backoff_base: float = 2.0,
    timeout: float = DEFAULT_TIMEOUT,
    chunk_size: int = 1024 * 1024,
    overwrite: bool = False,
    headers: Mapping[str, str] | None = None,
) -> dict[str, Any]:
    """Download a public file via streaming GET/POST (never HEAD) with SHA-256."""
    method_upper = method.upper()
    if method_upper not in {"GET", "POST"}:
        raise ValueError(f"Unsupported HTTP method {method!r}; use 'GET' or 'POST'.")

    target = Path(dest)
    target.parent.mkdir(parents=True, exist_ok=True)
    rel_label = target.resolve().relative_to(Path(repo_root).resolve()).as_posix()

    if target.is_file() and target.stat().st_size > 0 and not overwrite:
        return {
            "url": url,
            "method": method_upper,
            "filename": target.name,
            "relative_path": rel_label,
            "bytes": target.stat().st_size,
            "sha256": sha256_file(target),
            "retrieved_utc": utc_now_iso(),
            "status_code": 200,
            "cached": True,
        }

    merged_headers = {"User-Agent": DEFAULT_USER_AGENT}
    if headers:
        merged_headers.update(headers)
    ssl_ctx = build_verified_ssl_context()
    tmp = target.with_name(f"{target.name}.{os.getpid()}.part")
    last_err: Exception | None = None

    for attempt in range(1, max_retries + 1):
        try:
            with httpx.Client(
                verify=ssl_ctx,
                follow_redirects=True,
                timeout=httpx.Timeout(timeout, connect=30.0),
                headers=merged_headers,
            ) as client:
                req_kwargs: dict[str, Any] = {}
                if json_body is not None:
                    req_kwargs["json"] = json_body
                with client.stream(method_upper, url, **req_kwargs) as resp:
                    if resp.status_code in RETRYABLE_STATUS_CODES and attempt < max_retries:
                        wait = min(backoff_base ** (attempt - 1), 60.0)
                        time.sleep(wait)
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
                    tmp.replace(target)
                    return {
                        "url": url,
                        "method": method_upper,
                        "filename": target.name,
                        "relative_path": rel_label,
                        "bytes": n_bytes,
                        "sha256": hasher.hexdigest(),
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


def parse_geo_soft_series_text(soft_text: str) -> dict[str, Any]:
    """Extract compact structured series metadata from a GEO SOFT text record."""
    title = ""
    summary_parts: list[str] = []
    overall_design_parts: list[str] = []
    pmids: list[str] = []
    supplementary_files: list[str] = []
    sample_count = 0
    platforms: list[str] = []
    submission_date = ""
    last_update_date = ""
    status = ""
    taxids: list[str] = []

    for line in soft_text.splitlines():
        if line.startswith("!Series_title = "):
            title = line.split(" = ", 1)[1].strip()
        elif line.startswith("!Series_summary = "):
            summary_parts.append(line.split(" = ", 1)[1].strip())
        elif line.startswith("!Series_overall_design = "):
            overall_design_parts.append(line.split(" = ", 1)[1].strip())
        elif line.startswith("!Series_pubmed_id = "):
            pmids.append(line.split(" = ", 1)[1].strip())
        elif line.startswith("!Series_supplementary_file = "):
            supplementary_files.append(line.split(" = ", 1)[1].strip())
        elif line.startswith("!Series_sample_id = "):
            sample_count += 1
        elif line.startswith("!Series_platform_id = "):
            platforms.append(line.split(" = ", 1)[1].strip())
        elif line.startswith("!Series_submission_date = "):
            submission_date = line.split(" = ", 1)[1].strip()
        elif line.startswith("!Series_last_update_date = "):
            last_update_date = line.split(" = ", 1)[1].strip()
        elif line.startswith("!Series_status = "):
            status = line.split(" = ", 1)[1].strip()
        elif line.startswith("!Series_sample_taxid = "):
            taxids.append(line.split(" = ", 1)[1].strip())

    return {
        "title": title,
        "status": status,
        "submission_date": submission_date,
        "last_update_date": last_update_date,
        "sample_count": sample_count,
        "platforms": sorted(set(platforms)),
        "taxids": sorted(set(taxids)),
        "pubmed_ids": sorted(set(pmids)),
        "supplementary_files": supplementary_files,
        "summary": " ".join(summary_parts),
        "overall_design": " ".join(overall_design_parts),
    }


def parse_geo_suppl_html_sizes(html_text: str) -> list[dict[str, Any]]:
    """Parse filename and human-readable size strings from NCBI GEO FTP HTML listing."""
    entries: list[dict[str, Any]] = []
    pat = re.compile(
        r'href="([^"]+)"[^>]*>([^<]+)</a>\s+(\d{4}-\d{2}-\d{2}\s+\d{2}:\d{2})\s+([0-9.]+[KMG]?)',
        re.I,
    )
    for m in pat.finditer(html_text):
        href, name, dt_str, size_str = m.group(1), m.group(2), m.group(3), m.group(4)
        if name.startswith("Parent") or href.startswith("?") or href.endswith("/"):
            continue
        entries.append({"filename": name.strip(), "modified": dt_str.strip(), "size_label": size_str.strip()})
    return entries


def seal_raw_exp2_manifest(
    raw_dir: Path,
    manifest_path: Path,
    *,
    repo_root: Path,
    records_by_rel: Mapping[str, Mapping[str, Any]],
) -> dict[str, Any]:
    """Write deterministic SHA-256 manifest for all non-temporary files in ``data/raw_exp2``."""
    raw_files = [
        p
        for p in sorted(raw_dir.iterdir())
        if p.is_file() and not p.name.startswith("_") and not p.name.endswith(".part")
    ]
    return write_manifest_sha256(
        raw_files,
        manifest_path,
        repo_root=repo_root,
        records_by_rel=records_by_rel,
        extra_metadata={
            "stage": "EXP-2",
            "note": "Raw source files are gitignored; SHA-256 checksums verify exact provenance.",
            "head_requests_used": False,
        },
        timestamp_key="exp2_raw_manifest_utc",
    )
