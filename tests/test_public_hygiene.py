"""Public Layer-2 Repository Hygiene & Reproducibility Gate.

Strictly generic publication-hygiene checks safe for a public Git repository:
- Zero local absolute paths (macOS/Windows user directories).
- Zero personal consumer email addresses.
- Zero private cloud document/drive links.
- Zero non-finite values (NaN / Inf / -Inf) in versioned JSON and CSV files.
- Zero banned binary archives, spreadsheets, OS metadata, or font caches tracked
  in Git or placed outside gitignored ``data/raw_*/`` and ``.venv/``.
- 600 DPI physical resolution (PNG ``pHYs`` chunk) for every figure in ``figures/``.
- Strictly monotonic UTC timestamp chain across pipeline outputs once present.
- Verification of ``MANIFIESTO_SHA256.json`` root Merkle digest once present.
- Core unit tests for ``exposome_mixtures.io_provenance``.
"""

from __future__ import annotations

import csv
import json
import math
import os
import re
import struct
import subprocess
import tempfile
import zipfile
import zlib
from pathlib import Path

import openpyxl
import pytest

from exposome_mixtures import SEED, io_provenance

REPO_ROOT = Path(__file__).resolve().parents[1]

TEXT_EXTS = frozenset(
    {
        ".md",
        ".txt",
        ".py",
        ".yml",
        ".yaml",
        ".toml",
        ".json",
        ".csv",
        ".tsv",
        ".cff",
        ".bib",
        ".tex",
        ".cfg",
        ".ini",
        ".sh",
        ".sha256",
        ".svg",
    }
)
FORBIDDEN_EXTS = frozenset(
    {
        ".pptx",
        ".docx",
        ".xlsx",
        ".xls",
        ".zip",
        ".gz",
        ".tgz",
        ".tar",
        ".xpt",
        ".pyc",
        ".pyo",
        ".rgba",
    }
)
ALLOWED_PUBLIC_XLSX = frozenset({"tables/Supplementary_Tables_S1-S6.xlsx"})
EXCEL_ERROR_TOKENS = frozenset({"#NUM!", "#DIV/0!", "#VALUE!", "#NAME?", "#REF!", "#N/A"})
FORBIDDEN_NAMES = frozenset({".DS_Store", "Thumbs.db", "xcrun_db"})
EXCLUDED_DIRS = frozenset({".git", ".venv", "venv", "__pycache__", ".pytest_cache", ".ruff_cache"})
NON_FINITE_TOKENS = frozenset({"nan", "+nan", "-nan", "inf", "+inf", "-inf", "infinity", "+infinity", "-infinity"})

ALLOWED_CORRESPONDING_EMAILS = frozenset({"nodobioo@gmail.com"})
LOCAL_PATH_RE = re.compile(r"(?:/Users/[A-Za-z0-9._-]+|C:\\\\?Users\\\\?[A-Za-z0-9._-]+)", re.IGNORECASE)
PERSONAL_EMAIL_RE = re.compile(
    r"\b[A-Za-z0-9._%+-]+@(?:gmail|yahoo|hotmail|outlook|icloud)(?:\.[a-z]{2,})+\b",
    re.IGNORECASE,
)
CLOUD_DRIVE_RE = re.compile(
    r"(?:docs|drive)\.google\.com/(?:document|spreadsheets|forms|presentation|file|drive)/(?:d/|u/\d+/)?",
    re.IGNORECASE,
)
PNG_SIG = b"\x89PNG\r\n\x1a\n"
METERS_PER_INCH = 0.0254


def _is_raw_data(rel_posix: str) -> bool:
    parts = Path(rel_posix).parts
    return len(parts) >= 2 and parts[0] == "data" and parts[1].startswith("raw_")


def _iter_repo_files() -> list[tuple[Path, str]]:
    found: list[tuple[Path, str]] = []
    for dp, dns, fns in os.walk(REPO_ROOT, followlinks=False):
        dns[:] = sorted(d for d in dns if d not in EXCLUDED_DIRS)
        rel_dir = Path(dp).relative_to(REPO_ROOT).as_posix()
        for fn in sorted(fns):
            rel = fn if rel_dir == "." else f"{rel_dir}/{fn}"
            if _is_raw_data(rel):
                continue
            found.append((Path(dp) / fn, rel))
    return found


def _read_png_text_and_dpi(path: Path) -> tuple[str, tuple[float, float] | None]:
    raw = path.read_bytes()
    if len(raw) < 8 or raw[:8] != PNG_SIG:
        return "", None
    texts: list[str] = []
    dpi: tuple[float, float] | None = None
    pos = 8
    while pos + 12 <= len(raw):
        length = struct.unpack(">I", raw[pos : pos + 4])[0]
        ctype = raw[pos + 4 : pos + 8]
        data = raw[pos + 8 : pos + 8 + length]
        if ctype == b"pHYs" and length == 9:
            ppu_x, ppu_y, unit = struct.unpack(">IIB", data)
            if unit == 1:
                dpi = (ppu_x * METERS_PER_INCH, ppu_y * METERS_PER_INCH)
        elif ctype == b"tEXt":
            texts.append(data.replace(b"\x00", b": ").decode("latin-1", errors="replace"))
        elif ctype == b"zTXt":
            nul = data.find(b"\x00")
            if nul != -1 and nul + 2 <= len(data) and data[nul + 1] == 0:
                try:
                    val = zlib.decompress(data[nul + 2 :]).decode("latin-1", errors="replace")
                except zlib.error:
                    val = ""
                texts.append(data[:nul].decode("latin-1", errors="replace") + ": " + val)
        elif ctype == b"iTXt":
            nul1 = data.find(b"\x00")
            if nul1 != -1 and nul1 + 3 <= len(data):
                cflag, cmeth = data[nul1 + 1], data[nul1 + 2]
                rest = data[nul1 + 3 :]
                n2 = rest.find(b"\x00")
                if n2 != -1:
                    rest2 = rest[n2 + 1 :]
                    n3 = rest2.find(b"\x00")
                    if n3 != -1:
                        tb = rest2[n3 + 1 :]
                        if cflag == 1 and cmeth == 0:
                            try:
                                val = zlib.decompress(tb).decode("utf-8", errors="replace")
                            except zlib.error:
                                val = ""
                        else:
                            val = tb.decode("utf-8", errors="replace")
                        texts.append(data[:nul1].decode("utf-8", errors="replace") + ": " + val)
        elif ctype == b"IEND":
            break
        pos += 12 + length
    return "\n".join(texts), dpi


def _extract_pdf_header_strings(path: Path) -> str:
    raw = path.read_bytes()
    if not raw.startswith(b"%PDF-"):
        return ""
    stripped = re.sub(rb"stream\r?\n.*?\r?\n?endstream", b" ", raw, flags=re.DOTALL)
    return stripped.decode("latin-1", errors="replace")


def _read_ooxml_xml_and_rels(path: Path) -> str:
    """Return decoded text of all XML and relationship entries inside an OOXML ZIP archive."""
    with zipfile.ZipFile(path, "r") as zf:
        parts = [
            zf.read(name).decode("utf-8", errors="replace")
            for name in sorted(zf.namelist())
            if name.lower().endswith((".xml", ".rels"))
        ]
    return "\n".join(parts)


def _scan_text_hygiene(rel: str, text: str) -> list[str]:
    hits: list[str] = []
    for label, rx in (
        ("local_path", LOCAL_PATH_RE),
        ("personal_email", PERSONAL_EMAIL_RE),
        ("cloud_drive_url", CLOUD_DRIVE_RE),
    ):
        for m in rx.finditer(text):
            matched = m.group(0)
            if label == "personal_email" and matched.lower() in ALLOWED_CORRESPONDING_EMAILS:
                continue
            hits.append(f"{rel}: {label} ({matched!r})")
            break
    return hits


def test_no_local_paths_personal_emails_or_cloud_drive_urls() -> None:
    violations: list[str] = []
    self_rel = Path(__file__).resolve().relative_to(REPO_ROOT).as_posix()
    for fp, rel in _iter_repo_files():
        if rel == self_rel:
            continue
        ext = fp.suffix.lower()
        text = ""
        if ext in TEXT_EXTS or fp.name in {"LICENSE", ".gitignore", "Makefile", ".zenodo.json"}:
            text = fp.read_text(encoding="utf-8", errors="replace")
        elif ext == ".png":
            text, _ = _read_png_text_and_dpi(fp)
        elif ext == ".pdf":
            text = _extract_pdf_header_strings(fp)
        elif ext == ".xlsx" and rel in ALLOWED_PUBLIC_XLSX:
            text = _read_ooxml_xml_and_rels(fp)
        if not text:
            continue
        violations.extend(_scan_text_hygiene(rel, text))
    assert violations == [], "Public hygiene violations:\n" + "\n".join(violations)


def _find_disallowed_personal_emails(text: str) -> list[str]:
    return [
        m.group(0)
        for m in PERSONAL_EMAIL_RE.finditer(text)
        if m.group(0).lower() not in ALLOWED_CORRESPONDING_EMAILS
    ]


def test_corresponding_author_email_exemption_is_exact() -> None:
    allowed = next(iter(ALLOWED_CORRESPONDING_EMAILS))
    local_part, domain = allowed.split("@", 1)
    at = chr(64)
    assert _find_disallowed_personal_emails(f"Author <{allowed}>") == []
    assert _find_disallowed_personal_emails(f"Author <{allowed.upper()}>") == []
    assert _find_disallowed_personal_emails(f"Contact {allowed}.") == []
    for blocked in (
        f"other{at}gmail.com",
        f"researcher{at}outlook.com",
        f"{local_part}{at}yahoo.com",
        f"foo.{local_part}{at}{domain}",
        f"{local_part}{at}{domain}.mx",
    ):
        assert _find_disallowed_personal_emails(f"Contact: {allowed}, {blocked}") == [blocked]


def test_cloud_drive_regex_covers_google_workspace_urls() -> None:
    docs_host = "https://" + "docs." + "google.com"
    drive_host = "https://" + "drive." + "google.com"
    for url in (
        f"{docs_host}/document/d/SYNTHETIC/edit",
        f"{docs_host}/spreadsheets/d/SYNTHETIC/edit",
        f"{docs_host}/forms/d/SYNTHETIC/viewform",
        f"{docs_host}/presentation/d/SYNTHETIC/edit",
        f"{drive_host}/file/d/SYNTHETIC/view",
        f"{drive_host}/drive/u/0/folders/SYNTHETIC",
    ):
        assert CLOUD_DRIVE_RE.search(url) is not None, f"Expected cloud URL match for {url}"


def test_allowed_public_xlsx_xml_rels_and_cells_when_present() -> None:
    rel = "tables/Supplementary_Tables_S1-S6.xlsx"
    xlsx_path = REPO_ROOT / rel
    if not xlsx_path.is_file():
        return
    xml_text = _read_ooxml_xml_and_rels(xlsx_path)
    violations = _scan_text_hygiene(rel, xml_text)
    assert violations == [], "Workbook XML/rels hygiene violations:\n" + "\n".join(violations)

    bad_cells: list[str] = []
    wb = openpyxl.load_workbook(xlsx_path, data_only=True, read_only=True)
    try:
        for sheet_name in wb.sheetnames:
            ws = wb[sheet_name]
            for r_idx, row in enumerate(ws.iter_rows(values_only=True), 1):
                for c_idx, val in enumerate(row, 1):
                    if isinstance(val, float) and (math.isnan(val) or math.isinf(val)):
                        bad_cells.append(f"{sheet_name}!R{r_idx}C{c_idx}: {val!r}")
                    elif isinstance(val, str):
                        stripped = val.strip()
                        if stripped.upper() in EXCEL_ERROR_TOKENS or stripped.lower() in NON_FINITE_TOKENS:
                            bad_cells.append(f"{sheet_name}!R{r_idx}C{c_idx}: {val!r}")
    finally:
        wb.close()
    assert bad_cells == [], "Non-finite or Excel error cells detected:\n" + "\n".join(bad_cells[:30])


def test_no_non_finite_values_in_json_and_csv() -> None:
    bad: list[str] = []
    for fp, rel in _iter_repo_files():
        ext = fp.suffix.lower()
        if ext == ".json":
            try:
                io_provenance.read_json_strict(fp)
            except (ValueError, json.JSONDecodeError) as exc:
                bad.append(f"{rel}: {exc}")
        elif ext == ".csv":
            with fp.open("r", encoding="utf-8", newline="") as fh:
                reader = csv.reader(fh)
                for row_idx, row in enumerate(reader, 1):
                    for col_idx, cell in enumerate(row, 1):
                        if cell.strip().lower() in NON_FINITE_TOKENS:
                            bad.append(f"{rel} R{row_idx}C{col_idx}: {cell!r}")
    assert bad == [], "Non-finite values detected:\n" + "\n".join(bad[:30])


def test_no_forbidden_binaries_outside_raw_or_tracked_in_git() -> None:
    bad_disk: list[str] = []
    for fp, rel in _iter_repo_files():
        is_forbidden_ext = fp.suffix.lower() in FORBIDDEN_EXTS and rel not in ALLOWED_PUBLIC_XLSX
        if (
            fp.name in FORBIDDEN_NAMES
            or is_forbidden_ext
            or (fp.name.startswith("fontlist-") and fp.suffix.lower() == ".json")
        ):
            bad_disk.append(rel)
    assert bad_disk == [], f"Forbidden files outside data/raw_*/: {bad_disk}"

    if (REPO_ROOT / ".git").is_dir():
        proc = subprocess.run(
            ["git", "-C", str(REPO_ROOT), "ls-files", "-z"],
            capture_output=True,
            check=True,
        )
        tracked = [x.decode("utf-8", errors="replace") for x in proc.stdout.split(b"\x00") if x]
        bad_git = [
            rel
            for rel in tracked
            if _is_raw_data(rel)
            or rel.startswith(".venv/")
            or Path(rel).name in FORBIDDEN_NAMES
            or (Path(rel).suffix.lower() in FORBIDDEN_EXTS and rel not in ALLOWED_PUBLIC_XLSX)
        ]
        assert bad_git == [], f"Forbidden files tracked in Git: {bad_git}"


def test_figures_png_are_600_dpi_when_present() -> None:
    fig_dir = REPO_ROOT / "figures"
    if not fig_dir.is_dir():
        return
    pngs = sorted(fig_dir.glob("*.png"))
    if not pngs:
        return
    bad: list[str] = []
    for png in pngs:
        _, dpi = _read_png_text_and_dpi(png)
        if dpi is None:
            bad.append(f"{png.name}: missing pHYs chunk")
            continue
        dx, dy = dpi
        if not (599.0 <= dx <= 601.0 and 599.0 <= dy <= 601.0):
            bad.append(f"{png.name}: dpi=({dx:.2f}, {dy:.2f}), expected 600")
    assert bad == [], "PNG DPI errors:\n" + "\n".join(bad)


def _find_timestamp(path: Path, keys: tuple[str, ...]) -> str | None:
    if not path.is_file():
        return None
    data = io_provenance.read_json_strict(path)
    if isinstance(data, dict):
        for k in keys:
            val = data.get(k)
            if isinstance(val, str) and val:
                return val
        for nested_key in ("timestamps_utc", "provenance", "metadata"):
            sub = data.get(nested_key)
            if isinstance(sub, dict):
                for k in keys:
                    val = sub.get(k)
                    if isinstance(val, str) and val:
                        return val
    return None


def test_utc_timestamp_chain_monotonic_when_outputs_present() -> None:
    discovery_ts = _find_timestamp(
        REPO_ROOT / "results" / "exp1_discovery_2015_2016_frozen.json",
        ("discovery_frozen_utc",),
    )
    prereg_ts = _find_timestamp(
        REPO_ROOT / "preregistration" / "preregistration_protocol_v1.json",
        ("preregistration_locked_utc",),
    )
    val_manifest_ts = _find_timestamp(
        REPO_ROOT / "data" / "curated" / "manifest_nhanes_validation_sha256.json",
        ("validation_raw_manifest_utc", "generated_utc"),
    )
    val_candidates = sorted((REPO_ROOT / "results").glob("exp1_*validation*.json"))
    val_start_ts = None
    val_eval_ts = None
    for vc in val_candidates:
        val_start_ts = val_start_ts or _find_timestamp(vc, ("validation_ingest_start_utc",))
        val_eval_ts = val_eval_ts or _find_timestamp(vc, ("validation_oneshot_eval_utc",))
    exp3_candidates = sorted((REPO_ROOT / "results").glob("exp3_*.json"))
    exp3_ts = None
    for ec in exp3_candidates:
        exp3_ts = exp3_ts or _find_timestamp(ec, ("exp3_eval_utc",))

    pairs = [
        ("discovery_frozen_utc", discovery_ts, "<", "preregistration_locked_utc", prereg_ts),
        ("preregistration_locked_utc", prereg_ts, "<", "validation_ingest_start_utc", val_start_ts),
        ("validation_ingest_start_utc", val_start_ts, "<=", "validation_raw_manifest_utc", val_manifest_ts),
        ("validation_raw_manifest_utc", val_manifest_ts, "<", "validation_oneshot_eval_utc", val_eval_ts),
        ("validation_oneshot_eval_utc", val_eval_ts, "<", "exp3_eval_utc", exp3_ts),
    ]
    for k1, v1, op, k2, v2 in pairs:
        if v1 is None or v2 is None:
            continue
        t1 = io_provenance.parse_utc_iso(v1)
        t2 = io_provenance.parse_utc_iso(v2)
        if op == "<":
            assert t1 < t2, f"UTC chain violation: {k1}={v1} is not < {k2}={v2}"
        else:
            assert t1 <= t2, f"UTC chain violation: {k1}={v1} is not <= {k2}={v2}"


def test_manifest_sha256_integrity_when_present() -> None:
    manifest_path = REPO_ROOT / "MANIFIESTO_SHA256.json"
    if not manifest_path.is_file():
        return
    data = io_provenance.read_json_strict(manifest_path)
    entries = data["files"]
    assert data["file_count"] == len(entries)
    # v0.3.1 metadata-only amendments (single-author alignment) are accepted ONLY for allow-listed files
    # whose old (v0.2.0) -> new SHA-256 pair is recorded in the v0.3.1 ledger; the v0.2.0 manifest itself is
    # never rewritten, and the Merkle root below is still recomputed over the ORIGINAL sealed hashes.
    ledger: dict[str, dict[str, str]] = {}
    v031_path = REPO_ROOT / "MANIFIESTO_SHA256_v0.3.1.json"
    if v031_path.is_file():
        for rec in io_provenance.read_json_strict(v031_path).get("v020_metadata_amendments", []):
            ledger[rec["relative_path"]] = rec
    merkle_map: dict[str, str] = {}
    for entry in entries:
        rel = entry["relative_path"]
        assert rel != "MANIFIESTO_SHA256.json"
        fp = REPO_ROOT / rel
        assert fp.is_file(), f"Missing manifest file: {rel}"
        actual_sha = io_provenance.sha256_file(fp)
        if rel in ledger:
            assert ledger[rel]["origin_sha256"] == entry["sha256"], f"Ledger origin mismatch: {rel}"
            assert ledger[rel]["v031_sha256"] == actual_sha, f"Amended SHA-256 mismatch: {rel}"
            assert fp.stat().st_size == ledger[rel]["v031_bytes"], f"Amended size mismatch: {rel}"
        else:
            assert fp.stat().st_size == entry["bytes"], f"Size mismatch: {rel}"
            assert actual_sha == entry["sha256"], f"SHA-256 mismatch: {rel}"
        merkle_map[rel] = entry["sha256"]
    assert io_provenance.compute_merkle_sha256(merkle_map) == data["catalog_merkle_sha256"]


def test_io_provenance_core_contracts() -> None:
    assert SEED == 20261208
    ts1 = io_provenance.utc_now_iso()
    ts2 = io_provenance.utc_now_iso()
    assert ts1.endswith("Z") and "." in ts1
    assert io_provenance.parse_utc_iso(ts1) <= io_provenance.parse_utc_iso(ts2)

    with tempfile.TemporaryDirectory() as td:
        p = Path(td) / "sample.json"
        digest = io_provenance.write_json_strict(p, {"seed": SEED, "ok": True})
        assert digest == io_provenance.sha256_file(p)
        assert io_provenance.read_json_strict(p) == {"seed": SEED, "ok": True}

        with pytest.raises(ValueError):
            io_provenance.write_json_strict(p, {"bad": float("nan")})
        with pytest.raises(ValueError):
            io_provenance.write_json_strict(p, {"bad": float("inf")})

    with pytest.raises(ValueError, match="HEAD"):
        io_provenance.download_file("https://example.org/data.bin", Path("/tmp/unused"), method="HEAD")

    with io_provenance.make_httpx_client() as client:
        assert client.follow_redirects is True
