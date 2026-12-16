"""Seal the v0.3.1 release manifest (metadata-only release on top of the sealed v0.2.0 core and EXP-2B v0.3.0).

Run from the repository root:  ``python scripts/05_seal_release_v031.py``

It never rewrites ``MANIFIESTO_SHA256.json`` (v0.2.0) or ``MANIFIESTO_SHA256_v0.3.0.json``. It writes
``MANIFIESTO_SHA256_v0.3.1.json`` containing

* ``files``: the files introduced by v0.3.1 (additive),
* ``v020_metadata_amendments``: old (v0.2.0 seal) -> new SHA-256 ledger for the allow-listed, non-empirical
  files whose metadata was amended (five-author canonical alignment with verified ORCIDs, release/licence notices),
* ``v030_amendments``: the same ledger for the three allow-listed v0.3.0 files that were touched,
* a hard verification (before writing) that the 30-entry preregistration lock and every other v0.2.0
  manifest entry are still byte-identical.
"""

from __future__ import annotations

import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

import exp2b_alphafold_kinome as m  # noqa: E402
from exposome_mixtures import io_provenance  # noqa: E402

RELEASE = "v0.3.1"
NEW_FILES = (
    "CHANGELOG_v0.3.1.md",
    "CITATION_v0.3.0.cff",
    "scripts/05_seal_release_v031.py",
    "tests/test_v031_release.py",
)
V020_CHANGE_NOTES = {
    "README.md": "five-author canonical alignment with verified ORCIDs; v0.3.1 release, dual-licence and preprint notices",
    "DATA_AVAILABILITY.md": "five-author canonical alignment with verified ORCIDs; v0.3.1 release and dual-licence notice",
    "CITATION.cff": "five authors with verified ORCIDs; version 0.3.1; dual-licence message; AlphaFold Kinome keywords",
    ".zenodo.json": "five creators with verified ORCIDs; version 0.3.1; EXP-2B and dual-licence description",
    "pyproject.toml": "five authors; version 0.3.1",
    "src/exposome_mixtures/plotting/tables.py": "workbook README_Index Authors/Affiliations/ORCIDs strings only (five authors)",
    "tables/Supplementary_Tables_S1-S6.xlsx": "README_Index Authors/Affiliations/ORCIDs cells only (five authors); data sheets untouched",
    "tests/test_public_hygiene.py": "manifest-integrity test accepts only ledgered, allow-listed metadata amendments; no check removed",
}
V030_CHANGE_NOTES = {
    "src/exp2b_alphafold_kinome.py": "verify_v020_sealed accepts only ledgered, allow-listed metadata amendments",
    "tests/test_exp2b_kinome.py": (
        "v0.3.0-manifest test follows the v0.3.1 amendment ledger; one firewall-pattern fragment split so the file "
        "holds no literal brand token (runtime regex unchanged)"
    ),
    "EXP2B_README.md": "anti-data-fishing scope statement, preprint caveat, v0.3.1 immutability wording",
}


def _record(rel: str, origin_sha: str, origin_bytes: int, notes: dict[str, str]) -> dict[str, object]:
    fp = REPO_ROOT / rel
    return {
        "relative_path": rel,
        "origin_sha256": origin_sha,
        "origin_bytes": origin_bytes,
        "v031_sha256": io_provenance.sha256_file(fp),
        "v031_bytes": fp.stat().st_size,
        "change": notes[rel],
    }


def build_ledgers() -> tuple[list[dict[str, object]], list[dict[str, object]], dict[str, str]]:
    v020 = io_provenance.read_json_strict(REPO_ROOT / m.V020_MANIFEST_REL)
    v030 = io_provenance.read_json_strict(REPO_ROOT / m.MANIFEST_REL)
    v020_by_rel = {e["relative_path"]: e for e in v020["files"]}
    v030_by_rel = {e["relative_path"]: e for e in v030["files"]}
    assert set(V020_CHANGE_NOTES) == set(m.V020_METADATA_AMENDABLE)
    assert set(V030_CHANGE_NOTES) == set(m.V030_AMENDABLE)
    ledger020 = [
        _record(rel, v020_by_rel[rel]["sha256"], v020_by_rel[rel]["bytes"], V020_CHANGE_NOTES)
        for rel in sorted(V020_CHANGE_NOTES)
    ]
    ledger030 = [
        _record(rel, v030_by_rel[rel]["sha256"], v030_by_rel[rel]["bytes"], V030_CHANGE_NOTES)
        for rel in sorted(V030_CHANGE_NOTES)
    ]
    # Every NON-amended v0.2.0 / v0.3.0 entry must still be byte-identical to its original seal.
    for by_rel, ledger in ((v020_by_rel, ledger020), (v030_by_rel, ledger030)):
        amended = {r["relative_path"] for r in ledger}
        for rel, entry in by_rel.items():
            if rel in amended:
                continue
            actual = io_provenance.sha256_file(REPO_ROOT / rel)
            if actual != entry["sha256"]:
                raise SystemExit(f"UNLEDGERED DRIFT (refusing to seal): {rel}")
    return ledger020, ledger030, {
        "v020_manifest_sha256": io_provenance.sha256_file(REPO_ROOT / m.V020_MANIFEST_REL),
        "v020_merkle": v020["catalog_merkle_sha256"],
        "v030_manifest_sha256": io_provenance.sha256_file(REPO_ROOT / m.MANIFEST_REL),
        "v030_merkle": v030["catalog_merkle_sha256"],
    }


def main() -> int:
    ledger020, ledger030, pins = build_ledgers()
    lock_lines = [
        ln for ln in (REPO_ROOT / m.V020_LOCK_REL).read_text(encoding="utf-8").splitlines() if ln.strip()
    ]
    for line in lock_lines:
        digest, rel = line.split(None, 1)
        if io_provenance.sha256_file(REPO_ROOT / rel.strip()) != digest:
            raise SystemExit(f"preregistration lock violated: {rel.strip()}")
    extra = {
        "release": RELEASE,
        "seed": m.SEED,
        "scope": (
            "metadata-only release: lists ONLY files introduced by v0.3.1; amended v0.2.0/v0.3.0 files are "
            "recorded in the two amendment ledgers (origin SHA-256 = original seal); no empirical artefact changed"
        ),
        "previous_manifests": [
            {
                "file": m.V020_MANIFEST_REL,
                "file_sha256": pins["v020_manifest_sha256"],
                "catalog_merkle_sha256": pins["v020_merkle"],
                "preregistration_lock_sha256": io_provenance.sha256_file(REPO_ROOT / m.V020_LOCK_REL),
                "preregistration_lock_entries_verified": len(lock_lines),
            },
            {
                "file": m.MANIFEST_REL,
                "file_sha256": pins["v030_manifest_sha256"],
                "catalog_merkle_sha256": pins["v030_merkle"],
            },
        ],
        "v020_metadata_amendments": ledger020,
        "v030_amendments": ledger030,
        "v020_entries_total": len(io_provenance.read_json_strict(REPO_ROOT / m.V020_MANIFEST_REL)["files"]),
        "v020_entries_byte_identical": len(io_provenance.read_json_strict(REPO_ROOT / m.V020_MANIFEST_REL)["files"])
        - len(ledger020),
        "authorship": (
            "Five authors (canonical, all ORCIDs verified): Jorge Luis Estrada-Cendón (corresponding; ORCID 0009-0005-2096-7475), "
            "Aldo Cruz-Vázquez (0009-0000-0058-4518), Hiram Torres-Alva (0009-0003-2481-1801), "
            "Noelia Monserrat Méndez-García (0009-0004-1200-3492), Scarlett Castañeda-López (0009-0004-0398-6941) (BUAP, Puebla, Mexico)"
        ),
        "licenses": m.LICENSE_BLOCK,
        "excludes": ["MANIFIESTO_SHA256_v0.3.1.json", ".git/", ".venv/", "data/raw_*/", "__pycache__/"],
    }
    files = [REPO_ROOT / rel for rel in NEW_FILES]
    man = io_provenance.write_manifest_sha256(
        files,
        REPO_ROOT / m.V031_MANIFEST_REL,
        repo_root=REPO_ROOT,
        extra_metadata=extra,
        timestamp_key="generated_utc",
    )
    print(
        f"sealed {m.V031_MANIFEST_REL}: {man['file_count']} new files, "
        f"merkle {man['catalog_merkle_sha256']}; ledgers {len(ledger020)}+{len(ledger030)}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
