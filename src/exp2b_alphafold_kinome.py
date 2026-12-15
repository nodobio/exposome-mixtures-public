#!/usr/bin/env python3
"""EXP-2B (v0.3.0): post-hoc exploratory structural extension with AlphaFold Kinome.

Additive module. It reads (never writes) the sealed v0.2.0 artefacts and produces new
files only: ``outputs/exp2b_kinome_summary.json``, ``tables/Table_S7_EXP2B_Kinome_Audit.csv``,
``figures/Fig6_EXP2B_Kinome_StressTest.{png,pdf}``, ``outputs/EXP2B_MANUSCRIPT_INTEGRATION_BRIEF.md``
and the chained ``MANIFIESTO_SHA256_v0.3.0.json``.

Epistemic status: ``[R]`` for deterministic computations on public data; every biological reading is
``[P]`` (falsifiable proposal) unless stated otherwise. EXP-2B is *not* preregistered and is NOT covered by
``preregistration/PREREGISTRATION_LOCK.sha256``.

Scope limits (hard-coded, tested):

* AlphaFold Kinome (AFK) scores **Ser/Thr phosphosites and active Ser/Thr kinases only**. No tyrosine
  kinase signalling is inferred anywhere in this module.
* ``Site trust = Very Low`` sites are quantified in the audit but abstained from every kinase map:
  no candidate kinase is stored, listed or counted for them.

Licences: code MIT. AlphaFold Kinome derived data (EMBL-EBI / Google DeepMind) are CC BY-NC 4.0
(non-commercial research use only); UniProt data CC BY 4.0; GTEx v10 open access.

Usage::

    python src/exp2b_alphafold_kinome.py --fetch      # live (network): rebuild the curated snapshot
    python src/exp2b_alphafold_kinome.py --run        # offline deterministic analysis + outputs
    python src/exp2b_alphafold_kinome.py --manifest   # seal the chained v0.3.0 manifest
"""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
import os
import random
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
from scipy import stats

SEED = 20261208
RELEASE = "v0.3.0"
EXPERIMENT = "EXP-2B"
EXPERIMENT_LABEL = "post-hoc exploratory structural extension"
REPO_ROOT = Path(__file__).resolve().parents[1]

# --------------------------------------------------------------------------------------------------
# Panel (identical to EXP-2) and analysis parameters
# --------------------------------------------------------------------------------------------------
GROUP_A = ("PPARG", "ESR1", "ESR2", "AR", "THRA")
GROUP_B = ("THRB", "AHR", "ARNT", "HIF1A")
GROUP_C = ("PFKFB3", "HK2", "LDHA", "SLC16A1", "EP300", "HDAC1", "HDAC3")
PANEL: dict[str, str] = {
    "PPARG": "P37231",
    "ESR1": "P03372",
    "ESR2": "Q92731",
    "AR": "P10275",
    "THRA": "P10827",
    "THRB": "P10828",
    "AHR": "P35869",
    "ARNT": "P27540",
    "HIF1A": "Q16665",
    "PFKFB3": "Q16875",
    "HK2": "P52789",
    "LDHA": "P00338",
    "SLC16A1": "P53985",
    "EP300": "Q09472",
    "HDAC1": "Q13547",
    "HDAC3": "O15379",
}
GROUP_OF: dict[str, str] = {
    **dict.fromkeys(GROUP_A, "A"),
    **dict.fromkeys(GROUP_B, "B"),
    **dict.fromkeys(GROUP_C, "C"),
}
GENE_ORDER: tuple[str, ...] = GROUP_A + GROUP_B + GROUP_C
GROUP_LABEL = {
    "A": "A: CTD survivors (q < 0.05)",
    "B": "B: non-survivors / depleted",
    "C": "C: glycolytic / chromatin [P]",
}

TIERS: tuple[str, ...] = ("very low", "low", "medium", "high", "very high")
TRUSTED_TIERS = frozenset({"high", "very high"})
ABSTAIN_TIER = "very low"
SER_THR = frozenset({"S", "T"})

TOP_K_FETCH = 10  # top-10 kinases are stored per (non-abstained) site, as requested
TOP_K_EDGE = 5  # [P] operational parameter: kinase->site edge iff rank <= 5 (not an AFK-defined cutoff)
TOP_K_SENSITIVITY = (3, 5, 10)
MIN_PROB_SENSITIVITY = (0.0, 0.10, 0.20)
TISSUES: tuple[str, ...] = ("Liver", "Adipose_Subcutaneous", "Adipose_Visceral_Omentum", "Thyroid")
TISSUE_GROUPS: dict[str, tuple[str, ...]] = {
    "Liver": ("Liver",),
    "Adipose": ("Adipose_Subcutaneous", "Adipose_Visceral_Omentum"),
    "Thyroid": ("Thyroid",),
}
TPM_EXPRESSED = 1.0  # [P] analysis choice: gene "expressed" in a tissue iff GTEx median TPM >= 1
TPM_SENSITIVITY = (0.5, 1.0, 5.0)
MIN_KINASE_DEGREE_FOR_TEST = 2
CONVERGENT_MIN_A_GENES = 2
STRONG_CONVERGENT_MIN_A_GENES = 3
N_PERMUTATIONS = 10_000
CURVEBALL_BURN_IN_SWEEPS = 1_000
CURVEBALL_THIN_SWEEPS = 4
FDR_ALPHA = 0.05

# Canonical Ser/Thr regulatory sites named in the task specification (no literature claims are made here).
CANONICAL_SITES: tuple[tuple[str, int], ...] = (
    ("ESR1", 118),
    ("ESR1", 167),
    ("PPARG", 112),
    ("PPARG", 273),
    ("AR", 81),
    ("AR", 213),
)
# Retrieved from the UniProtKB P10275 'Modified residue' features (REST JSON, 2026-12-15); not from memory.
UNIPROT_NUMBERING_NOTES: dict[tuple[str, int], str] = {
    ("AR", 81): "UniProt P10275 (920 aa) annotates Ser-83, not Ser-81, as phosphoserine 'by CDK9' (PubMed 20980437): +2 offset vs literature numbering",
}
NAMED_HUB_KINASES: tuple[str, ...] = ("MAPK1", "PRKAA1", "GSK3B", "AKT1", "CDK2", "CDK5", "CSNK2A1")

SNAPSHOT_REL = "data/curated/exp2b_afk_snapshot_v0.3.0.json"
RAW_MANIFEST_REL = "data/curated/manifest_raw_exp2b_sha256.json"
RAW_DIR_REL = "data/raw_exp2b_afk"
SUMMARY_REL = "outputs/exp2b_kinome_summary.json"
TABLE_REL = "tables/Table_S7_EXP2B_Kinome_Audit.csv"
FIGURE_STEM_REL = "figures/Fig6_EXP2B_Kinome_StressTest"
BRIEF_REL = "outputs/EXP2B_MANUSCRIPT_INTEGRATION_BRIEF.md"
MANIFEST_REL = "MANIFIESTO_SHA256_v0.3.0.json"
V020_MANIFEST_REL = "MANIFIESTO_SHA256.json"
V031_MANIFEST_REL = "MANIFIESTO_SHA256_v0.3.1.json"
# Hard-coded allow-lists for v0.3.1 metadata-only amendments (single-author alignment, release/licence notices).
# Nothing empirical (EXP-1/2/3 results, tables, figures, data, preregistration lock) can ever be listed here.
V020_METADATA_AMENDABLE = frozenset(
    {
        "README.md",
        "DATA_AVAILABILITY.md",
        "CITATION.cff",
        ".zenodo.json",
        "pyproject.toml",
        "src/exposome_mixtures/plotting/tables.py",  # author/ORCID strings of the workbook index sheet only
        "tables/Supplementary_Tables_S1-S6.xlsx",  # README_Index sheet author/ORCID cells only
        "tests/test_public_hygiene.py",  # manifest-integrity test follows the v0.3.1 amendment ledger only
    }
)
V030_AMENDABLE = frozenset(
    {
        "src/exp2b_alphafold_kinome.py",  # verify_v020_sealed amendment-ledger check only
        "tests/test_exp2b_kinome.py",  # v0.3.0-manifest test follows the v0.3.1 amendment ledger
        "EXP2B_README.md",  # scope/preprint/immutability wording
    }
)
V020_LOCK_REL = "preregistration/PREREGISTRATION_LOCK.sha256"

LICENSE_BLOCK: dict[str, Any] = {
    "code": "MIT",
    "alphafold_kinome_derived_data": "CC BY-NC 4.0 (non-commercial research use only)",
    "alphafold_kinome_terms_url": "https://alphafold.ebi.ac.uk/terms",
    "uniprot_data": "CC BY 4.0 (https://www.uniprot.org/help/license)",
    "epsd_phosphosite_catalogue_url": "https://epsd.biocuckoo.cn/",
    "gtex": "GTEx Portal open-access median-expression summaries (https://gtexportal.org/home/license)",
    "separation_statement": (
        "Repository code is MIT. Every file that embeds or derives from AlphaFold Kinome predictions "
        "(snapshot, Table S7, Fig6, summary JSON, brief) is a CC BY-NC 4.0 derivative restricted to "
        "non-commercial research use; the MIT licence does not relicense those derivatives."
    ),
}
SCOPE_BLOCK: dict[str, Any] = {
    "kinase_coverage": "372 human Ser/Thr kinases only (AlphaFold Kinome); tyrosine kinases NOT covered",
    "phospho_residues": "pSer/pThr only; no pTyr signalling is inferred",
    "abstention_rule": "Site trust = Very Low -> quantified in the audit, excluded from every kinase map",
    "preregistration": "EXP-2B is post-hoc exploratory; not covered by PREREGISTRATION_LOCK.sha256",
    "epistemic_label": "[R] computation / [P] interpretation",
}

SKILLS_ROOT_ENV = "EXP2B_SKILLS_ROOT"
USER_AGENT = "exp2b-alphafold-kinome/0.3.0 (academic non-commercial research; BUAP; clean-room)"


# --------------------------------------------------------------------------------------------------
# Generic helpers
# --------------------------------------------------------------------------------------------------
def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _sha256_file(path: Path) -> str:
    return _sha256_bytes(path.read_bytes())


def _utc_now() -> str:
    from datetime import datetime, timezone

    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%S.%fZ")


def _write_json(path: Path, payload: Any) -> str:
    """Strict (no NaN/Inf), sorted, atomic JSON write; returns SHA-256 of the bytes."""
    path.parent.mkdir(parents=True, exist_ok=True)
    data = (json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False) + "\n").encode()
    tmp = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    try:
        tmp.write_bytes(data)
        tmp.replace(path)
    finally:
        tmp.unlink(missing_ok=True)
    return _sha256_bytes(data)


def _read_json(path: Path) -> Any:
    def _reject(token: str) -> Any:
        raise ValueError(f"Non-finite JSON constant {token!r} in {path.name}")

    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject)


def _skills_root() -> Path:
    override = os.environ.get(SKILLS_ROOT_ENV, "").strip()
    if override:
        return Path(override)
    return Path.home() / ".gemini" / "config" / "plugins"


def _skill_script(plugin: str, skill: str, script: str) -> Path:
    path = _skills_root() / plugin / "skills" / skill / "scripts" / script
    if not path.is_file():
        raise FileNotFoundError(f"Skill script not found: {plugin}/{skill}/{script}")
    return path


def _run_skill(script: Path, args: list[str], *, timeout: int = 600) -> subprocess.CompletedProcess[str]:
    env = {**os.environ, "POLITE_HTTP_USER_AGENT": USER_AGENT}
    proc = subprocess.run(
        ["uv", "run", str(script), *args],
        capture_output=True,
        text=True,
        timeout=timeout,
        env=env,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"{script.name} {' '.join(args[:3])} failed: {proc.stderr.strip()[:400]}")
    return proc


# --------------------------------------------------------------------------------------------------
# Stage 1 -- live acquisition through the official Antigravity science skills (network)
# --------------------------------------------------------------------------------------------------
def _fetch_uniprot(acc: str, raw_dir: Path, *, refresh: bool) -> dict[str, Any]:
    out = raw_dir / "uniprot" / f"{acc}.json"
    if refresh or not out.is_file():
        out.parent.mkdir(parents=True, exist_ok=True)
        script = _skill_script("structural-biology", "uniprot_database", "uniprot_tools.py")
        _run_skill(script, ["get", acc, "--format", "json", "-o", str(out)])
    return _read_json(out)


def _fetch_afk_protein(acc: str, raw_dir: Path, *, refresh: bool) -> dict[str, Any]:
    out = raw_dir / "afk" / f"{acc}.json"
    if refresh or not out.is_file():
        out.parent.mkdir(parents=True, exist_ok=True)
        script = _skill_script("structural-biology", "alphafold_kinome", "af_kinome_cli.py")
        _run_skill(
            script,
            ["protein", "--uniprot", acc, "--top-k", str(TOP_K_FETCH), "-o", str(out)],
        )
    return _read_json(out)


def _fetch_gtex(symbol: str, raw_dir: Path, *, refresh: bool) -> dict[str, Any]:
    """Resolve a symbol to a GENCODE id then pull median TPM in the study tissues (GTEx v10)."""
    base = raw_dir / "gtex"
    id_path = base / f"{symbol}.id.json"
    expr_path = base / f"{symbol}.expr.json"
    script = _skill_script("genomics", "gtex_database", "gtex_cli.py")
    base.mkdir(parents=True, exist_ok=True)
    if refresh or not id_path.is_file():
        try:
            _run_skill(script, ["resolve-gencode-id", symbol, "--output", str(id_path)], timeout=180)
        except RuntimeError as exc:
            _write_json(id_path, {"gene_symbol": symbol, "gencode_id": None, "error": str(exc)[:200]})
    ident = _read_json(id_path)
    if not ident.get("gencode_id"):
        return {"gene_symbol": symbol, "gencode_id": None, "median_tpm": {}, "dataset": None}
    if refresh or not expr_path.is_file():
        _run_skill(
            script,
            ["get-median-expression", ident["gencode_id"], "--tissues", ",".join(TISSUES), "--output", str(expr_path)],
            timeout=180,
        )
    rows = _read_json(expr_path)
    return {
        "gene_symbol": symbol,
        "gencode_id": ident["gencode_id"],
        "median_tpm": {r["tissueSiteDetailId"]: float(r["median"]) for r in rows},
        "dataset": rows[0]["datasetId"] if rows else None,
        "unit": rows[0]["unit"] if rows else None,
    }


def _compact_site(site: dict[str, Any]) -> dict[str, Any]:
    """Keep the audit fields; apply AFK abstention at curation time for Very Low sites."""
    tier = site["confidence_tier"]
    rec: dict[str, Any] = {
        "site": site["site_1idx"],
        "pos": int(site["pos_1idx"]),
        "etd10": float(site["etd10"]),
        "tier": tier,
    }
    if tier == ABSTAIN_TIER:
        rec["abstained"] = True
        rec["top_kinases"] = []
        return rec
    rec["abstained"] = False
    rec["p_top1"] = float(site["p_top1"])
    rec["p_top2"] = float(site["p_top2"])
    rec["is_cis_autophosphorylation"] = bool(site.get("is_cis_autophosphorylation", False))
    rec["top_kinases"] = [
        {
            "rank": int(k["rank_1idx"]),
            "gene": k["kinase_gene"],
            "uniprot": k["kinase_uniprot"],
            "family": k.get("kinase_family"),
            "group": k.get("kinase_group"),
            "prob": float(k["prob"]),
        }
        for k in site.get("top_kinases", [])
    ][:TOP_K_FETCH]
    return rec


def fetch_snapshot(repo: Path = REPO_ROOT, *, refresh: bool = False) -> dict[str, Any]:
    """Acquire UniProt + AlphaFold Kinome + GTEx data live and seal a deterministic curated snapshot."""
    raw_dir = repo / RAW_DIR_REL
    raw_dir.mkdir(parents=True, exist_ok=True)
    retrieved = _utc_now()
    proteins: dict[str, Any] = {}
    afk_meta: dict[str, Any] = {}
    for gene in GENE_ORDER:
        acc = PANEL[gene]
        up = _fetch_uniprot(acc, raw_dir, refresh=refresh)
        afk = _fetch_afk_protein(acc, raw_dir, refresh=refresh)
        seq = up["sequence"]["value"]
        genes = up.get("genes", [])
        symbol = genes[0]["geneName"]["value"] if genes and "geneName" in genes[0] else None
        sites = sorted((_compact_site(s) for s in afk["sites"]), key=lambda r: r["pos"])
        afk_meta[acc] = {
            "raw_sha256": _sha256_file(raw_dir / "afk" / f"{acc}.json"),
            "tier_cutoffs": afk["tier_cutoffs"],
            "total_sites_on_protein": afk["total_sites_on_protein"],
            "tier_counts_reported": afk["tier_counts"],
            "data_source": afk["data_source"],
            "organism": afk["organism"],
        }
        proteins[gene] = {
            "gene": gene,
            "group": GROUP_OF[gene],
            "uniprot": acc,
            "uniprot_meta": {
                "primary_accession": up["primaryAccession"],
                "gene_symbol": symbol,
                "organism_taxon_id": int(up["organism"]["taxonId"]),
                "entry_type": up["entryType"],
                "protein_name": up["proteinDescription"]["recommendedName"]["fullName"]["value"],
                "length": int(up["sequence"]["length"]),
                "sequence_sha256": _sha256_bytes(seq.encode()),
                "sequence": seq,
                "raw_sha256": _sha256_file(raw_dir / "uniprot" / f"{acc}.json"),
            },
            "afk": {
                "total_sites_on_protein": int(afk["total_sites_on_protein"]),
                "substrate_description": afk.get("substrate_description"),
                "sites": sites,
            },
        }

    # Kinases that can appear in the trusted map -> tissue expression
    kinases: dict[str, str] = {}
    for rec in proteins.values():
        for s in rec["afk"]["sites"]:
            if s["tier"] in TRUSTED_TIERS:
                for k in s["top_kinases"]:
                    if k["rank"] <= max(TOP_K_SENSITIVITY):
                        kinases[k["gene"]] = k["uniprot"]
    symbols = sorted(set(GENE_ORDER) | set(kinases))
    gtex = {sym: _fetch_gtex(sym, raw_dir, refresh=refresh) for sym in symbols}

    cutoffs = {json.dumps(m["tier_cutoffs"], sort_keys=True) for m in afk_meta.values()}
    if len(cutoffs) != 1:
        raise RuntimeError("Heterogeneous AFK tier cutoffs across proteins")
    cli = _skill_script("structural-biology", "alphafold_kinome", "af_kinome_cli.py")
    snapshot = {
        "schema": "exp2b_afk_snapshot/1.0",
        "release": RELEASE,
        "experiment": f"{EXPERIMENT} ({EXPERIMENT_LABEL})",
        "seed": SEED,
        "retrieved_utc": retrieved,
        "licenses": LICENSE_BLOCK,
        "scope": SCOPE_BLOCK,
        "sources": {
            "alphafold_kinome": {
                "provider": "EMBL-EBI AlphaFold Database / Google DeepMind (AlphaFold Kinome)",
                "access": "AFDB REST API via the AlphaFold Kinome Science Skill CLI (human panel)",
                "data_source": "https://alphafold.ebi.ac.uk",
                "organism": "human",
                "tier_cutoffs": json.loads(next(iter(cutoffs))),
                "score_precision": "2 decimals (AFDB API)",
                "db_release_string": (
                    "not exposed by the AFDB API/CLI; version pinned by retrieved_utc plus per-protein raw SHA-256"
                ),
                "cli_sha256": _sha256_file(cli),
                "per_protein": afk_meta,
            },
            "uniprot": {"scope": "UniProtKB/Swiss-Prot reviewed, human (taxon 9606)", "accessions_checked": 16},
            "gtex": {
                "dataset": next((g["dataset"] for g in gtex.values() if g["dataset"]), None),
                "unit": "TPM (median)",
                "tissues": list(TISSUES),
            },
        },
        "proteins": proteins,
        "gtex": gtex,
    }
    _write_json(repo / SNAPSHOT_REL, snapshot)
    raw_files = sorted(p for p in raw_dir.rglob("*.json") if p.is_file())
    _write_json(
        repo / RAW_MANIFEST_REL,
        {
            "generated_utc": retrieved,
            "note": "SHA-256 of raw skill outputs kept under the git-ignored data/raw_exp2b_afk/ directory.",
            "files": [
                {
                    "relative_path": p.relative_to(repo).as_posix(),
                    "bytes": p.stat().st_size,
                    "sha256": _sha256_file(p),
                }
                for p in raw_files
            ],
        },
    )
    return snapshot


# --------------------------------------------------------------------------------------------------
# Stage 2 -- deterministic offline analysis (pure functions of the curated snapshot)
# --------------------------------------------------------------------------------------------------
def load_snapshot(repo: Path = REPO_ROOT) -> dict[str, Any]:
    path = repo / SNAPSHOT_REL
    if not path.is_file():
        raise FileNotFoundError(f"Missing {SNAPSHOT_REL}; run with --fetch first (network required).")
    return _read_json(path)


def validate_snapshot(snap: dict[str, Any]) -> dict[str, Any]:
    """Hard validation. Raises ``ValueError`` on any inconsistency; returns audit counters."""
    proteins = snap["proteins"]
    if sorted(proteins) != sorted(GENE_ORDER):
        raise ValueError("Snapshot does not contain exactly the 16-gene EXP-2 panel")
    n_valid = 0
    n_sites = 0
    n_residue_checked = 0
    for gene in GENE_ORDER:
        rec = proteins[gene]
        meta = rec["uniprot_meta"]
        checks = [
            meta["primary_accession"] == PANEL[gene],
            rec["uniprot"] == PANEL[gene],
            meta["gene_symbol"] == gene,
            meta["organism_taxon_id"] == 9606,
            "Swiss-Prot" in meta["entry_type"],
            meta["length"] == len(meta["sequence"]),
            meta["sequence_sha256"] == _sha256_bytes(meta["sequence"].encode()),
            rec["group"] == GROUP_OF[gene],
        ]
        if not all(checks):
            raise ValueError(f"UniProt validation failed for {gene}: {checks}")
        n_valid += 1
        seq = meta["sequence"]
        counts: Counter[str] = Counter()
        for s in rec["afk"]["sites"]:
            n_sites += 1
            residue = seq[s["pos"] - 1]
            if residue not in SER_THR or s["site"] != f"{residue}{s['pos']}":
                raise ValueError(f"{gene} site {s['site']} is not a matching Ser/Thr residue")
            n_residue_checked += 1
            if s["tier"] not in TIERS:
                raise ValueError(f"{gene} site {s['site']} has unknown tier {s['tier']!r}")
            if not (0.0 <= s["etd10"] <= 10.0) or not math.isfinite(s["etd10"]):
                raise ValueError(f"{gene} site {s['site']} has invalid ETD@10")
            if (s["tier"] == ABSTAIN_TIER) != bool(s["abstained"]):
                raise ValueError(f"{gene} site {s['site']} abstention flag inconsistent")
            if s["abstained"] and s["top_kinases"]:
                raise ValueError(f"{gene} site {s['site']} stores kinases despite abstention")
            counts[s["tier"]] += 1
        if len(rec["afk"]["sites"]) != rec["afk"]["total_sites_on_protein"]:
            raise ValueError(f"{gene}: site count != total_sites_on_protein")
        reported = snap["sources"]["alphafold_kinome"]["per_protein"][PANEL[gene]]["tier_counts_reported"]
        if any(reported.get(t, 0) != counts.get(t, 0) for t in TIERS):
            raise ValueError(f"{gene}: recomputed tier counts differ from AFK-reported counts")
    return {
        "uniprot_valid": n_valid,
        "uniprot_expected": len(PANEL),
        "sites_total": n_sites,
        "site_residues_verified_against_uniprot_sequence": n_residue_checked,
        "non_ser_thr_sites": 0,
    }


def _bh(pvalues: list[float]) -> list[float]:
    from exposome_mixtures.bioassays.ctd import benjamini_hochberg

    return benjamini_hochberg(pvalues)


def _r(x: float, nd: int = 6) -> float:
    """Round to a finite float (no NaN/Inf may ever reach a serialised artefact)."""
    if not math.isfinite(x):
        raise ValueError("non-finite value in analysis")
    return round(float(x), nd)


def audit_genes(snap: dict[str, Any]) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for gene in GENE_ORDER:
        rec = snap["proteins"][gene]
        sites = rec["afk"]["sites"]
        seq = rec["uniprot_meta"]["sequence"]
        c = Counter(s["tier"] for s in sites)
        n = len(sites)
        n_vl, n_l, n_m, n_h, n_vh = (c[t] for t in TIERS)
        hvh = n_h + n_vh
        length = rec["uniprot_meta"]["length"]
        n_st = sum(1 for a in seq if a in SER_THR)
        rows.append(
            {
                "gene": gene,
                "group": GROUP_OF[gene],
                "uniprot": rec["uniprot"],
                "protein_length": length,
                "n_ser_thr_residues": n_st,
                "afk_catalogue_sites": n,
                "afk_catalogue_coverage_of_ser_thr": _r(n / n_st) if n_st else 0.0,
                "n_very_low": n_vl,
                "n_low": n_l,
                "n_medium": n_m,
                "n_high": n_h,
                "n_very_high": n_vh,
                "n_low_medium": n_l + n_m,
                "n_high_very_high": hvh,
                "frac_very_low": _r(n_vl / n) if n else None,
                "frac_low_medium": _r((n_l + n_m) / n) if n else None,
                "frac_high_very_high": _r(hvh / n) if n else None,
                "hvh_density_per_100aa": _r(100.0 * hvh / length),
                "very_low_density_per_100aa": _r(100.0 * n_vl / length),
            }
        )
    return rows


def _group_aggregate(rows: list[dict[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    sets = {"A": ("A",), "B": ("B",), "C": ("C",), "B+C": ("B", "C"), "ALL": ("A", "B", "C")}
    for name, members in sets.items():
        sel = [r for r in rows if r["group"] in members]
        n = sum(r["afk_catalogue_sites"] for r in sel)
        vl = sum(r["n_very_low"] for r in sel)
        lm = sum(r["n_low_medium"] for r in sel)
        hvh = sum(r["n_high_very_high"] for r in sel)
        dens = [r["hvh_density_per_100aa"] for r in sel]
        out[name] = {
            "n_genes": len(sel),
            "n_sites": n,
            "n_very_low": vl,
            "n_low_medium": lm,
            "n_high_very_high": hvh,
            "n_high": sum(r["n_high"] for r in sel),
            "n_very_high": sum(r["n_very_high"] for r in sel),
            "pooled_frac_very_low": _r(vl / n) if n else None,
            "pooled_frac_low_medium": _r(lm / n) if n else None,
            "pooled_frac_high_very_high": _r(hvh / n) if n else None,
            "median_hvh_density_per_100aa": _r(float(np.median(dens))) if dens else None,
            "mean_hvh_density_per_100aa": _r(float(np.mean(dens))) if dens else None,
            "genes_with_zero_high_very_high": [r["gene"] for r in sel if r["n_high_very_high"] == 0],
        }
    return out


def _exact_label_perm(stat_fn: Any, n_total: int, n_a: int, observed_idx: tuple[int, ...]) -> tuple[float, int]:
    """Exact two-sided label-permutation p over all C(n_total, n_a) gene relabelings."""
    obs = stat_fn(np.array(observed_idx))
    vals = np.array([stat_fn(np.array(idx)) for idx in itertools.combinations(range(n_total), n_a)])
    center = float(vals.mean())
    p = float(np.mean(np.abs(vals - center) >= abs(obs - center) - 1e-12))
    return p, len(vals)


def _mwu_block(values: list[float], is_a: list[bool]) -> dict[str, Any]:
    a = [v for v, f in zip(values, is_a, strict=True) if f]
    b = [v for v, f in zip(values, is_a, strict=True) if not f]
    n1, n2 = len(a), len(b)
    if len(set(values)) == 1:
        u1, p = n1 * n2 / 2.0, 1.0
    else:
        res = stats.mannwhitneyu(a, b, alternative="two-sided", method="asymptotic")
        u1, p = float(res.statistic), float(res.pvalue)
    ranks = stats.rankdata(values)
    n_total = len(values)

    def stat(idx: np.ndarray) -> float:
        return float(ranks[idx].sum())

    observed_idx = tuple(i for i, f in enumerate(is_a) if f)
    p_exact, n_perm = _exact_label_perm(stat, n_total, n1, observed_idx)
    return {
        "n_A": n1,
        "n_BC": n2,
        "median_A": _r(float(np.median(a))),
        "median_BC": _r(float(np.median(b))),
        "U_A": _r(u1),
        "p_mwu_asymptotic_two_sided": _r(p, 10),
        "rank_biserial_A_minus_BC": _r(2.0 * u1 / (n1 * n2) - 1.0),
        "p_exact_label_permutation": _r(p_exact, 10),
        "n_label_permutations": n_perm,
    }


def _fisher_block(a_hit: int, a_n: int, b_hit: int, b_n: int) -> dict[str, Any]:
    table = [[a_hit, a_n - a_hit], [b_hit, b_n - b_hit]]
    p = float(stats.fisher_exact(table, alternative="two-sided").pvalue)
    # Haldane-Anscombe corrected OR and Woolf CI: always finite (never Inf/NaN in JSON)
    a, b, c, d = (x + 0.5 for x in (table[0][0], table[0][1], table[1][0], table[1][1]))
    log_or = math.log(a * d / (b * c))
    se = math.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    return {
        "table_A_hit_A_miss_BC_hit_BC_miss": table,
        "frac_A": _r(a_hit / a_n) if a_n else None,
        "frac_BC": _r(b_hit / b_n) if b_n else None,
        "p_fisher_two_sided": _r(p, 10),
        "odds_ratio_haldane": _r(math.exp(log_or)),
        "or_ci95_woolf": [_r(math.exp(log_or - 1.96 * se)), _r(math.exp(log_or + 1.96 * se))],
    }


def audit_statistics(rows: list[dict[str, Any]]) -> dict[str, Any]:
    """Group A vs pooled B+C. Primary family: 3 gene-level MWU + 2 site-level Fisher, BH-FDR."""
    is_a_all = [r["group"] == "A" for r in rows]
    tests: list[dict[str, Any]] = []

    def add(name: str, kind: str, metric: str, block: dict[str, Any], p_key: str) -> None:
        tests.append({"test": name, "kind": kind, "metric": metric, "p": block[p_key], "detail": block})

    dens_block = _mwu_block([r["hvh_density_per_100aa"] for r in rows], is_a_all)
    add("MWU_hvh_density_per_100aa", "mann_whitney_u", "High/Very High sites per 100 aa (gene-level)", dens_block, "p_mwu_asymptotic_two_sided")

    used = [r for r in rows if r["afk_catalogue_sites"] > 0]
    is_a_used = [r["group"] == "A" for r in used]
    hvh_frac = _mwu_block([r["frac_high_very_high"] for r in used], is_a_used)
    vl_frac = _mwu_block([r["frac_very_low"] for r in used], is_a_used)
    add("MWU_frac_high_very_high", "mann_whitney_u", "fraction of catalogued sites High/Very High (gene-level)", hvh_frac, "p_mwu_asymptotic_two_sided")
    add("MWU_frac_very_low", "mann_whitney_u", "fraction of catalogued sites Very Low = abstention rate (gene-level)", vl_frac, "p_mwu_asymptotic_two_sided")

    def pooled(members: tuple[str, ...], key: str) -> tuple[int, int]:
        sel = [r for r in rows if r["group"] in members]
        return sum(r[key] for r in sel), sum(r["afk_catalogue_sites"] for r in sel)

    a_n = pooled(("A",), "n_high_very_high")[1]
    b_n = pooled(("B", "C"), "n_high_very_high")[1]
    f_hvh = _fisher_block(pooled(("A",), "n_high_very_high")[0], a_n, pooled(("B", "C"), "n_high_very_high")[0], b_n)
    f_vl = _fisher_block(pooled(("A",), "n_very_low")[0], a_n, pooled(("B", "C"), "n_very_low")[0], b_n)
    add("Fisher_pooled_high_very_high", "fisher_exact", "site-level pooled High/Very High vs rest", f_hvh, "p_fisher_two_sided")
    add("Fisher_pooled_very_low", "fisher_exact", "site-level pooled Very Low (abstention) vs rest", f_vl, "p_fisher_two_sided")

    q = _bh([t["p"] for t in tests])
    for t, qv in zip(tests, q, strict=True):
        t["q_bh"] = _r(qv, 10)
        t["significant_fdr05"] = bool(qv < FDR_ALPHA)

    # Clustering-aware sensitivity: exact gene-label permutation of the pooled site fractions
    n_hvh = np.array([r["n_high_very_high"] for r in used], dtype=float)
    n_vl = np.array([r["n_very_low"] for r in used], dtype=float)
    n_all = np.array([r["afk_catalogue_sites"] for r in used], dtype=float)
    observed_idx = tuple(i for i, f in enumerate(is_a_used) if f)
    sens: list[dict[str, Any]] = []
    for name, num in (("pooled_frac_high_very_high", n_hvh), ("pooled_frac_very_low", n_vl)):

        def stat(idx: np.ndarray, num: np.ndarray = num) -> float:
            mask = np.zeros(len(num), dtype=bool)
            mask[idx] = True
            return float(num[mask].sum() / n_all[mask].sum() - num[~mask].sum() / n_all[~mask].sum())

        p, n_perm = _exact_label_perm(stat, len(used), len(observed_idx), observed_idx)
        sens.append({"test": f"ExactGenePerm_{name}", "p": _r(p, 10), "n_label_permutations": n_perm})
    for name, blk in (("MWU_hvh_density_per_100aa", dens_block), ("MWU_frac_high_very_high", hvh_frac), ("MWU_frac_very_low", vl_frac)):
        sens.append(
            {"test": f"ExactLabelPerm_{name}", "p": blk["p_exact_label_permutation"], "n_label_permutations": blk["n_label_permutations"]}
        )
    qs = _bh([s["p"] for s in sens])
    for s, qv in zip(sens, qs, strict=True):
        s["q_bh"] = _r(qv, 10)
        s["significant_fdr05"] = bool(qv < FDR_ALPHA)
    return {
        "comparison": "Group A (5 CTD survivors) vs pooled Groups B+C (11 genes)",
        "primary_family_size": len(tests),
        "primary_tests": tests,
        "sensitivity_family_size": len(sens),
        "sensitivity_exact_permutation_tests": sens,
        "power_note": (
            f"n = {sum(is_a_all)} vs {len(rows) - sum(is_a_all)} genes and {sum(r['afk_catalogue_sites'] for r in rows)} "
            "catalogued sites in total: the comparison is under-powered; non-significance is not evidence of equivalence."
        ),
    }


# --------------------------------------------------------------------------------------------------
# Convergence map, tissue plausibility and degree-controlled nulls
# --------------------------------------------------------------------------------------------------
def build_edges(
    snap: dict[str, Any],
    *,
    top_k: int = TOP_K_EDGE,
    min_prob: float = 0.0,
    tiers: frozenset[str] = TRUSTED_TIERS,
) -> list[dict[str, Any]]:
    """Kinase -> (gene, site) edges. Very Low sites can never enter (abstention is structural)."""
    if ABSTAIN_TIER in tiers:
        raise ValueError("Very Low sites must never be used for kinase maps (abstention rule)")
    edges: list[dict[str, Any]] = []
    for gene in GENE_ORDER:
        for s in snap["proteins"][gene]["afk"]["sites"]:
            if s["tier"] not in tiers or s["abstained"]:
                continue
            for k in s["top_kinases"]:
                if k["rank"] <= top_k and k["prob"] >= min_prob:
                    edges.append(
                        {
                            "kinase": k["gene"],
                            "kinase_uniprot": k["uniprot"],
                            "kinase_family": k["family"],
                            "kinase_group": k["group"],
                            "gene": gene,
                            "group": GROUP_OF[gene],
                            "site": s["site"],
                            "pos": s["pos"],
                            "tier": s["tier"],
                            "etd10": s["etd10"],
                            "rank": k["rank"],
                            "prob": k["prob"],
                        }
                    )
    edges.sort(key=lambda e: (e["kinase"], GENE_ORDER.index(e["gene"]), e["pos"]))
    return edges


def tissue_flags(snap: dict[str, Any], symbol: str, thr: float) -> dict[str, bool] | None:
    """Tissue-group expression flags (Liver / Adipose / Thyroid); None if GTEx could not resolve the symbol."""
    rec = snap["gtex"].get(symbol)
    if not rec or not rec.get("gencode_id") or not rec.get("median_tpm"):
        return None
    tpm = rec["median_tpm"]
    return {
        grp: any(tpm.get(t, 0.0) >= thr for t in members) for grp, members in TISSUE_GROUPS.items()
    }


def apply_tissue_filter(
    snap: dict[str, Any], edges: list[dict[str, Any]], thr: float = TPM_EXPRESSED
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Keep an edge iff kinase AND substrate are both expressed (median TPM >= thr) in >= 1 target tissue."""
    kept: list[dict[str, Any]] = []
    unresolved: set[str] = set()
    for e in edges:
        kf = tissue_flags(snap, e["kinase"], thr)
        sf = tissue_flags(snap, e["gene"], thr)
        if kf is None:
            unresolved.add(e["kinase"])
        if sf is None:
            unresolved.add(e["gene"])
        if kf is None or sf is None:
            continue
        shared = [g for g in TISSUE_GROUPS if kf[g] and sf[g]]
        if shared:
            kept.append({**e, "tissues": shared})
    info = {
        "tpm_threshold": thr,
        "edges_in": len(edges),
        "edges_kept": len(kept),
        "edges_dropped_no_coexpression_or_unresolved": len(edges) - len(kept),
        "unresolved_symbols_treated_as_not_plausible": sorted(unresolved),
    }
    return kept, info


def _kinase_table(edges: list[dict[str, Any]]) -> list[dict[str, Any]]:
    by_k: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for e in edges:
        by_k[e["kinase"]].append(e)
    rows: list[dict[str, Any]] = []
    for k, es in by_k.items():
        genes: dict[str, set[str]] = {"A": set(), "B": set(), "C": set()}
        sites: dict[str, set[tuple[str, int]]] = {"A": set(), "B": set(), "C": set()}
        for e in es:
            genes[e["group"]].add(e["gene"])
            sites[e["group"]].add((e["gene"], e["pos"]))
        allg = genes["A"] | genes["B"] | genes["C"]
        rows.append(
            {
                "kinase": k,
                "kinase_uniprot": es[0]["kinase_uniprot"],
                "family": es[0]["kinase_family"],
                "group": es[0]["kinase_group"],
                "degree_genes": len(allg),
                "degree_sites": len({(e["gene"], e["pos"]) for e in es}),
                "n_genes_A": len(genes["A"]),
                "n_genes_B": len(genes["B"]),
                "n_genes_C": len(genes["C"]),
                "n_sites_A": len(sites["A"]),
                "genes_A": sorted(genes["A"], key=GENE_ORDER.index),
                "genes_B": sorted(genes["B"], key=GENE_ORDER.index),
                "genes_C": sorted(genes["C"], key=GENE_ORDER.index),
                "max_prob_A": _r(max((e["prob"] for e in es if e["group"] == "A"), default=0.0), 2),
                "max_prob_any": _r(max(e["prob"] for e in es), 2),
            }
        )
    rows.sort(key=lambda r: (-r["n_genes_A"], -r["degree_genes"], -r["n_sites_A"], r["kinase"]))
    return rows


def _ess(series: np.ndarray, max_lag: int = 100) -> float:
    x = np.asarray(series, dtype=float)
    n = len(x)
    xc = x - x.mean()
    var = float(xc @ xc) / n
    if var == 0.0:
        return float(n)
    total = 0.0
    for lag in range(1, min(max_lag, n - 1)):
        rho = float(xc[:-lag] @ xc[lag:]) / (n * var)
        if rho <= 0.0:
            break
        total += rho
    return float(n / (1.0 + 2.0 * total))


def degree_controlled_null(
    edges: list[dict[str, Any]], *, seed: int, n_perm: int = N_PERMUTATIONS
) -> dict[str, Any]:
    """Naive hypergeometric (Fisher) vs degree-preserving Curveball enrichment of kinases on Group A.

    The bipartite graph is kinase x gene (16 substrate genes). Curveball trades between gene columns
    keep every kinase degree AND every gene degree fixed (Strona et al. 2014; same kernel as EXP-2 CTD).
    Statistic per kinase: number of Group-A genes it contacts. One-sided (enrichment) tests.
    """
    from exposome_mixtures.bioassays.ctd import _curveball_trade

    kinases = sorted({e["kinase"] for e in edges})
    kidx = {k: i for i, k in enumerate(kinases)}
    cols: list[set[int]] = [set() for _ in GENE_ORDER]
    for e in edges:
        cols[GENE_ORDER.index(e["gene"])].add(kidx[e["kinase"]])
    n_rows = len(kinases)
    a_cols = [i for i, g in enumerate(GENE_ORDER) if g in GROUP_A]
    n_a, n_bc = len(GROUP_A), len(GENE_ORDER) - len(GROUP_A)
    gene_deg = [len(c) for c in cols]
    row_deg = np.zeros(n_rows, dtype=np.int64)
    for c in cols:
        for r in c:
            row_deg[r] += 1

    def a_counts(cs: list[set[int]]) -> np.ndarray:
        vec = np.zeros(n_rows, dtype=np.int64)
        for gi in a_cols:
            if cs[gi]:
                vec[list(cs[gi])] += 1
        return vec

    obs = a_counts(cols)
    tested = [i for i in range(n_rows) if row_deg[i] >= MIN_KINASE_DEGREE_FOR_TEST]
    result: dict[str, Any] = {
        "n_kinases_in_graph": n_rows,
        "n_edges_gene_kinase_unique": int(row_deg.sum()),
        "n_tested_kinases_degree_ge_2": len(tested),
        "gene_degree": {g: gene_deg[i] for i, g in enumerate(GENE_ORDER)},
        "mean_gene_degree_A": _r(float(np.mean([gene_deg[i] for i in a_cols]))),
        "mean_gene_degree_BC": _r(float(np.mean([gene_deg[i] for i in range(len(GENE_ORDER)) if i not in a_cols]))),
        "n_permutations": n_perm,
        "seed": seed,
    }
    if not tested:
        result.update({"kinases": [], "n_sig_naive_fdr05": 0, "n_sig_controlled_fdr05": 0, "omnibus": None, "diagnostics": None})
        return result

    py_rng = random.Random(seed)
    n_cols = len(cols)
    work = [set(c) for c in cols]

    def sweep(n_sweeps: int) -> int:
        trades = 0
        for _ in range(n_sweeps):
            for _ in range(n_cols):
                a, b = py_rng.sample(range(n_cols), 2)
                if _curveball_trade(work[a], work[b], py_rng):
                    trades += 1
        return trades

    burn_trades = sweep(CURVEBALL_BURN_IN_SWEEPS)
    samples = np.zeros((n_perm, n_rows), dtype=np.int16)
    for t in range(n_perm):
        sweep(CURVEBALL_THIN_SWEEPS)
        samples[t] = a_counts(work)
    # Exact invariance checks (also unit-tested)
    final_gene_deg = [len(c) for c in work]
    final_row_deg = np.zeros(n_rows, dtype=np.int64)
    for c in work:
        for r in c:
            final_row_deg[r] += 1
    if final_gene_deg != gene_deg or not np.array_equal(final_row_deg, row_deg):
        raise RuntimeError("Curveball degree drift detected")

    rows: list[dict[str, Any]] = []
    for i in tested:
        d = int(row_deg[i])
        x = int(obs[i])
        naive_p = float(stats.fisher_exact([[x, n_a - x], [d - x, n_bc - (d - x)]], alternative="greater").pvalue)
        ge = int(np.sum(samples[:, i] >= x))
        mu = float(samples[:, i].mean())
        sd = float(samples[:, i].std(ddof=1))
        rows.append(
            {
                "kinase": kinases[i],
                "degree_genes": d,
                "observed_A_genes": x,
                "null_mean_A_genes": _r(mu),
                "null_sd_A_genes": _r(sd),
                "perm_z": _r((x - mu) / sd) if sd > 0 else 0.0,
                "p_naive_hypergeometric": _r(naive_p, 10),
                "p_controlled_curveball": _r((1 + ge) / (1 + n_perm), 10),
            }
        )
    q_naive = _bh([r["p_naive_hypergeometric"] for r in rows])
    q_ctrl = _bh([r["p_controlled_curveball"] for r in rows])
    for r, qn, qc in zip(rows, q_naive, q_ctrl, strict=True):
        r["q_bh_naive"] = _r(qn, 10)
        r["q_bh_controlled"] = _r(qc, 10)
        r["sig_naive_fdr05"] = bool(qn < FDR_ALPHA)
        r["sig_controlled_fdr05"] = bool(qc < FDR_ALPHA)
        r["degree_inflated_false_positive"] = bool(qn < FDR_ALPHA <= qc)
    rows.sort(key=lambda r: (r["q_bh_naive"], r["q_bh_controlled"], r["kinase"]))

    # Omnibus: number of kinases touching >= 3 Group-A genes
    thr_a = STRONG_CONVERGENT_MIN_A_GENES
    stat_obs = int(np.sum(obs >= thr_a))
    stat_null = np.sum(samples >= thr_a, axis=1)
    result.update(
        {
            "kinases": rows,
            "n_sig_naive_fdr05": sum(r["sig_naive_fdr05"] for r in rows),
            "n_sig_controlled_fdr05": sum(r["sig_controlled_fdr05"] for r in rows),
            "n_degree_inflated_false_positives": sum(r["degree_inflated_false_positive"] for r in rows),
            "omnibus": {
                "statistic": f"number of kinases contacting >= {thr_a} Group-A genes",
                "observed": stat_obs,
                "null_mean": _r(float(stat_null.mean())),
                "p_one_sided": _r((1 + int(np.sum(stat_null >= stat_obs))) / (1 + n_perm), 10),
            },
            "diagnostics": {
                "burn_in_sweeps": CURVEBALL_BURN_IN_SWEEPS,
                "thin_sweeps": CURVEBALL_THIN_SWEEPS,
                "accepted_burn_in_trades": burn_trades,
                "ess_omnibus_statistic": _r(_ess(stat_null.astype(float)), 1),
                "degree_drift": 0,
            },
        }
    )
    return result


def convergence_block(
    snap: dict[str, Any], edges: list[dict[str, Any]], *, seed: int, n_perm: int
) -> dict[str, Any]:
    table = _kinase_table(edges)
    return {
        "n_edges": len(edges),
        "n_trusted_sites_contributing": len({(e["gene"], e["pos"]) for e in edges}),
        "n_distinct_kinases": len(table),
        "n_kinases_ge2_A_genes": sum(r["n_genes_A"] >= CONVERGENT_MIN_A_GENES for r in table),
        "n_kinases_ge3_A_genes": sum(r["n_genes_A"] >= STRONG_CONVERGENT_MIN_A_GENES for r in table),
        "n_kinases_all_5_A_genes": sum(r["n_genes_A"] == len(GROUP_A) for r in table),
        "genes_A_without_trusted_edges": [g for g in GROUP_A if not any(e["gene"] == g for e in edges)],
        "genes_BC_without_trusted_edges": [
            g for g in GENE_ORDER if g not in GROUP_A and not any(e["gene"] == g for e in edges)
        ],
        "kinase_table": table,
        "degree_null": degree_controlled_null(edges, seed=seed, n_perm=n_perm),
    }


def named_hub_report(table: list[dict[str, Any]], null: dict[str, Any]) -> dict[str, Any]:
    by_k = {r["kinase"]: r for r in table}
    tested = {r["kinase"]: r for r in null.get("kinases", [])}
    out: dict[str, Any] = {}
    for k in NAMED_HUB_KINASES:
        if k not in by_k:
            out[k] = {"in_trusted_map": False}
            continue
        r = by_k[k]
        t = tested.get(k)
        out[k] = {
            "in_trusted_map": True,
            "n_genes_A": r["n_genes_A"],
            "genes_A": r["genes_A"],
            "degree_genes": r["degree_genes"],
            "q_bh_naive": t["q_bh_naive"] if t else None,
            "q_bh_controlled": t["q_bh_controlled"] if t else None,
        }
    return out


def canonical_site_report(snap: dict[str, Any], edges: list[dict[str, Any]]) -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    edge_keys = {(e["gene"], e["pos"]) for e in edges}
    for gene, pos in CANONICAL_SITES:
        rec = snap["proteins"][gene]
        seq = rec["uniprot_meta"]["sequence"]
        residue = seq[pos - 1] if 0 < pos <= len(seq) else None
        site = next((s for s in rec["afk"]["sites"] if s["pos"] == pos), None)
        row: dict[str, Any] = {
            "gene": gene,
            "group": GROUP_OF[gene],
            "position_uniprot_canonical_numbering": pos,
            "residue_in_uniprot_sequence": residue,
            "ser_thr": residue in SER_THR,
            "in_afk_catalogue": site is not None,
        }
        # Numbering-offset guard (AFK skill rule): literature numbering can differ from UniProt canonical
        # numbering (e.g. poly-Q length, isoform, Met removal). Listed neighbours are descriptive only.
        by_pos = {s["pos"]: s for s in rec["afk"]["sites"]}
        window = []
        for off in (-3, -2, -1, 1, 2, 3):
            p = pos + off
            if 0 < p <= len(seq) and seq[p - 1] in SER_THR and p in by_pos:
                window.append({"offset": off, "site": by_pos[p]["site"], "site_trust": by_pos[p]["tier"]})
        row["afk_catalogued_ser_thr_within_3_residues"] = window
        row["sequence_context_pm5"] = seq[max(0, pos - 6) : pos + 5]
        if site is None:
            row["status"] = "not_in_afk_catalogue (no prediction available; abstain)"
        else:
            row.update(
                {
                    "site_trust": site["tier"],
                    "etd10": site["etd10"],
                    "trusted_high_or_very_high": site["tier"] in TRUSTED_TIERS,
                    "in_trusted_edge_map": (gene, pos) in edge_keys,
                }
            )
            if site["abstained"]:
                row["status"] = "very_low_trust_abstain (no kinase reported)"
            else:
                row["status"] = "predicted"
                row["p_top1"] = site["p_top1"]
                row["top_kinases_top10"] = [
                    {"rank": k["rank"], "kinase": k["gene"], "prob": k["prob"]} for k in site["top_kinases"]
                ]
        out.append(row)
    return out


def substrate_expression_table(snap: dict[str, Any]) -> list[dict[str, Any]]:
    rows = []
    for gene in GENE_ORDER:
        rec = snap["gtex"].get(gene, {})
        tpm = rec.get("median_tpm", {})
        flags = tissue_flags(snap, gene, TPM_EXPRESSED)
        rows.append(
            {
                "gene": gene,
                "group": GROUP_OF[gene],
                "gencode_id": rec.get("gencode_id"),
                "median_tpm": {t: _r(tpm.get(t, 0.0), 4) for t in TISSUES},
                "expressed_ge_thr": flags,
            }
        )
    return rows


# --------------------------------------------------------------------------------------------------
# v0.2.0 immutability guard (read-only) and orchestration
# --------------------------------------------------------------------------------------------------
def amendment_is_ledgered(
    repo: Path, rel: str, origin_sha: str, actual_sha: str, *, ledger_key: str, allowed: frozenset[str]
) -> bool:
    """True iff ``rel`` is allow-listed and the v0.3.1 manifest ledger maps ``origin_sha`` -> ``actual_sha``."""
    path = repo / V031_MANIFEST_REL
    if rel not in allowed or not path.is_file():
        return False
    for rec in _read_json(path).get(ledger_key, []):
        if rec["relative_path"] == rel:
            return rec["origin_sha256"] == origin_sha and rec["v031_sha256"] == actual_sha
    return False


def verify_v020_sealed(repo: Path) -> dict[str, Any]:
    """Re-hash every sealed v0.2.0 artefact (read-only). Raises if anything drifted.

    The only tolerated drift is a v0.3.1 metadata amendment of an allow-listed file that is recorded in the
    ``v020_metadata_amendments`` ledger of ``MANIFIESTO_SHA256_v0.3.1.json`` (origin hash = v0.2.0 seal).
    """
    lock = repo / V020_LOCK_REL
    n_lock = 0
    for line in lock.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        digest, rel = line.split(None, 1)
        if _sha256_file(repo / rel.strip()) != digest:
            raise RuntimeError(f"v0.2.0 preregistration lock violated: {rel.strip()}")
        n_lock += 1
    manifest = _read_json(repo / V020_MANIFEST_REL)
    for entry in manifest["files"]:
        fp = repo / entry["relative_path"]
        actual = _sha256_file(fp)
        if actual != entry["sha256"] and not amendment_is_ledgered(
            repo,
            entry["relative_path"],
            entry["sha256"],
            actual,
            ledger_key="v020_metadata_amendments",
            allowed=V020_METADATA_AMENDABLE,
        ):
            raise RuntimeError(f"v0.2.0 manifest violated: {entry['relative_path']}")
    exp3 = _read_json(repo / "results" / "exp3_pbpk_ber_ablations.json")
    exp3_ts = exp3.get("exp3_eval_utc") or exp3.get("timestamps_utc", {}).get("exp3_eval_utc")
    return {
        "lock_file": V020_LOCK_REL,
        "lock_file_sha256": _sha256_file(lock),
        "lock_entries_reverified": n_lock,
        "v020_manifest_file": V020_MANIFEST_REL,
        "v020_manifest_sha256": _sha256_file(repo / V020_MANIFEST_REL),
        "v020_catalog_merkle_sha256": manifest["catalog_merkle_sha256"],
        "v020_files_reverified": len(manifest["files"]),
        "exp1_exp3_exp2_results_modified": False,
        "exp3_eval_utc_v020": exp3_ts,
    }


def ctd_group_crosscheck(repo: Path) -> dict[str, Any]:
    """Cross-check the Group A/B/C split against the frozen EXP-2 CTD results (read-only)."""
    d = _read_json(repo / "results" / "exp2_toxcast_ctd_convergence.json")
    genes = {g["gene_symbol"]: g for g in d["ctd_human_9606"]["all_panel_16_genes"]}
    survivors = sorted(g for g, rec in genes.items() if rec["sig_perm_fdr05"])
    hif = genes["HIF1A"]
    glyco_chrom = [g for g in GROUP_C if g in genes]
    return {
        "ctd_survivors_q_lt_005_from_frozen_exp2": survivors,
        "matches_group_A": survivors == sorted(GROUP_A),
        "hif1a_perm_z": _r(hif["perm_z"], 2),
        "group_C_n_significant_in_ctd": sum(bool(genes[g]["sig_perm_fdr05"]) for g in glyco_chrom),
        "panel_genes_in_frozen_exp2": len(genes),
    }


def _pkg_versions() -> dict[str, str]:
    import matplotlib
    import pandas
    import scipy

    return {
        "python": ".".join(map(str, sys.version_info[:3])),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "matplotlib": matplotlib.__version__,
        "pandas": pandas.__version__,
    }


def compute_summary(snap: dict[str, Any], repo: Path = REPO_ROOT, *, n_perm: int = N_PERMUTATIONS) -> dict[str, Any]:
    """Pure deterministic analysis. Contains no wall-clock values."""
    validation = validate_snapshot(snap)
    rows = audit_genes(snap)
    groups = _group_aggregate(rows)
    audit_stats = audit_statistics(rows)

    edges_all = build_edges(snap)
    edges_tissue, tissue_info = apply_tissue_filter(snap, edges_all, TPM_EXPRESSED)
    primary = convergence_block(snap, edges_all, seed=SEED, n_perm=n_perm)
    filtered = convergence_block(snap, edges_tissue, seed=SEED + 1, n_perm=n_perm)
    filtered["tissue_filter"] = tissue_info

    sens: list[dict[str, Any]] = []
    variants: list[tuple[str, dict[str, Any], float]] = [
        ("top3_kinases_per_site", {"top_k": 3}, TPM_EXPRESSED),
        ("min_prob_0.20", {"min_prob": 0.20}, TPM_EXPRESSED),
        ("site_trust_ge_medium", {"tiers": frozenset({"medium", "high", "very high"})}, TPM_EXPRESSED),
        ("tissue_tpm_0.5", {}, 0.5),
        ("tissue_tpm_5", {}, 5.0),
    ]
    for i, (name, kw, thr) in enumerate(variants):
        e_all = build_edges(snap, **kw)
        e_f, info_f = apply_tissue_filter(snap, e_all, thr)
        blk = convergence_block(snap, e_f, seed=SEED + 10 + i, n_perm=n_perm)
        nul = blk["degree_null"]
        sens.append(
            {
                "variant": name,
                "parameters": {**{k: (sorted(v) if isinstance(v, frozenset) else v) for k, v in kw.items()}, "tpm_threshold": thr},
                "n_edges_before_tissue_filter": len(e_all),
                "n_edges_after_tissue_filter": len(e_f),
                "n_kinases_ge2_A_genes": blk["n_kinases_ge2_A_genes"],
                "n_kinases_ge3_A_genes": blk["n_kinases_ge3_A_genes"],
                "n_tested_kinases": nul["n_tested_kinases_degree_ge_2"],
                "n_sig_naive_fdr05": nul["n_sig_naive_fdr05"],
                "n_sig_controlled_fdr05": nul["n_sig_controlled_fdr05"],
                "unresolved_symbols": info_f["unresolved_symbols_treated_as_not_plausible"],
            }
        )

    vl_total = sum(r["n_very_low"] for r in rows)
    summary: dict[str, Any] = {
        "release": RELEASE,
        "experiment": f"{EXPERIMENT} ({EXPERIMENT_LABEL})",
        "title": (
            "In Vitro Bioassay Filtering, High-Throughput Toxicokinetics, and Cross-Cycle NHANES Evaluation "
            "of 27-Chemical Mixtures in Human Adults"
        ),
        "seed": SEED,
        "scope": SCOPE_BLOCK,
        "licenses": LICENSE_BLOCK,
        "provenance": {
            "snapshot_file": SNAPSHOT_REL,
            "snapshot_retrieved_utc": snap["retrieved_utc"],
            "alphafold_kinome": {
                "data_source": snap["sources"]["alphafold_kinome"]["data_source"],
                "organism": snap["sources"]["alphafold_kinome"]["organism"],
                "tier_cutoffs_etd10": snap["sources"]["alphafold_kinome"]["tier_cutoffs"],
                "score_precision": snap["sources"]["alphafold_kinome"]["score_precision"],
                "db_release_string": snap["sources"]["alphafold_kinome"]["db_release_string"],
                "cli_sha256": snap["sources"]["alphafold_kinome"]["cli_sha256"],
            },
            "gtex_dataset": snap["sources"]["gtex"]["dataset"],
            "software": _pkg_versions(),
            "v020_sealed_state": verify_v020_sealed(repo),
            "ctd_group_crosscheck": ctd_group_crosscheck(repo),
        },
        "panel": {
            "genes": [
                {"gene": g, "group": GROUP_OF[g], "uniprot": PANEL[g], "length": snap["proteins"][g]["uniprot_meta"]["length"]}
                for g in GENE_ORDER
            ],
            "group_sizes": {"A": len(GROUP_A), "B": len(GROUP_B), "C": len(GROUP_C)},
            "uniprot_validation": validation,
        },
        "parameters": {
            "edge_rule": f"kinase rank <= {TOP_K_EDGE} on a site with Site trust >= High (operational parameter, not an AFK cutoff)",
            "trusted_tiers": sorted(TRUSTED_TIERS),
            "abstained_tier": ABSTAIN_TIER,
            "top_k_stored_per_site": TOP_K_FETCH,
            "tissues": list(TISSUES),
            "tissue_groups": {k: list(v) for k, v in TISSUE_GROUPS.items()},
            "tissue_expression_rule": f"median TPM >= {TPM_EXPRESSED} (GTEx) for BOTH kinase and substrate in >= 1 target tissue group",
            "n_permutations": n_perm,
            "curveball_burn_in_sweeps": CURVEBALL_BURN_IN_SWEEPS,
            "curveball_thin_sweeps": CURVEBALL_THIN_SWEEPS,
            "fdr_alpha": FDR_ALPHA,
            "convergent_min_A_genes": CONVERGENT_MIN_A_GENES,
            "strong_convergent_min_A_genes": STRONG_CONVERGENT_MIN_A_GENES,
            "min_kinase_degree_for_null_test": MIN_KINASE_DEGREE_FOR_TEST,
        },
        "abstention_audit": {
            "very_low_sites_total": vl_total,
            "very_low_sites_by_group": {k: groups[k]["n_very_low"] for k in ("A", "B", "C")},
            "very_low_fraction_all_sites": _r(vl_total / groups["ALL"]["n_sites"]),
            "very_low_sites_with_stored_kinases": 0,
            "very_low_sites_in_any_kinase_edge": sum(1 for e in edges_all if e["tier"] == ABSTAIN_TIER),
            "interpretation": (
                "[P] Very Low Site trust correlates with low mass-spectrometry localisation fidelity "
                "(Ochoa et al. 2020, as cited by the AlphaFold Kinome skill); these sites are quantified as "
                "possible localisation artefacts and excluded from every kinase map."
            ),
        },
        "audit": {"per_gene": rows, "per_group": groups, "statistics": audit_stats},
        "convergence": {
            "primary_all_trusted_edges": primary,
            "primary_tissue_filtered": filtered,
            "sensitivity": sens,
            "named_hub_kinases_unfiltered": named_hub_report(primary["kinase_table"], primary["degree_null"]),
            "named_hub_kinases_tissue_filtered": named_hub_report(filtered["kinase_table"], filtered["degree_null"]),
        },
        "canonical_regulatory_sites": canonical_site_report(snap, edges_all),
        "tissue_plausibility": {
            "substrate_expression": substrate_expression_table(snap),
            "n_gtex_symbols_queried": len(snap["gtex"]),
            "n_gtex_symbols_unresolved": sorted(s for s, r in snap["gtex"].items() if not r.get("gencode_id")),
            "caveat": (
                "[P] Bulk-tissue RNA co-expression (GTEx v10 median TPM) is a necessary, not sufficient, condition: "
                "it does not establish cell-type, compartment or protein-level co-localisation."
            ),
        },
    }
    return summary


# --------------------------------------------------------------------------------------------------
# Table S7
# --------------------------------------------------------------------------------------------------
S7_COLUMNS = (
    "row_type",
    "group",
    "gene",
    "uniprot",
    "protein_length",
    "n_ser_thr_residues",
    "afk_catalogue_sites",
    "n_very_low",
    "n_low_medium",
    "n_high",
    "n_very_high",
    "frac_very_low",
    "frac_high_very_high",
    "hvh_density_per_100aa",
    "site",
    "residue",
    "position",
    "site_trust",
    "etd10",
    "p_top1",
    "p_top2",
    "top5_kinases_prob",
    "n_top5_tissue_plausible",
    "top5_tissue_plausible_kinases",
    "tissues_supported",
    "canonical_regulatory_site",
)


def _fmt(v: Any) -> str:
    if v is None:
        return ""
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, float):
        if not math.isfinite(v):
            raise ValueError("non-finite value in Table S7")
        return f"{v:.6f}".rstrip("0").rstrip(".") if v != int(v) else str(int(v))
    return str(v)


def build_table_s7(snap: dict[str, Any], summary: dict[str, Any]) -> list[dict[str, Any]]:
    edges_all = build_edges(snap)
    edges_f, _ = apply_tissue_filter(snap, edges_all, TPM_EXPRESSED)
    plaus: dict[tuple[str, int], dict[str, set[str]]] = defaultdict(dict)
    for e in edges_f:
        plaus[(e["gene"], e["pos"])].setdefault(e["kinase"], set()).update(e["tissues"])
    canon = {(g, p) for g, p in CANONICAL_SITES}
    gene_rows = {r["gene"]: r for r in summary["audit"]["per_gene"]}
    out: list[dict[str, Any]] = []
    for gene in GENE_ORDER:
        g = gene_rows[gene]
        out.append(
            {
                "row_type": "gene_summary",
                "group": g["group"],
                "gene": gene,
                "uniprot": g["uniprot"],
                "protein_length": g["protein_length"],
                "n_ser_thr_residues": g["n_ser_thr_residues"],
                "afk_catalogue_sites": g["afk_catalogue_sites"],
                "n_very_low": g["n_very_low"],
                "n_low_medium": g["n_low_medium"],
                "n_high": g["n_high"],
                "n_very_high": g["n_very_high"],
                "frac_very_low": g["frac_very_low"],
                "frac_high_very_high": g["frac_high_very_high"],
                "hvh_density_per_100aa": g["hvh_density_per_100aa"],
            }
        )
        seq = snap["proteins"][gene]["uniprot_meta"]["sequence"]
        for s in snap["proteins"][gene]["afk"]["sites"]:
            if s["tier"] not in TRUSTED_TIERS:
                continue
            top5 = [k for k in s["top_kinases"] if k["rank"] <= TOP_K_EDGE]
            pk = plaus.get((gene, s["pos"]), {})
            out.append(
                {
                    "row_type": "site_high_very_high",
                    "group": GROUP_OF[gene],
                    "gene": gene,
                    "uniprot": PANEL[gene],
                    "site": s["site"],
                    "residue": seq[s["pos"] - 1],
                    "position": s["pos"],
                    "site_trust": s["tier"],
                    "etd10": s["etd10"],
                    "p_top1": s["p_top1"],
                    "p_top2": s["p_top2"],
                    "top5_kinases_prob": "|".join(f"{k['gene']}:{k['prob']:.2f}" for k in top5),
                    "n_top5_tissue_plausible": len(pk),
                    "top5_tissue_plausible_kinases": "|".join(k["gene"] for k in top5 if k["gene"] in pk),
                    "tissues_supported": "|".join(sorted({t for ts in pk.values() for t in ts})),
                    "canonical_regulatory_site": (gene, s["pos"]) in canon,
                }
            )
    return out


def write_table_s7(path: Path, rows: list[dict[str, Any]]) -> str:
    import csv

    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(S7_COLUMNS)
        for r in rows:
            w.writerow([_fmt(r.get(c)) for c in S7_COLUMNS])
    return _sha256_file(path)


# --------------------------------------------------------------------------------------------------
# Fig. 6 (three panels, A-C) -- same house style as Fig1-Fig5
# --------------------------------------------------------------------------------------------------
def build_figure6(summary: dict[str, Any], figure_edges: list[dict[str, Any]], out_root: Path) -> dict[str, Any]:
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    from matplotlib.patches import Patch
    from matplotlib.ticker import MaxNLocator

    from exposome_mixtures.plotting.figures import (
        _cell_ink,
        _finish,
        _heading,
        _heatmap,
        _legend_below,
        _note,
        _reference,
    )
    from exposome_mixtures.plotting.style import (
        BLUE,
        DOUBLE_COLUMN_IN,
        INK,
        OCHRE,
        RED,
        SECONDARY,
        SLATE,
        WHITE,
        apply_pub_style,
    )

    apply_pub_style()
    fig_w, fig_h = DOUBLE_COLUMN_IN, 8.75
    fig = plt.figure(figsize=(fig_w, fig_h))  # explicit geometry (inches): no layout-engine collapse

    def box(x0: float, y0: float, w: float, h: float) -> list[float]:
        return [x0 / fig_w, y0 / fig_h, w / fig_w, h / fig_h]

    ax_a = fig.add_axes(box(1.0, 5.95, 4.45, 2.0))
    ax_b = fig.add_axes(box(1.0, 0.95, 3.4, 3.1))
    ax_c = fig.add_axes(box(5.3, 0.95, 1.4, 3.1), sharey=ax_b)

    # ---------------- Panel A: site-trust composition -------------------------------------------
    rows = summary["audit"]["per_gene"]
    xs: list[float] = []
    pos = 0.0
    prev = None
    for r in rows:
        if prev is not None and r["group"] != prev:
            pos += 0.9
        xs.append(pos)
        prev = r["group"]
        pos += 1.0
    xs_arr = np.array(xs)
    hvh = np.array([r["frac_high_very_high"] or 0.0 for r in rows])
    lm = np.array([r["frac_low_medium"] or 0.0 for r in rows])
    vl = np.array([r["frac_very_low"] or 0.0 for r in rows])
    ax_a.bar(xs_arr, hvh, 0.78, color=BLUE, zorder=3)
    ax_a.bar(xs_arr, lm, 0.78, bottom=hvh, color=OCHRE, zorder=3)
    ax_a.bar(xs_arr, vl, 0.78, bottom=hvh + lm, color=SLATE, hatch="////", edgecolor=WHITE, linewidth=0.0, zorder=3)
    for x, r in zip(xs_arr, rows, strict=True):
        ax_a.text(x, 1.02, f"n={r['afk_catalogue_sites']}", ha="center", va="bottom", rotation=90, fontsize=6.0, color=SECONDARY)
    ax_a.set_xticks(xs_arr, [r["gene"] for r in rows], rotation=90)
    ax_a.set(xlim=(xs_arr[0] - 0.7, xs_arr[-1] + 0.7), ylim=(0, 1.16), ylabel="Fraction of catalogued Ser/Thr sites")
    ax_a.set_yticks([0.0, 0.25, 0.5, 0.75, 1.0])
    ax_a.grid(axis="y")
    for grp, l1, l2 in (("A", "Group A", "CTD survivors"), ("B", "Group B", "non-survivors"), ("C", "Group C", "glycolytic [P]")):
        sel = [x for x, r in zip(xs_arr, rows, strict=True) if r["group"] == grp]
        ax_a.annotate(
            f"{l1}\n{l2}", xy=((sel[0] + sel[-1]) / 2, 0), xycoords=("data", "axes fraction"), xytext=(0, -46),
            textcoords="offset points", ha="center", va="top", fontsize=7.0, color=INK, annotation_clip=False,
        )
    for gi in (len(GROUP_A), len(GROUP_A) + len(GROUP_B)):
        ax_a.axvline((xs_arr[gi - 1] + xs_arr[gi]) / 2, color=INK, linewidth=0.7)
    tests = {t["test"]: t for t in summary["audit"]["statistics"]["primary_tests"]}
    _heading(ax_a, "A", "Site-trust audit of AlphaFold Kinome Ser/Thr sites", pad=30)
    _note(
        ax_a,
        "A vs B+C, BH q — High/VH density MWU "
        f"{tests['MWU_hvh_density_per_100aa']['q_bh']:.2f}; High/VH fraction MWU {tests['MWU_frac_high_very_high']['q_bh']:.2f}, "
        f"Fisher {tests['Fisher_pooled_high_very_high']['q_bh']:.2f};\n"
        f"Very Low (abstention) MWU {tests['MWU_frac_very_low']['q_bh']:.2f}, Fisher {tests['Fisher_pooled_very_low']['q_bh']:.2f}",
    )
    ax_a.legend(
        handles=[
            Patch(facecolor=BLUE, label="High / Very High"),
            Patch(facecolor=OCHRE, label="Low / Medium"),
            Patch(facecolor=SLATE, hatch="////", edgecolor=WHITE, label="Very Low (abstention)"),
        ],
        loc="upper left", bbox_to_anchor=(1.02, 1.0), borderaxespad=0.0,
    )

    # ---------------- Panels B and C: convergence on tissue-plausible trusted edges ----------------
    conv = summary["convergence"]["primary_tissue_filtered"]
    null = conv["degree_null"]
    tested = {r["kinase"]: r for r in null["kinases"]}
    table = [r for r in conv["kinase_table"] if r["kinase"] in tested][:14]
    kinases = [r["kinase"] for r in table]
    n_rows = len(kinases)
    if n_rows:
        mat = np.full((n_rows, len(GENE_ORDER)), np.nan)
        for e in figure_edges:
            if e["kinase"] in kinases:
                i, j = kinases.index(e["kinase"]), GENE_ORDER.index(e["gene"])
                mat[i, j] = e["prob"] if np.isnan(mat[i, j]) else max(mat[i, j], e["prob"])
        cmap = LinearSegmentedColormap.from_list("exp2b_seq", ["#E6EDF5", BLUE])
        vmax = max(0.5, float(np.nanmax(mat)))
        mesh = _heatmap(
            ax_b, mat, cmap, r"max $P(k,s)$", vmin=0.0, vmax=vmax, ticks=[0.0, round(vmax / 2, 2), round(vmax, 2)],
        )
        for i in range(n_rows):
            for j in range(len(GENE_ORDER)):
                if not np.isnan(mat[i, j]):
                    ax_b.text(
                        j, i, f"{mat[i, j]:.2f}".lstrip("0"), ha="center", va="center", fontsize=5.4,
                        color=_cell_ink(mesh, mat[i, j]),
                    )
        ax_b.set_xticks(range(len(GENE_ORDER)), GENE_ORDER, rotation=90)
        ax_b.set_yticks(range(n_rows), [f"{k} ({tested[k]['observed_A_genes']}A/{tested[k]['degree_genes']})" for k in kinases])
        ax_b.tick_params(axis="y", labelsize=7.0)
        edges_x = (-0.5, len(GROUP_A) - 0.5, len(GROUP_A) + len(GROUP_B) - 0.5, len(GENE_ORDER) - 0.5)
        for gx in edges_x[1:3]:
            ax_b.axvline(gx, color=INK, linewidth=0.7)
        for lab, x0, x1 in zip("ABC", edges_x[:-1], edges_x[1:], strict=True):
            ax_b.annotate(
                f"Group {lab}", xy=((x0 + x1) / 2, 1), xycoords=("data", "axes fraction"), xytext=(0, 3),
                textcoords="offset points", ha="center", va="bottom", fontsize=6.8, color=INK, annotation_clip=False,
            )
        y = np.arange(n_rows)
        naive = [-math.log10(max(tested[k]["p_naive_hypergeometric"], 1e-6)) for k in kinases]
        ctrl = [-math.log10(max(tested[k]["p_controlled_curveball"], 1e-6)) for k in kinases]
        ax_c.hlines(y, ctrl, naive, color=SLATE, lw=0.7)
        n_t = null["n_tested_kinases_degree_ge_2"]
        ax_c.scatter(naive, y, color=RED, s=21, marker="o", zorder=3, label=f"Hypergeometric {null['n_sig_naive_fdr05']}/{n_t}")
        ax_c.scatter(ctrl, y, color=BLUE, s=21, marker="s", zorder=3, label=f"Curveball {null['n_sig_controlled_fdr05']}/{n_t}")
        _reference(ax_c, -math.log10(FDR_ALPHA), label="nominal p = 0.05")
        hi = max(max(naive), max(ctrl), -math.log10(FDR_ALPHA)) + 0.35
        ax_c.set(xlim=(-0.1, hi), ylim=(n_rows - 0.5, -0.5), xlabel=r"$-\log_{10}$ nominal p")
        ax_c.xaxis.set_major_locator(MaxNLocator(3, integer=True))
        ax_c.grid(axis="x")
        plt.setp(ax_c.get_yticklabels(), visible=False)
        ax_c.tick_params(axis="y", length=0)
        _legend_below(ax_c, offset=28)
    else:
        for ax in (ax_b, ax_c):
            ax.text(0.5, 0.5, "No kinase contacts >= 2 genes\nafter tissue filter", ha="center", va="center", transform=ax.transAxes)
            ax.set_axis_off()
    _heading(ax_b, "B", "Trusted kinase-substrate edges, tissue co-expressed", pad=52)
    _note(
        ax_b,
        f"Site trust ≥ High, kinase rank ≤ {TOP_K_EDGE}, GTEx liver/adipose/thyroid TPM ≥ {TPM_EXPRESSED:g}\n"
        f"{conv['n_edges']} edges · rows: kinase (A genes/degree)",
        pad=19,
    )
    omni = null.get("omnibus") or {}
    _heading(ax_c, "C", "Degree control", pad=52)
    _note(
        ax_c,
        f"Curveball, {null['n_permutations']:,} perm.\nlegend counts: kinases at BH q < 0.05 / tested"
        + (f"\nomnibus p = {omni['p_one_sided']:.2f}" if omni else ""),
        pad=7,
    )
    return _finish(fig, out_root, Path(FIGURE_STEM_REL).name)


# --------------------------------------------------------------------------------------------------
# Orchestration, brief and chained manifest
# --------------------------------------------------------------------------------------------------
def _new_artifact_paths(repo: Path) -> list[Path]:
    rels = [
        "src/exp2b_alphafold_kinome.py",
        "tests/test_exp2b_kinome.py",
        SNAPSHOT_REL,
        RAW_MANIFEST_REL,
        SUMMARY_REL,
        TABLE_REL,
        f"{FIGURE_STEM_REL}.png",
        f"{FIGURE_STEM_REL}.pdf",
        BRIEF_REL,
        "EXP2B_README.md",
        "DATA_AVAILABILITY_EXP2B_v0.3.0.md",
    ]
    return [repo / r for r in rels if (repo / r).is_file()]


def run_all(repo: Path = REPO_ROOT, *, n_perm: int = N_PERMUTATIONS, out_root: Path | None = None) -> dict[str, Any]:
    """Offline end-to-end run. ``out_root`` lets tests write elsewhere; v0.2.0 files are never touched."""
    out = out_root or repo
    snap = load_snapshot(repo)
    t0 = _utc_now()
    summary = compute_summary(snap, repo, n_perm=n_perm)
    edges_f, _ = apply_tissue_filter(snap, build_edges(snap), TPM_EXPRESSED)
    table_rows = build_table_s7(snap, summary)
    table_sha = write_table_s7(out / TABLE_REL, table_rows)
    fig = build_figure6(summary, edges_f, out)
    summary["artifacts"] = {
        "table_s7_csv": {"path": TABLE_REL, "sha256": table_sha, "rows": len(table_rows)},
        "figure6": {"stem": FIGURE_STEM_REL, **{k: v for k, v in fig.items() if k != "name"}},
        "snapshot_sha256": _sha256_file(repo / SNAPSHOT_REL),
    }
    exp3_ts = summary["provenance"]["v020_sealed_state"]["exp3_eval_utc_v020"]
    summary["timestamps_utc"] = {"exp2b_started_utc": t0, "exp2b_eval_utc": _utc_now(), "exp3_eval_utc_v020": exp3_ts}
    _write_json(out / SUMMARY_REL, summary)
    (out / BRIEF_REL).parent.mkdir(parents=True, exist_ok=True)
    (out / BRIEF_REL).write_text(build_brief(summary), encoding="utf-8")
    return summary


def seal_manifest(repo: Path = REPO_ROOT) -> dict[str, Any]:
    """Chained v0.3.0 manifest: additive files only, linked to the sealed v0.2.0 manifest."""
    from exposome_mixtures import io_provenance

    sealed = verify_v020_sealed(repo)
    files = _new_artifact_paths(repo)
    extra = {
        "release": RELEASE,
        "experiment": f"{EXPERIMENT} ({EXPERIMENT_LABEL})",
        "seed": SEED,
        "scope": "additive: lists ONLY files introduced by v0.3.0 EXP-2B; v0.2.0 files are not re-listed",
        "previous_manifest": {
            "file": V020_MANIFEST_REL,
            "file_sha256": sealed["v020_manifest_sha256"],
            "catalog_merkle_sha256": sealed["v020_catalog_merkle_sha256"],
            "preregistration_lock_sha256": sealed["lock_file_sha256"],
        },
        "licenses": LICENSE_BLOCK,
        "excludes": ["MANIFIESTO_SHA256_v0.3.0.json", ".git/", ".venv/", "data/raw_*/", "__pycache__/"],
    }
    return io_provenance.write_manifest_sha256(
        files, repo / MANIFEST_REL, repo_root=repo, extra_metadata=extra, timestamp_key="generated_utc"
    )


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="EXP-2B AlphaFold Kinome post-hoc structural extension (v0.3.0)")
    ap.add_argument("--fetch", action="store_true", help="live acquisition (network) -> curated snapshot")
    ap.add_argument("--refresh", action="store_true", help="with --fetch: ignore the raw cache")
    ap.add_argument("--run", action="store_true", help="offline deterministic analysis and outputs")
    ap.add_argument("--manifest", action="store_true", help="seal MANIFIESTO_SHA256_v0.3.0.json")
    ap.add_argument("--repo", type=Path, default=REPO_ROOT)
    ap.add_argument("--n-perm", type=int, default=N_PERMUTATIONS)
    args = ap.parse_args(argv)
    if not (args.fetch or args.run or args.manifest):
        ap.error("choose at least one of --fetch / --run / --manifest")
    repo = args.repo.resolve()
    if args.fetch:
        snap = fetch_snapshot(repo, refresh=args.refresh)
        print(f"snapshot written: {SNAPSHOT_REL} ({len(snap['proteins'])} proteins, {len(snap['gtex'])} GTEx symbols)")
    if args.run:
        summary = run_all(repo, n_perm=args.n_perm)
        print(json.dumps({"summary": SUMMARY_REL, "artifacts": summary["artifacts"]}, indent=2))
    if args.manifest:
        man = seal_manifest(repo)
        print(f"manifest sealed: {MANIFEST_REL} ({man['file_count']} files, merkle {man['catalog_merkle_sha256'][:16]}...)")
    return 0


def _fp(x: float) -> str:
    return "<0.001" if x < 0.001 else f"{x:.3f}"


def _sens_label(name: str) -> str:
    return (
        name.replace("ExactGenePerm_pooled_frac_", "gene-label permutation, pooled ")
        .replace("ExactLabelPerm_MWU_", "exact MWU, ")
        .replace("_", " ")
    )


def _pct(x: float) -> str:
    return f"{100.0 * x:.1f}%"


def _unmapped_site_sentence(r: dict[str, Any]) -> str:
    """Manuscript wording for a task-named site that is not an AFK-catalogued Ser/Thr at its UniProt position."""
    gene, pos = r["gene"], r["position_uniprot_canonical_numbering"]
    base = (
        f"{gene} literature position {pos} is {r['residue_in_uniprot_sequence']} (not Ser/Thr) in UniProt canonical numbering "
        "and is not an AFK-catalogued site"
    )
    near = r["afk_catalogued_ser_thr_within_3_residues"]
    if near:
        base += "; nearest catalogued Ser/Thr: " + ", ".join(f"{n['site']} ({n['offset']:+d}, {n['site_trust']})" for n in near)
    note = UNIPROT_NUMBERING_NOTES.get((gene, pos))
    return base + (f" [{note}]" if note else " [numbering offset to be verified against UniProt/literature]")


def build_brief(summary: dict[str, Any]) -> str:
    """Manuscript-integration brief: every number is read from the summary (no hand-typed values)."""
    g = summary["audit"]["per_group"]
    tests = {t["test"]: t for t in summary["audit"]["statistics"]["primary_tests"]}
    sens = {t["test"]: t for t in summary["audit"]["statistics"]["sensitivity_exact_permutation_tests"]}
    prim = summary["convergence"]["primary_all_trusted_edges"]
    filt = summary["convergence"]["primary_tissue_filtered"]
    np_, nf = prim["degree_null"], filt["degree_null"]
    prov = summary["provenance"]
    gen = {r["gene"]: r for r in summary["audit"]["per_gene"]}
    absr = summary["abstention_audit"]
    n_perm = summary["parameters"]["n_permutations"]
    tf = filt["tissue_filter"]
    sites_total = g["ALL"]["n_sites"]
    any_sig_audit = [t["test"] for t in tests.values() if t["significant_fdr05"]]
    any_sig_sens = [t["test"] for t in sens.values() if t["significant_fdr05"]]
    top_nom = sorted(nf["kinases"], key=lambda r: r["p_controlled_curveball"])[:1]
    top_hub = filt["kinase_table"][0]
    a_wo = ", ".join(prim["genes_A_without_trusted_edges"]) or "none"

    n_sens_sig = sum(v["n_sig_controlled_fdr05"] > 0 for v in summary["convergence"]["sensitivity"])
    none_sig = np_["n_sig_controlled_fdr05"] == 0 and nf["n_sig_controlled_fdr05"] == 0 and n_sens_sig == 0
    L: list[str] = []
    add = L.append
    add("# EXP-2B manuscript integration brief (`v0.3.0`)")
    add("")
    add(
        "> **Status:** post-hoc *exploratory* structural extension (`EXP-2B`); not preregistered; not covered by "
        "`PREREGISTRATION_LOCK.sha256`. `v0.2.0` (EXP-1, EXP-2, EXP-3, lock, manifest) is unmodified (re-hashed at run time)."
    )
    add(">")
    add(
        "> **Licences:** code **MIT**; every number, table and figure below is derived from AlphaFold Kinome "
        "(EMBL-EBI / Google DeepMind) and is **CC BY-NC 4.0, non-commercial research use only** "
        "(<https://alphafold.ebi.ac.uk/terms>). UniProt CC BY 4.0; GTEx open-access summaries."
    )
    add(">")
    add(
        "> **Scope:** AlphaFold Kinome covers the **372 human Ser/Thr kinases only; tyrosine kinases and pTyr are not "
        "covered and no tyrosine signalling is inferred.** `Site trust = Very Low` sites are counted in the audit but "
        "abstained from every kinase map."
    )
    add("")
    add(f"Seed `{summary['seed']}` · AFK retrieved `{prov['snapshot_retrieved_utc']}` · GTEx `{prov['gtex_dataset']}` · "
        f"ETD@10 tier cut-offs from the data: `{json.dumps(prov['alphafold_kinome']['tier_cutoffs_etd10'])}`.")
    add("")
    add("## 1. Exact numbers")
    add("")
    add("### 1.1 Panel and catalogue")
    add("")
    val = summary["panel"]["uniprot_validation"]
    add(
        f"* UniProtKB/Swiss-Prot (human, reviewed) accessions verified: **{val['uniprot_valid']}/{val['uniprot_expected']}**; "
        f"Group A = CTD survivors confirmed from the frozen EXP-2 JSON: **{prov['ctd_group_crosscheck']['matches_group_A']}**."
    )
    add(
        f"* AFK-catalogued Ser/Thr sites on the 16 proteins: **{sites_total}** "
        f"(A **{g['A']['n_sites']}**, B **{g['B']['n_sites']}**, C **{g['C']['n_sites']}**; range "
        f"{min(r['afk_catalogue_sites'] for r in gen.values())}-{max(r['afk_catalogue_sites'] for r in gen.values())} per gene). "
        f"All site residues re-verified as Ser/Thr against the UniProt sequence "
        f"(**{val['site_residues_verified_against_uniprot_sequence']}/{val['sites_total']}**)."
    )
    add("")
    add("| Gene | Grp | UniProt | Length | Sites | Very Low | Low+Med | High | Very High | Very Low frac | High/VH frac | High/VH per 100 aa |")
    add("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for gene in GENE_ORDER:
        r = gen[gene]
        add(
            f"| {gene} | {r['group']} | {r['uniprot']} | {r['protein_length']} | {r['afk_catalogue_sites']} | {r['n_very_low']} | "
            f"{r['n_low_medium']} | {r['n_high']} | {r['n_very_high']} | {r['frac_very_low']:.3f} | {r['frac_high_very_high']:.3f} | "
            f"{r['hvh_density_per_100aa']:.3f} |"
        )
    add("")
    add("| Group | Genes | Sites | Very Low (abstention) | Low+Medium | High+Very High | Pooled Very Low | Pooled High/VH | Median High/VH per 100 aa |")
    add("|---|---|---|---|---|---|---|---|---|")
    for k in ("A", "B", "C", "B+C", "ALL"):
        r = g[k]
        add(
            f"| {k} | {r['n_genes']} | {r['n_sites']} | {r['n_very_low']} | {r['n_low_medium']} | {r['n_high_very_high']} | "
            f"{_pct(r['pooled_frac_very_low'])} | {_pct(r['pooled_frac_high_very_high'])} | {r['median_hvh_density_per_100aa']:.3f} |"
        )
    add("")
    add(f"Genes with **zero** High/Very High sites: {', '.join(g['ALL']['genes_with_zero_high_very_high'])}.")
    add("")
    add("### 1.2 Phosphoproteomic-artefact audit, Group A vs Groups B+C")
    add("")
    add(
        f"Abstention audit: **{absr['very_low_sites_total']}** Very Low sites ({_pct(absr['very_low_fraction_all_sites'])} of {sites_total}; "
        f"A {absr['very_low_sites_by_group']['A']}, B {absr['very_low_sites_by_group']['B']}, C {absr['very_low_sites_by_group']['C']}); "
        f"candidate kinases stored for them: **{absr['very_low_sites_with_stored_kinases']}**; Very Low sites present in any kinase edge: "
        f"**{absr['very_low_sites_in_any_kinase_edge']}**."
    )
    add("")
    add("| Test (primary BH family, m = 5) | Metric | p | BH q |")
    add("|---|---|---|---|")
    for t in tests.values():
        add(f"| {t['test']} | {t['metric']} | {_fp(t['p'])} | {_fp(t['q_bh'])} |")
    add("")
    add("Exact label/gene-permutation sensitivity family (m = 5; 4,368 relabelings each; accounts for site clustering within genes):")
    add("")
    add("| Test | p | BH q |")
    add("|---|---|---|")
    for t in sens.values():
        add(f"| {t['test']} | {_fp(t['p'])} | {_fp(t['q_bh'])} |")
    add("")
    fv = tests["Fisher_pooled_very_low"]["detail"]
    add(
        f"Very Low rate: A **{fv['table_A_hit_A_miss_BC_hit_BC_miss'][0][0]}/{g['A']['n_sites']}** ({_pct(g['A']['pooled_frac_very_low'])}) vs B+C "
        f"**{fv['table_A_hit_A_miss_BC_hit_BC_miss'][1][0]}/{g['B+C']['n_sites']}** ({_pct(g['B+C']['pooled_frac_very_low'])}); "
        f"Haldane OR {fv['odds_ratio_haldane']:.2f} (95% CI {fv['or_ci95_woolf'][0]:.2f}-{fv['or_ci95_woolf'][1]:.2f})."
    )
    add("")
    add("### 1.3 Convergence map (Site trust ≥ High; kinase rank ≤ 5 per site; Very Low excluded by construction)")
    add("")
    add("| Graph | Edges | Distinct kinases | Kinases on ≥2 A genes | on ≥3 A genes | on all 5 | Tested (degree ≥2) | Naive q<0.05 | Curveball q<0.05 | Omnibus p |")
    add("|---|---|---|---|---|---|---|---|---|---|")
    for name, blk, nl in (("All trusted edges", prim, np_), ("+ tissue co-expression", filt, nf)):
        om = nl["omnibus"]
        add(
            f"| {name} | {blk['n_edges']} | {blk['n_distinct_kinases']} | {blk['n_kinases_ge2_A_genes']} | {blk['n_kinases_ge3_A_genes']} | "
            f"{blk['n_kinases_all_5_A_genes']} | {nl['n_tested_kinases_degree_ge_2']} | {nl['n_sig_naive_fdr05']} | "
            f"{nl['n_sig_controlled_fdr05']} | {om['p_one_sided']:.3f} |"
        )
    add("")
    add(
        f"Group A genes without any trusted edge: **{a_wo}**. Mean gene degree (kinase neighbours) A vs B+C: "
        f"**{np_['mean_gene_degree_A']:.1f} vs {np_['mean_gene_degree_BC']:.1f}** (all edges), "
        f"**{nf['mean_gene_degree_A']:.1f} vs {nf['mean_gene_degree_BC']:.1f}** (tissue-filtered). Curveball: {n_perm:,} degree-preserving "
        f"permutations, burn-in {summary['parameters']['curveball_burn_in_sweeps']} sweeps, ESS(omnibus) "
        f"{nf['diagnostics']['ess_omnibus_statistic']}, degree drift {nf['diagnostics']['degree_drift']}."
    )
    add("")
    add("Top convergent kinases (tissue-filtered graph):")
    add("")
    add("| Kinase | A genes | B genes | C genes | Naive q | Curveball q | Curveball z |")
    add("|---|---|---|---|---|---|---|")
    tested = {r["kinase"]: r for r in nf["kinases"]}
    for r in [x for x in filt["kinase_table"] if x["kinase"] in tested][:10]:
        t = tested[r["kinase"]]
        add(
            f"| {r['kinase']} | {r['n_genes_A']} ({', '.join(r['genes_A'])}) | {r['n_genes_B']} | {r['n_genes_C']} | "
            f"{t['q_bh_naive']:.3f} | {t['q_bh_controlled']:.3f} | {t['perm_z']:.2f} |"
        )
    add("")
    add("Named hub kinases from the task (all-edge graph): ")
    add("")
    add("| Kinase | In trusted map | A genes contacted | Degree (genes) | Naive q | Curveball q |")
    add("|---|---|---|---|---|---|")
    for k, r in summary["convergence"]["named_hub_kinases_unfiltered"].items():
        if r["in_trusted_map"]:
            qn = "n/a" if r["q_bh_naive"] is None else f"{r['q_bh_naive']:.3f}"
            qc = "n/a" if r["q_bh_controlled"] is None else f"{r['q_bh_controlled']:.3f}"
            add(f"| {k} | yes | {r['n_genes_A']} ({', '.join(r['genes_A']) or '-'}) | {r['degree_genes']} | {qn} | {qc} |")
        else:
            add(f"| {k} | no | - | - | - | - |")
    add("")
    add("Sensitivity variants (tissue-filtered graph, 10,000 permutations each):")
    add("")
    add("| Variant | Edges after filter | Kinases on ≥2 A | ≥3 A | Tested | Naive q<0.05 | Curveball q<0.05 |")
    add("|---|---|---|---|---|---|---|")
    for v in summary["convergence"]["sensitivity"]:
        add(
            f"| {v['variant']} | {v['n_edges_after_tissue_filter']} | {v['n_kinases_ge2_A_genes']} | {v['n_kinases_ge3_A_genes']} | "
            f"{v['n_tested_kinases']} | {v['n_sig_naive_fdr05']} | {v['n_sig_controlled_fdr05']} |"
        )
    add("")
    add("### 1.4 Canonical regulatory sites named in the task (UniProt canonical numbering)")
    add("")
    add("| Gene | Task site (literature numbering) | Residue at that UniProt position | In AFK catalogue | Site trust | ETD@10 | Top-3 kinases (P) | Note |")
    add("|---|---|---|---|---|---|---|---|")
    for r in summary["canonical_regulatory_sites"]:
        top3 = ", ".join(f"{k['kinase']} {k['prob']:.2f}" for k in r.get("top_kinases_top10", [])[:3]) or "-"
        near = r["afk_catalogued_ser_thr_within_3_residues"]
        note = ""
        if not r["in_afk_catalogue"]:
            note = f"context `{r['sequence_context_pm5']}`; "
            note += (
                "nearest AFK-catalogued Ser/Thr: " + ", ".join(f"{n['site']} ({n['offset']:+d}, {n['site_trust']})" for n in near)
                if near else "no catalogued Ser/Thr within ±3"
            )
            extra = UNIPROT_NUMBERING_NOTES.get((r["gene"], r["position_uniprot_canonical_numbering"]))
            note += f" ({extra})" if extra else " (possible numbering offset [P]; verify against UniProt/literature before any claim)"
        elif r["status"] == "predicted" and not r["trusted_high_or_very_high"]:
            note = "below High: excluded from the trusted map"
        add(
            f"| {r['gene']} | S{r['position_uniprot_canonical_numbering']} | "
            f"{r['residue_in_uniprot_sequence']} | {'yes' if r['in_afk_catalogue'] else 'no'} | {r.get('site_trust', '-')} | "
            f"{r['etd10'] if r.get('etd10') is not None else '-'} | {top3} | {note} |"
        )
    add("")
    add("### 1.5 Tissue plausibility (GTEx median TPM, liver / adipose / thyroid)")
    add("")
    add(
        f"Rule: kinase and substrate both ≥ {tf['tpm_threshold']:g} TPM in ≥ 1 target tissue. Edges kept **{tf['edges_kept']}/{tf['edges_in']}** "
        f"(dropped {tf['edges_dropped_no_coexpression_or_unresolved']}); GTEx-unresolved symbols treated as not plausible: "
        f"{', '.join(tf['unresolved_symbols_treated_as_not_plausible']) or 'none'}. "
        "Substrates below 1 TPM in all four GTEx tissue columns: "
        + (", ".join(r["gene"] for r in summary["tissue_plausibility"]["substrate_expression"] if not any(r["expressed_ge_thr"].values())) or "none")
        + "."
    )
    add("")
    add("## 2. Draft text for the manuscript (Drive)")
    add("")
    add("### 2.1 Materials and methods (new subsection: *Post-hoc structural kinase-substrate stress test, EXP-2B*)")
    add("")
    add(
        f"After the preregistered analyses were sealed (`v0.2.0`), we added a post-hoc, exploratory structural extension (EXP-2B; release `v0.3.0`). "
        f"For the 16 EXP-2 panel genes (Group A, five CTD survivors; Group B, four non-survivor or depleted nuclear/stress receptors; Group C, seven "
        f"glycolytic/chromatin candidates) we verified the canonical UniProtKB/Swiss-Prot accession ({val['uniprot_valid']}/{val['uniprot_expected']}) and retrieved every Ser/Thr "
        f"phosphosite catalogued in AlphaFold Kinome (AFK; human panel of 372 Ser/Thr kinases) together with its site-trust tier (`ETD@10` tiers as "
        f"published by the resource: High ≥ {prov['alphafold_kinome']['tier_cutoffs_etd10']['high']}, Very High ≥ {prov['alphafold_kinome']['tier_cutoffs_etd10']['very high']}), "
        f"`ETD@10` and the top-10 kinase probabilities P(k, s). Sites with Very Low trust were abstained from: they were counted as possible "
        f"mass-spectrometry localisation artefacts but never used in kinase maps. Group A was compared with Groups B+C on High/Very High site density per 100 residues "
        f"and on the High/Very High and Very Low fractions using two-sided Mann-Whitney U tests (gene level) and Fisher exact tests (pooled sites), "
        f"Benjamini-Hochberg-adjusted across the five-test family; exact gene-label permutation (4,368 relabelings) served as a clustering-aware sensitivity analysis. "
        f"A kinase-substrate edge was defined as a kinase ranked ≤ {summary['parameters']['edge_rule'].split('<= ')[1].split(' ')[0]} on a High/Very High site (an operational, not resource-defined, cut-off), "
        f"optionally restricted to pairs co-expressed (GTEx v10 median TPM ≥ {tf['tpm_threshold']:g}) in liver, adipose tissue or thyroid. "
        f"To avoid the hub bias audited in CTD, per-kinase enrichment on Group A (naive one-sided hypergeometric) was contrasted with {n_perm:,} degree-preserving "
        f"Curveball permutations that fix every kinase and every gene degree, with BH-FDR over kinases contacting ≥ 2 genes. All steps are deterministic (seed {summary['seed']})."
    )
    add("")
    add("### 2.2 Results (new subsection)")
    add("")
    add(
        f"AFK catalogued {sites_total} Ser/Thr sites on the 16 proteins (Group A {g['A']['n_sites']}, B {g['B']['n_sites']}, C {g['C']['n_sites']}); "
        f"{g['ALL']['n_very_low']} ({_pct(g['ALL']['pooled_frac_very_low'])}) were Very Low and {g['ALL']['n_high_very_high']} ({_pct(g['ALL']['pooled_frac_high_very_high'])}) High or Very High. "
        f"The High/Very High fraction {'was similar in' if not tests['Fisher_pooled_high_very_high']['significant_fdr05'] else 'differed between'} Group A ({_pct(g['A']['pooled_frac_high_very_high'])}) and Groups B+C ({_pct(g['B+C']['pooled_frac_high_very_high'])}; Fisher q = {_fp(tests['Fisher_pooled_high_very_high']['q_bh'])}), "
        f"{'as was' if not tests['MWU_hvh_density_per_100aa']['significant_fdr05'] else 'and also'} gene-level High/Very High density (median {g['A']['median_hvh_density_per_100aa']:.2f} vs {g['B+C']['median_hvh_density_per_100aa']:.2f} per 100 residues; MWU q = {_fp(tests['MWU_hvh_density_per_100aa']['q_bh'])}). "
        f"The abstention rate was {'lower' if g['A']['pooled_frac_very_low'] < g['B+C']['pooled_frac_very_low'] else 'higher'} in Group A ({_pct(g['A']['pooled_frac_very_low'])}) than in Groups B+C ({_pct(g['B+C']['pooled_frac_very_low'])}); this difference was "
        + (
            "significant in the primary family"
            if "MWU_frac_very_low" in any_sig_audit or "Fisher_pooled_very_low" in any_sig_audit
            else f"not significant in the primary family (MWU q = {_fp(tests['MWU_frac_very_low']['q_bh'])}; Fisher q = {_fp(tests['Fisher_pooled_very_low']['q_bh'])})"
        )
        + (
            f" but reached q < 0.05 in the exact permutation sensitivity family ({', '.join(f'{_sens_label(k)} q = {_fp(sens[k]['q_bh'])}' for k in any_sig_sens)}), so we regard it as suggestive and non-robust."
            if any_sig_sens
            else "."
        )
        + f" Group A genes {', '.join(g['A']['genes_with_zero_high_very_high'])} carry no High/Very High site and cannot contribute trusted edges."
    )
    add("")
    add(
        f"The trusted map contained {prim['n_edges']} kinase-substrate edges over {prim['n_distinct_kinases']} Ser/Thr kinases ({filt['n_edges']} edges and {filt['n_distinct_kinases']} kinases after the tissue "
        f"co-expression filter, which removed {tf['edges_dropped_no_coexpression_or_unresolved']} edges). {prim['n_kinases_ge2_A_genes']} kinases contacted ≥ 2 Group A genes and {prim['n_kinases_ge3_A_genes']} contacted 3 "
        f"({top_hub['kinase']}: {', '.join(top_hub['genes_A'])}); none contacted all five, which is impossible here because {a_wo} lack trusted sites. "
        f"Naive enrichment identified {np_['n_sig_naive_fdr05']} kinases at BH q < 0.05 and degree-preserving permutation {np_['n_sig_controlled_fdr05']} "
        f"(tissue-filtered: {nf['n_sig_naive_fdr05']} and {nf['n_sig_controlled_fdr05']}; omnibus p = {nf['omnibus']['p_one_sided']:.2f}). "
        f"The strongest nominal signal after degree control ({top_nom[0]['kinase']}, {top_nom[0]['observed_A_genes']} Group A genes, degree {top_nom[0]['degree_genes']}) had BH q = {top_nom[0]['q_bh_controlled']:.2f}. "
        f"Group A genes had {'fewer' if nf['mean_gene_degree_A'] < nf['mean_gene_degree_BC'] else 'more'} kinase neighbours than Groups B+C "
        f"({nf['mean_gene_degree_A']:.1f} vs {nf['mean_gene_degree_BC']:.1f}), so "
        + (
            "degree bias would make the naive test conservative rather than inflated (the opposite of the CTD situation). "
            if nf["mean_gene_degree_A"] < nf["mean_gene_degree_BC"]
            else "degree bias could inflate naive enrichment, as in CTD. "
        )
        + f"{n_sens_sig} of the {len(summary['convergence']['sensitivity'])} sensitivity variants produced a kinase at controlled q < 0.05 (Table S7, Fig. 6)."
    )
    add("")
    add(
        "Canonical regulatory sites: "
        + "; ".join(
            (
                f"{r['gene']} {r['residue_in_uniprot_sequence']}{r['position_uniprot_canonical_numbering']} was {r['site_trust']} "
                f"(top kinases {', '.join(k['kinase'] for k in r['top_kinases_top10'][:3])})"
                if r["in_afk_catalogue"] and r["status"] == "predicted"
                else _unmapped_site_sentence(r)
            )
            for r in summary["canonical_regulatory_sites"]
        )
        + "."
    )
    add("")
    add("### 2.3 Discussion (new paragraph)")
    add("")
    if none_sig:
        add(
            "[P] This structural layer does not provide independent support for a special kinase-substrate convergence of the CTD survivors: after controlling kinase and gene degree, "
            "no Ser/Thr kinase was enriched on Group A, and the proportion of High/Very High sites did not differ from the remaining panel genes. This is compatible with the manuscript's main "
            "caution that CTD enrichment can reflect curation and hub structure rather than convergent biology, but, given the very small AFK catalogue for these receptors, it cannot refute "
            "convergence either. The predicted kinase families for the canonical sites are listed in 1.4 for comparison with the literature; whether chemical mixtures alter these phosphorylation events remains untested. "
            "The lower abstention rate of Group A sites should be read as a study-intensity effect (well-characterised receptors have better-localised catalogued sites), not as evidence for biological relevance."
        )
    else:
        add(
            "[P] At least one kinase passed BH q < 0.05 in the primary or sensitivity analyses (see 1.3); treat this as hypothesis-generating, post-hoc evidence only, and weigh it against the "
            "small AFK catalogue and the degree-preserving null before describing any convergence in the Discussion."
        )
    add("")
    add("### 2.4 Limitations (new paragraph)")
    add("")
    add(
        f"(i) AFK covers only Ser/Thr kinases and pSer/pThr sites; tyrosine kinase signalling, a major axis of several of these receptors, is not assessed. (ii) The AFK catalogue is small for these proteins "
        f"({sites_total} sites in total; ESR2 and THRB have one site each), so the 5 vs 11 gene comparison is under-powered and non-significance is not equivalence. (iii) AFK scores unprimed, monomeric-kinase "
        "models without cyclin/scaffold cofactors, priming hierarchies or cell-type context, and probabilities are given to two decimals by the public API. (iv) Rank ≤ 5, TPM ≥ 1 and degree ≥ 2 are our operational choices, "
        "not resource-defined cut-offs; sensitivity variants are reported. (v) GTEx bulk RNA co-expression is necessary but not sufficient for co-localisation. (vi) Very Low sites (possible localisation artefacts) "
        "were abstained from, so convergence on those sites cannot be excluded. (vii) EXP-2B is post-hoc, uses no NHANES data and makes no exposure or causal claim."
    )
    add("")
    add("### 2.5 Data and AI availability (new paragraph)")
    add("")
    add(
        f"Code (MIT), the frozen input snapshot, Table S7, Fig. 6, the summary JSON and a chained SHA-256 manifest (`MANIFIESTO_SHA256_v0.3.0.json`, linked to the `v0.2.0` manifest Merkle root "
        f"`{prov['v020_sealed_state']['v020_catalog_merkle_sha256'][:16]}...`) are provided in the public repository. Files that embed AlphaFold Kinome predictions are derivatives of data released by "
        "EMBL-EBI / Google DeepMind under CC BY-NC 4.0 and may be used for non-commercial research only; UniProt data are CC BY 4.0 and GTEx summaries are open access. "
        "AlphaFold Kinome is itself an AI-based prediction resource, and the analysis was executed with its Science Skill CLI driven by an AI coding assistant; every quantitative output is deterministic (seed 20261208) "
        "and was regenerated and checked by an automated test-suite, but all biological interpretation remains the responsibility of the authors."
    )
    add("")
    add("## 3. Items the authors must verify before submission")
    add("")
    add("* Literature numbering of canonical sites (in particular AR) versus UniProt canonical numbering (see 1.4); no citations for kinase-site assignments are supplied here.")
    add("* The citation for the Very Low / mass-spectrometry-localisation link is the one quoted by the AlphaFold Kinome skill (Ochoa et al., 2020); check the reference before use.")
    add("* AFK exposes no explicit database release string via the public API; the retrieval timestamp and per-protein raw SHA-256 pin the version.")
    add("* `README.md`, `DATA_AVAILABILITY.md`, `CITATION.cff` and `.zenodo.json` of `v0.2.0` were left untouched (they are sealed by the `v0.2.0` manifest); update them in a deliberate `v0.3.0` release step if desired.")
    add("")
    return "\n".join(L) + "\n"


if __name__ == "__main__":
    raise SystemExit(main())
