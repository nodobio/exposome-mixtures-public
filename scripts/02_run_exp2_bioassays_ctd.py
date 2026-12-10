#!/usr/bin/env python3
"""Run EXP-2: ToxCast/Tox21 invitrodb v4.3 bioactivity, CTD human convergence, and GEO triangulation.

Strictly deterministic (SEED = 20261208), streaming-only (no large zip/gz extraction to disk),
never issues HTTP HEAD requests, and writes strict JSON (allow_nan=False).
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

import yaml

from exposome_mixtures import SEED
from exposome_mixtures.bioassays.ctd import run_ctd_convergence
from exposome_mixtures.bioassays.geo import run_geo_triangulation
from exposome_mixtures.bioassays.ingest import (
    parse_geo_suppl_html_sizes,
    seal_raw_exp2_manifest,
    stream_download,
)
from exposome_mixtures.bioassays.toxcast import run_toxcast_extraction
from exposome_mixtures.io_provenance import read_json_strict, sha256_file, utc_now_iso, write_json_strict


def ensure_downloads(
    repo_root: Path,
    chemicals_cfg: dict[str, Any],
    pathways_cfg: dict[str, Any],
    *,
    skip_download: bool = False,
) -> dict[str, dict[str, Any]]:
    """Ensure all EXP-2 raw public files exist in data/raw_exp2/ and gather provenance records."""
    raw_dir = repo_root / "data" / "raw_exp2"
    raw_dir.mkdir(parents=True, exist_ok=True)
    records: dict[str, dict[str, Any]] = {}

    # Load any existing partial download metadata recorded during streaming ingestion
    for meta_file in sorted(raw_dir.glob("_download_records_part*.json")):
        part = json.loads(meta_file.read_text(encoding="utf-8"))
        if isinstance(part, dict):
            for rel, rec in part.items():
                records[rel] = rec

    if skip_download:
        return records

    dtxsids = [c["dtxsid"] for c in chemicals_cfg["chemicals"]]
    for key in (
        "toxcast_cytotox",
        "toxcast_assay_annotations",
        "toxcast_target_mappings",
        "toxcast_analytical_qc",
        "toxcast_pubchem_zip",
        "ctd_chem_gene_ixns",
    ):
        src = pathways_cfg["raw_sources"][key]
        dest = raw_dir / src["filename"]
        rec = stream_download(src["url"], dest, repo_root=repo_root, method="GET", timeout=600.0)
        rec["source_key"] = key
        rec["source_name"] = src["source_name"]
        records[rec["relative_path"]] = rec

    ice_src = pathways_cfg["raw_sources"]["ntp_ice_search"]
    ice_dest = raw_dir / ice_src["filename"]
    rec_ice = stream_download(
        ice_src["url"],
        ice_dest,
        repo_root=repo_root,
        method="POST",
        json_body={"chemids": dtxsids},
        timeout=240.0,
        headers={"Accept": "application/json", "Content-Type": "application/json"},
    )
    rec_ice["source_key"] = "ntp_ice_search"
    rec_ice["source_name"] = ice_src["source_name"]
    records[rec_ice["relative_path"]] = rec_ice

    for g in pathways_cfg["geo_transcriptomics"]:
        acc = g["accession"]
        m_dest = raw_dir / f"{acc}_series_metadata.txt"
        r1 = stream_download(g["quick_url"], m_dest, repo_root=repo_root, method="GET", timeout=120.0)
        r1["source_key"] = f"geo_{acc.lower()}_metadata"
        r1["source_name"] = f"NCBI GEO {acc} series SOFT metadata"
        records[r1["relative_path"]] = r1

        s_dest = raw_dir / f"{acc}_suppl_index.html"
        r2 = stream_download(g["matrix_dir_url"], s_dest, repo_root=repo_root, method="GET", timeout=120.0)
        r2["source_key"] = f"geo_{acc.lower()}_suppl_index"
        r2["source_name"] = f"NCBI GEO {acc} supplementary file listing"
        records[r2["relative_path"]] = r2

        items = parse_geo_suppl_html_sizes(s_dest.read_text(encoding="utf-8", errors="ignore"))
        for it in items:
            fn = it["filename"]
            if "count_data" in fn.lower():
                continue
            sz = it["size_label"]
            compact = sz.endswith("K") or (sz.endswith("M") and float(sz[:-1]) <= 6.0)
            if compact and fn.endswith((".xlsx", ".txt.gz", ".csv.gz", ".tsv.gz")):
                r3 = stream_download(
                    g["matrix_dir_url"] + fn,
                    raw_dir / fn,
                    repo_root=repo_root,
                    method="GET",
                    timeout=180.0,
                )
                r3["source_key"] = f"geo_{acc.lower()}_suppl"
                r3["source_name"] = f"NCBI GEO {acc} compact supplementary file {fn}"
                records[r3["relative_path"]] = r3

    return records


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--repo-root",
        type=Path,
        default=Path(__file__).resolve().parents[1],
        help="Path to repository root directory.",
    )
    parser.add_argument(
        "--skip-download",
        action="store_true",
        help="Use already downloaded files inside data/raw_exp2/ without issuing HTTP requests.",
    )
    parser.add_argument(
        "--n-permutations",
        type=int,
        default=None,
        help="Override number of CTD degree-preserving permutations (default: 10000 from YAML).",
    )
    parser.add_argument(
        "--burn-in-sweeps",
        type=int,
        default=400,
        help="Curveball MCMC burn-in sweeps before sampling (default: 400; >=300k accepted trades).",
    )
    parser.add_argument(
        "--thin-sweeps",
        type=int,
        default=2,
        help="Curveball MCMC thinning sweeps per retained permutation draw (default: 2).",
    )
    args = parser.parse_args()

    repo_root = args.repo_root.resolve()
    raw_dir = repo_root / "data" / "raw_exp2"
    curated_dir = repo_root / "data" / "curated"
    results_dir = repo_root / "results"
    curated_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)

    chemicals_cfg = yaml.safe_load((repo_root / "config" / "chemicals_panel.yaml").read_text(encoding="utf-8"))
    pathways_cfg = yaml.safe_load((repo_root / "config" / "pathways_targets.yaml").read_text(encoding="utf-8"))

    exp2_started_utc = utc_now_iso()
    dl_records = ensure_downloads(repo_root, chemicals_cfg, pathways_cfg, skip_download=args.skip_download)

    # Preserve existing sealed raw EXP-2 manifest on --skip-download (verifying sizes & hashes read-only)
    manifest_path = curated_dir / "manifest_raw_exp2_sha256.json"
    if args.skip_download and manifest_path.is_file():
        manifest = read_json_strict(manifest_path)
        for entry in manifest["files"]:
            fp = repo_root / entry["relative_path"]
            if not fp.is_file() or fp.stat().st_size != entry["bytes"] or sha256_file(fp) != entry["sha256"]:
                raise RuntimeError(f"Cached raw EXP-2 integrity mismatch: {entry['relative_path']}")
        print(
            f"[EXP-2] Verified existing raw manifest (preserved unchanged): {manifest['file_count']} files, "
            f"{manifest['total_bytes']:,} B, merkle={manifest['catalog_merkle_sha256'][:16]}...",
            flush=True,
        )
    else:
        manifest = seal_raw_exp2_manifest(
            raw_dir,
            manifest_path,
            repo_root=repo_root,
            records_by_rel=dl_records,
        )
        print(
            f"[EXP-2] Raw manifest sealed: {manifest['file_count']} files, "
            f"{manifest['total_bytes']:,} B, merkle={manifest['catalog_merkle_sha256'][:16]}...",
            flush=True,
        )

    # 1) ToxCast/Tox21 invitrodb v4.3 + cytotoxicity burst Z >= 3 + NTP ICE concordance
    toxcast_csv = curated_dir / "toxcast_v43_selective_ac50.csv"
    print("[EXP-2] Running ToxCast/Tox21 invitrodb v4.3 extraction + burst filter...", flush=True)
    toxcast_res = run_toxcast_extraction(
        raw_dir=raw_dir,
        chemicals_cfg=chemicals_cfg,
        pathways_cfg=pathways_cfg,
        out_csv=toxcast_csv,
    )
    bf = toxcast_res["burst_filter_impact"]
    sqa = toxcast_res["selectivity_quality_audit"]
    cyto_a = sqa["cytotoxicity_default_1000_um_audit"]
    sp_a = sqa["species_audit"]
    print(
        f"  OK ToxCast: {bf['unique_chem_assay_pairs_tested']} pairs tested | "
        f"{bf['active_raw_hitc90']} raw active (hitc>=0.90) -> "
        f"{bf['selective_z3_primary']} selective (Z>=3 & AC50<LB), "
        f"{bf['burst_artifacts_removed']} ({bf['pct_raw_hits_removed_by_burst_filter']}%) burst removed | "
        f"human={sp_a['n_selective_human']}/{bf['selective_z3_primary']}, "
        f"nhit<3={cyto_a['cytotox_nhit_lt_3']['n_selective_hits']}, "
        f"lb==1000={cyto_a['cytotox_lower_bound_eq_1000_um']['n_selective_hits']}",
        flush=True,
    )

    # 2) CTD Homo sapiens (9606) + 10,000 degree-preserving bipartite permutations
    ctd_csv = curated_dir / "ctd_human_target_interactions.csv"
    print("[EXP-2] Streaming CTD human (9606) + running degree-preserving permutations...", flush=True)
    ctd_res = run_ctd_convergence(
        raw_dir=raw_dir,
        chemicals_cfg=chemicals_cfg,
        pathways_cfg=pathways_cfg,
        out_csv=ctd_csv,
        seed=SEED,
        n_permutations=args.n_permutations,
        burn_in_sweeps=args.burn_in_sweeps,
        thin_sweeps=args.thin_sweeps,
    )
    uc = ctd_res["universe_counts"]
    pb = ctd_res["publication_bias_contrast"]
    pdg = ctd_res["permutation_diagnostics"]
    print(
        f"  OK CTD: {uc['panel_chemicals_matched']}/{uc['panel_chemicals_total']} panel chems | "
        f"{uc['unique_chemicals_in_bipartite_graph']:,} chems x {uc['unique_human_genes_in_bipartite_graph']:,} genes "
        f"({uc['unique_binary_chemical_gene_edges']:,} edges) | "
        f"burn_in_trades={pdg['accepted_burn_in_trades']:,}, ESS={pdg['ess']} "
        f"(r1={pdg['lag1_autocorr']}, r10={pdg['lag10_autocorr']}) | "
        f"FDR<0.05 (80 tests): naive_hypergeom={pb['sig_naive_hypergeom_fdr05']} vs "
        f"deg_preserving_perm={pb['sig_degree_preserving_perm_fdr05']}",
        flush=True,
    )

    # 3) NCBI GEO human transcriptomics triangulation
    print("[EXP-2] Running NCBI GEO TempO-Seq triangulation (GSE284321, GSE274318, GSE144775)...", flush=True)
    geo_res = run_geo_triangulation(
        raw_dir=raw_dir,
        chemicals_cfg=chemicals_cfg,
        pathways_cfg=pathways_cfg,
    )
    ge = geo_res["gse144775_3d_liver_spheroids_empirical"]
    print(
        f"  OK GEO: GSE144775 contrasts={ge['total_contrasts_tested']} | "
        f"Welch FDR<0.05={ge['n_sig_welch_top_fdr05']} | Spearman FDR<0.05={ge['n_sig_spearman_dose_fdr05']}",
        flush=True,
    )

    # Reference audit summary linkage if present
    ref_audit_path = curated_dir / "references_audit.json"
    ref_summary = None
    if ref_audit_path.is_file():
        ref_summary = json.loads(ref_audit_path.read_text(encoding="utf-8")).get("summary")

    exp2_completed_utc = utc_now_iso()
    payload: dict[str, Any] = {
        "schema_version": "1.0",
        "stage": "EXP-2",
        "title": "In Vitro Bioactivity (ToxCast/Tox21 invitrodb v4.3), CTD Human Toxicogenomics, and GEO Transcriptomic Triangulation",
        "seed": SEED,
        "exp2_started_utc": exp2_started_utc,
        "exp2_raw_manifest_utc": manifest["exp2_raw_manifest_utc"],
        "exp2_completed_utc": exp2_completed_utc,
        "provenance": {
            "raw_manifest_path": "data/curated/manifest_raw_exp2_sha256.json",
            "raw_manifest_sha256": sha256_file(manifest_path),
            "raw_catalog_merkle_sha256": manifest["catalog_merkle_sha256"],
            "raw_file_count": manifest["file_count"],
            "raw_total_bytes": manifest["total_bytes"],
            "toxcast_selective_csv_path": "data/curated/toxcast_v43_selective_ac50.csv",
            "toxcast_selective_csv_sha256": sha256_file(toxcast_csv),
            "ctd_interactions_csv_path": "data/curated/ctd_human_target_interactions.csv",
            "ctd_interactions_csv_sha256": sha256_file(ctd_csv),
            "chemicals_panel_yaml_sha256": sha256_file(repo_root / "config" / "chemicals_panel.yaml"),
            "pathways_targets_yaml_sha256": sha256_file(repo_root / "config" / "pathways_targets.yaml"),
        },
        "toxcast_v43": toxcast_res,
        "ctd_human_9606": ctd_res,
        "geo_transcriptomics": geo_res,
        "h3k18la_epistemic_boundary": pathways_cfg["h3k18la_epistemic_boundary"],
        "references_audit_summary": ref_summary,
    }

    out_json = results_dir / "exp2_toxcast_ctd_convergence.json"
    digest = write_json_strict(out_json, payload)
    print(f"[EXP-2] DONE! Wrote results/exp2_toxcast_ctd_convergence.json (sha256={digest[:16]}...)", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
