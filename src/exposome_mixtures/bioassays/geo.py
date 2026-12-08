"""Public human TempO-Seq transcriptomics triangulation (NCBI GEO).

Summarizes series metadata and chemical coverage for:
- GSE284321 (HepaRG human hepatocyte-like cells, PMID 40366647)
- GSE274318 (U-2 OS human osteosarcoma cells, PMID 39159848)
- GSE144775 (Primary human 3D liver spheroids exposed to PFAS, PMID 33772556),
  including empirical CPM-normalized log2 fold-changes (vs DMSO vehicle) and
  Welch t-test BH-FDR across Days 1, 4, 10, and 14 for all preregistered genes
  present on the TempO-Seq panel.
"""

from __future__ import annotations

import gzip
import re
import warnings
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import openpyxl
from scipy import stats

from exposome_mixtures.bioassays.ctd import benjamini_hochberg
from exposome_mixtures.bioassays.ingest import parse_geo_soft_series_text


def _norm_chem(s: str) -> str:
    return re.sub(r"[^a-z0-9]", "", s.strip().lower())


def _match_panel_in_geo_xlsx(
    xlsx_path: Path,
    sheet_name: str,
    header_row_idx: int,
    panel: list[dict[str, Any]],
) -> dict[str, Any]:
    if not xlsx_path.is_file():
        return {"available": False, "n_samples": 0, "matched_panel_chemicals": []}

    lookup: dict[str, str] = {}
    for c in panel:
        sn = c["short_name"]
        lookup[_norm_chem(c["name"])] = sn
        lookup[_norm_chem(c["short_name"])] = sn
        lookup[_norm_chem(c["casrn"])] = sn
        lookup[_norm_chem(c["dtxsid"])] = sn
        for syn in c.get("synonyms") or []:
            lookup[_norm_chem(str(syn))] = sn
        for ac in c.get("alt_casrns") or []:
            lookup[_norm_chem(str(ac))] = sn

    # Avoid ultra-short ambiguous acronyms (<= 2 chars) if any
    lookup = {k: v for k, v in lookup.items() if len(k) >= 3}

    matched: dict[str, int] = defaultdict(int)
    unique_treatments: set[str] = set()
    n_samples = 0

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        wb = openpyxl.load_workbook(xlsx_path, read_only=True, data_only=True)
        try:
            ws = wb[sheet_name]
            ws.reset_dimensions()
            target_cols: list[int] = []
            for ri, row in enumerate(ws.iter_rows(values_only=True)):
                if ri < header_row_idx:
                    continue
                if ri == header_row_idx:
                    hdr = [str(x or "").strip().lower() for x in row]
                    target_cols = [
                        i
                        for i, h in enumerate(hdr)
                        if any(k in h for k in ("chemical name", "treatment", "cas", "dtxsid", "compound"))
                    ]
                    if not target_cols:
                        target_cols = list(range(min(len(hdr), 16)))
                    continue
                if not row or all(x is None for x in row[:4]):
                    continue
                n_samples += 1
                row_hit: set[str] = set()
                for ci in target_cols:
                    if ci >= len(row) or row[ci] is None:
                        continue
                    val = str(row[ci]).strip()
                    if not val:
                        continue
                    if len(val) < 100:
                        unique_treatments.add(val)
                    nv = _norm_chem(val)
                    if nv in lookup:
                        row_hit.add(lookup[nv])
                for sn in row_hit:
                    matched[sn] += 1
        finally:
            wb.close()

    return {
        "available": True,
        "n_metadata_rows": n_samples,
        "n_unique_treatment_labels": len(unique_treatments),
        "n_panel_chemicals_matched": len(matched),
        "matched_panel_chemicals": sorted(matched),
        "sample_counts_by_panel_chemical": dict(sorted(matched.items())),
    }


def _analyze_gse144775_day(
    gz_path: Path,
    day_label: str,
    prereg_genes: list[str],
    module_by_gene: dict[str, str],
) -> dict[str, Any]:
    """Compute log2(CPM+1) differential expression for PFOA and PFOS vs DMSO in GSE144775."""
    target_set = set(prereg_genes)
    with gzip.open(gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        sample_names = header[1:]
        n_samp = len(sample_names)
        lib_sizes = np.zeros(n_samp, dtype=np.float64)
        probe_counts: dict[str, list[np.ndarray]] = defaultdict(list)
        n_probes_total = 0

        for line in fh:
            if not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            probe = parts[0].strip()
            vals = np.array([float(x) for x in parts[1 : n_samp + 1]], dtype=np.float64)
            lib_sizes += vals
            n_probes_total += 1
            sym = probe.split("_", 1)[0].upper()
            if sym in target_set:
                probe_counts[sym].append(vals)

    # Identify DMSO controls and PFOA/PFOS high & all-dose groups
    dmso_idx = [i for i, s in enumerate(sample_names) if s.startswith("DMSO_")]
    chem_doses: dict[str, dict[float, list[int]]] = defaultdict(lambda: defaultdict(list))
    for i, s in enumerate(sample_names):
        parts = s.split("_")
        if len(parts) >= 3 and parts[0] in {"PFOA", "PFOS", "PFBS", "PFDS"}:
            try:
                conc = float(parts[1])
            except ValueError:
                continue
            chem_doses[parts[0]][conc].append(i)

    # Sum probe counts per gene symbol, convert to log2(CPM + 1)
    safe_lib = np.where(lib_sizes > 0, lib_sizes, 1.0)
    gene_expr: dict[str, np.ndarray] = {}
    for sym, arrs in probe_counts.items():
        summed = np.sum(arrs, axis=0)
        cpm = summed * (1.0e6 / safe_lib)
        gene_expr[sym] = np.log2(cpm + 1.0)

    # Evaluate max-concentration contrast vs DMSO (and monotonic Spearman trend across doses)
    # for panel PFAS tested in GSE144775 (PFOA and PFOS)
    contrasts: list[dict[str, Any]] = []
    for chem in ("PFOA", "PFOS"):
        if chem not in chem_doses:
            continue
        doses_sorted = sorted(chem_doses[chem])
        top_conc = doses_sorted[-1]
        top_idx = chem_doses[chem][top_conc]

        # Build dose vector for Spearman trend including DMSO (conc=0.0)
        trend_idx = list(dmso_idx)
        trend_conc = [0.0] * len(dmso_idx)
        for dc in doses_sorted:
            idxs = chem_doses[chem][dc]
            trend_idx.extend(idxs)
            trend_conc.extend([dc] * len(idxs))
        conc_arr = np.asarray(trend_conc, dtype=np.float64)

        for sym in sorted(gene_expr):
            y = gene_expr[sym]
            y_ctrl = y[dmso_idx]
            y_top = y[top_idx]
            lfc_top = float(np.mean(y_top) - np.mean(y_ctrl))
            if len(y_top) >= 2 and len(y_ctrl) >= 2 and (np.std(y_top) > 0 or np.std(y_ctrl) > 0):
                t_res = stats.ttest_ind(y_top, y_ctrl, equal_var=False)
                p_val = float(t_res.pvalue) if np.isfinite(t_res.pvalue) else 1.0
            else:
                p_val = 1.0
            # Spearman dose-response trend
            y_tr = y[trend_idx]
            if np.std(y_tr) > 1e-12:
                sr = stats.spearmanr(conc_arr, y_tr)
                rho = float(sr.statistic) if np.isfinite(sr.statistic) else 0.0
                p_rho = float(sr.pvalue) if np.isfinite(sr.pvalue) else 1.0
            else:
                rho, p_rho = 0.0, 1.0

            # Lowest dose showing |log2FC| >= 0.5 and Welch p < 0.05 (exploratory LOEC proxy)
            loec_um = None
            for dc in doses_sorted:
                yd = y[chem_doses[chem][dc]]
                if len(yd) >= 2 and abs(float(np.mean(yd) - np.mean(y_ctrl))) >= 0.5:
                    tr_d = stats.ttest_ind(yd, y_ctrl, equal_var=False)
                    if np.isfinite(tr_d.pvalue) and float(tr_d.pvalue) < 0.05:
                        loec_um = dc
                        break

            contrasts.append(
                {
                    "day": day_label,
                    "chemical": chem,
                    "top_concentration_um": top_conc,
                    "n_dmso": len(dmso_idx),
                    "n_top_conc": len(top_idx),
                    "gene_symbol": sym,
                    "pathway_module": module_by_gene[sym],
                    "mean_log2_cpm_dmso": round(float(np.mean(y_ctrl)), 4),
                    "mean_log2_cpm_top": round(float(np.mean(y_top)), 4),
                    "log2_fc_top_vs_dmso": round(lfc_top, 4),
                    "p_welch_top": p_val,
                    "spearman_dose_rho": round(rho, 4),
                    "p_spearman_dose": p_rho,
                    "exploratory_loec_um": loec_um,
                }
            )

    return {
        "day": day_label,
        "n_samples": n_samp,
        "n_dmso_controls": len(dmso_idx),
        "n_probes_total": n_probes_total,
        "chemicals_present": sorted(chem_doses),
        "pfoa_doses_um": sorted(chem_doses.get("PFOA", {})),
        "pfos_doses_um": sorted(chem_doses.get("PFOS", {})),
        "prereg_genes_present": sorted(gene_expr),
        "prereg_genes_absent_from_panel": sorted(target_set - set(gene_expr)),
        "contrasts": contrasts,
    }


def run_geo_triangulation(
    *,
    raw_dir: Path,
    chemicals_cfg: dict[str, Any],
    pathways_cfg: dict[str, Any],
) -> dict[str, Any]:
    """Run public human TempO-Seq GEO triangulation across GSE284321, GSE274318, and GSE144775."""
    panel = chemicals_cfg["chemicals"]
    ctd_cfg = pathways_cfg["ctd_analysis"]
    module_by_gene: dict[str, str] = {}
    prereg_genes: list[str] = []
    for mod, glist in ctd_cfg["preregistered_genes"].items():
        for g in glist:
            gu = g.upper()
            module_by_gene[gu] = mod
            prereg_genes.append(gu)

    series_out: dict[str, Any] = {}
    for g in pathways_cfg["geo_transcriptomics"]:
        acc = g["accession"]
        soft_path = raw_dir / f"{acc}_series_metadata.txt"
        parsed = (
            parse_geo_soft_series_text(soft_path.read_text(encoding="utf-8", errors="replace"))
            if soft_path.is_file()
            else {"available": False}
        )
        # Keep JSON compact (truncate long design prose cleanly)
        entry: dict[str, Any] = {
            "accession": acc,
            "cell_model": g["cell_model"],
            "pmid": g["pmid"],
            "pubmed_url": f"https://pubmed.ncbi.nlm.nih.gov/{g['pmid']}/",
            "title": parsed.get("title", ""),
            "status": parsed.get("status", ""),
            "submission_date": parsed.get("submission_date", ""),
            "last_update_date": parsed.get("last_update_date", ""),
            "sample_count": parsed.get("sample_count", 0),
            "platforms": parsed.get("platforms", []),
            "taxids": parsed.get("taxids", []),
            "n_supplementary_files": len(parsed.get("supplementary_files", [])),
        }
        if acc == "GSE284321":
            cov = _match_panel_in_geo_xlsx(
                raw_dir / "GSE284321_metadata.xlsx", "Metadata", 67, panel
            )
            entry["metadata_chemical_coverage"] = cov
            if entry["sample_count"] == 0 and cov.get("n_metadata_rows"):
                entry["sample_count"] = int(cov["n_metadata_rows"])
                entry["sample_count_source"] = "GSE284321_metadata.xlsx"
        elif acc == "GSE274318":
            cov = _match_panel_in_geo_xlsx(
                raw_dir / "GSE274318_metadata.xlsx", "Sheet1", 9, panel
            )
            entry["metadata_chemical_coverage"] = cov
            if entry["sample_count"] == 0 and cov.get("n_metadata_rows"):
                entry["sample_count"] = int(cov["n_metadata_rows"])
                entry["sample_count_source"] = "GSE274318_metadata.xlsx"
        series_out[acc] = entry

    # Empirical TempO-Seq matrix analysis for GSE144775 across Days 1, 4, 10, 14
    day_summaries: dict[str, Any] = {}
    all_contrasts: list[dict[str, Any]] = []
    for day_code in ("D1", "D4", "D10", "D14"):
        gz = raw_dir / f"GSE144775_DataFiltered{day_code}.txt.gz"
        if gz.is_file():
            ds = _analyze_gse144775_day(gz, day_code, prereg_genes, module_by_gene)
            all_contrasts.extend(ds.pop("contrasts"))
            day_summaries[day_code] = ds

    if all_contrasts:
        q_w = benjamini_hochberg([c["p_welch_top"] for c in all_contrasts])
        q_s = benjamini_hochberg([c["p_spearman_dose"] for c in all_contrasts])
        for c, qw, qs in zip(all_contrasts, q_w, q_s):
            c["q_bh_welch_top"] = qw
            c["q_bh_spearman_dose"] = qs
            c["sig_welch_fdr05"] = bool(qw < 0.05)
            c["sig_spearman_fdr05"] = bool(qs < 0.05)

    sig_hits = [c for c in all_contrasts if c.get("sig_welch_fdr05") or c.get("sig_spearman_fdr05")]
    return {
        "series": series_out,
        "gse144775_3d_liver_spheroids_empirical": {
            "days_analyzed": sorted(day_summaries),
            "day_summaries": day_summaries,
            "total_contrasts_tested": len(all_contrasts),
            "n_sig_welch_top_fdr05": sum(1 for c in all_contrasts if c.get("sig_welch_fdr05")),
            "n_sig_spearman_dose_fdr05": sum(1 for c in all_contrasts if c.get("sig_spearman_fdr05")),
            "significant_contrasts": sig_hits,
            "all_contrasts": all_contrasts,
            "note": (
                "PFKFB3, HK2, SLC16A1, HDAC1, HDAC3, and THRA are absent from the filtered "
                "BioSpyder S1500+ probe list in GSE144775; 10 of 16 preregistered genes "
                "(including LDHA, EP300, AHR, ARNT, HIF1A, ESR1, ESR2, AR, PPARG, THRB) are quantified directly."
            ),
        },
    }
