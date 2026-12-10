"""US EPA ToxCast/Tox21 invitrodb v4.3 extraction, cytotoxicity-burst filtering, and NTP ICE concordance.

Implements the Judson et al. (2016) selectivity Z-score filter (DOI: 10.1093/toxsci/kfw092):
    Z_{c,a} = (cytotox_median_log_c - log10(AC50_{c,a})) / global_mad
Primary selective bioactivity requires:
    hitc >= 0.90 AND Z_{c,a} >= 3.0 AND AC50_{c,a} < cytotox_lower_bound_um.
Both raw active and burst-filtered records are exported so EXP-3 can run Ablation #3.
"""

from __future__ import annotations

import csv
import io
import json
import math
import re
import warnings
import zipfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import openpyxl
from scipy import stats

DTXSID_URL_RE = re.compile(r"(DTXSID\d+)")


def _safe_float(val: Any) -> float | None:
    if val is None:
        return None
    s = str(val).strip()
    if not s or s.upper() in {"NA", "N/A", "#N/A", "NULL", "NONE", "NAN", "INF", "-INF"}:
        return None
    try:
        x = float(s)
    except ValueError:
        return None
    return x if math.isfinite(x) else None


def _read_xlsx_dicts(path_or_buf: Path | io.BytesIO, sheet: int | str = 0) -> list[dict[str, Any]]:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        wb = openpyxl.load_workbook(path_or_buf, read_only=True, data_only=True)
        try:
            ws = wb[wb.sheetnames[sheet] if isinstance(sheet, int) else sheet]
            ws.reset_dimensions()
            it = ws.iter_rows(values_only=True)
            header = [str(c).strip() if c is not None else f"col_{i}" for i, c in enumerate(next(it))]
            return [dict(zip(header, row)) for row in it]
        finally:
            wb.close()


def compute_cytotoxicity_z_score(
    ac50_um: float,
    cytotox_median_log: float,
    global_mad: float,
) -> float:
    """Compute Judson et al. (2016) cytotoxicity-burst selectivity Z-score.

    Parameters
    ----------
    ac50_um:
        Assay AC50 in micromolar (must be strictly positive and finite).
    cytotox_median_log:
        Chemical-specific log10(uM) median cytotoxicity concentration from ``invitrodb``.
    global_mad:
        Global median absolute deviation across burst assays in log10(uM).
    """
    if not (math.isfinite(ac50_um) and ac50_um > 0.0):
        raise ValueError(f"ac50_um must be positive finite, got {ac50_um!r}")
    if not math.isfinite(cytotox_median_log):
        raise ValueError(f"cytotox_median_log must be finite, got {cytotox_median_log!r}")
    if not (math.isfinite(global_mad) and global_mad > 0.0):
        raise ValueError(f"global_mad must be positive finite, got {global_mad!r}")
    return float((cytotox_median_log - math.log10(ac50_um)) / global_mad)


def _is_artifact_endpoint(aenm: str, ann_row: dict[str, Any]) -> bool:
    low = aenm.lower()
    if str(ann_row.get("cell_viability_assay") or "").strip() == "1":
        return True
    if str(ann_row.get("burst_assay") or "").strip() == "1":
        return True
    if any(low.endswith(suf) for suf in ("_viability", "_ch1", "_ch2", "_autofluor")):
        return True
    fn_type = str(ann_row.get("assay_function_type") or "").lower()
    if "background" in fn_type or "viability" in fn_type:
        return True
    return False


def _load_ntp_ice_lookup(
    ice_path: Path,
    panel_dtxsids: set[str],
) -> tuple[dict[tuple[str, str], dict[str, Any]], dict[str, Any]]:
    """Aggregate NIEHS/NTP ICE invitroDBv4.2 cHTS records by (dtxsid, assay_name)."""
    if not ice_path.is_file():
        return {}, {"available": False, "records_total": 0}

    payload = json.loads(ice_path.read_text(encoding="utf-8"))
    endpoints = payload.get("endPoints", []) if isinstance(payload, dict) else []
    grouped: dict[tuple[str, str], dict[str, list[Any]]] = defaultdict(lambda: defaultdict(list))
    cht_count = 0
    for rec in endpoints:
        dtx = str(rec.get("dtxsid") or "").strip()
        if dtx not in panel_dtxsids:
            continue
        ref = str(rec.get("reference") or "")
        if "invitrodb" not in ref.lower():
            continue
        cht_count += 1
        assay = str(rec.get("assay") or "").strip()
        ep = str(rec.get("endpoint") or "").strip()
        val = rec.get("value")
        grouped[(dtx, assay)][ep].append(val)

    lookup: dict[tuple[str, str], dict[str, Any]] = {}
    for key, ep_map in grouped.items():
        calls = [str(v).strip() for v in ep_map.get("Call", []) if v is not None and str(v).strip()]
        call_val = "Active" if any(c.lower() == "active" for c in calls) else (calls[0] if calls else "")
        ac50s = [x for x in (_safe_float(v) for v in ep_map.get("AC50", [])) if x is not None and x > 0]
        accs = [x for x in (_safe_float(v) for v in ep_map.get("ACC", [])) if x is not None and x > 0]
        bmds = [x for x in (_safe_float(v) for v in ep_map.get("BMD", [])) if x is not None and x > 0]
        tops = [x for x in (_safe_float(v) for v in ep_map.get("Top of curve", [])) if x is not None]
        flags_raw = [str(v).strip() for v in ep_map.get("Flag information", []) if v is not None and str(v).strip()]
        flag_items: list[str] = []
        for fs in flags_raw:
            for part in re.split(r"[;|]", fs):
                pt = part.strip()
                if pt and pt.lower() not in {"none", "na", "no flag"}:
                    flag_items.append(pt)
        unique_flags = sorted(set(flag_items))
        lookup[key] = {
            "ice_call": call_val,
            "ice_ac50_um": float(np.median(ac50s)) if ac50s else None,
            "ice_acc_um": float(np.median(accs)) if accs else None,
            "ice_bmd_um": float(np.median(bmds)) if bmds else None,
            "ice_top_of_curve": float(np.median(tops)) if tops else None,
            "ice_flag_count": len(unique_flags),
            "ice_flags": "; ".join(unique_flags[:6]),
        }

    meta = {
        "available": True,
        "records_total": len(endpoints),
        "invitrodb_v42_records": cht_count,
        "unique_chemical_assay_pairs": len(lookup),
    }
    return lookup, meta


def _cohens_kappa(tp: int, fp: int, fn: int, tn: int) -> float | None:
    n = tp + fp + fn + tn
    if n == 0:
        return None
    po = (tp + tn) / n
    pe = ((tp + fp) * (tp + fn) + (fn + tn) * (fp + tn)) / (n * n)
    if abs(1.0 - pe) < 1e-12:
        return 1.0 if abs(po - 1.0) < 1e-12 else 0.0
    return float((po - pe) / (1.0 - pe))


def run_toxcast_extraction(
    *,
    raw_dir: Path,
    chemicals_cfg: dict[str, Any],
    pathways_cfg: dict[str, Any],
    out_csv: Path,
) -> dict[str, Any]:
    """Extract invitrodb v4.3 receptor bioactivity for the 34-chemical panel with burst filtering."""
    panel = chemicals_cfg["chemicals"]
    chem_by_dtx = {c["dtxsid"]: c for c in panel}
    panel_dtxsids = set(chem_by_dtx)

    filt_cfg = pathways_cfg["cytotoxicity_burst_filter"]
    hitc_primary = float(filt_cfg["primary_hitc_threshold"])
    hitc_sens = float(filt_cfg["sensitivity_hitc_threshold"])
    z_thresh = float(filt_cfg["z_score_threshold"])
    max_mc6 = int(filt_cfg.get("max_critical_mc6_flags", 2))

    # 1) Load cytotoxicity table
    cyto_rows = _read_xlsx_dicts(raw_dir / "cytotox_invitrodb_v4_3_AUG2025.xlsx")
    cyto_by_dtx: dict[str, dict[str, Any]] = {}
    global_mads: list[float] = []
    for r in cyto_rows:
        gm = _safe_float(r.get("global_mad"))
        if gm is not None and gm > 0:
            global_mads.append(gm)
        dtx = str(r.get("dsstox_substance_id") or "").strip()
        if dtx in panel_dtxsids:
            cyto_by_dtx[dtx] = {
                "cytotox_median_raw": _safe_float(r.get("cytotox_median_raw")),
                "cytotox_median_log": _safe_float(r.get("cytotox_median_log")),
                "cytotox_median_um": _safe_float(r.get("cytotox_median_um")),
                "cytotox_lower_bound_um": _safe_float(r.get("cytotox_lower_bound_um")),
                "cytotox_lower_bound_log": _safe_float(r.get("cytotox_lower_bound_log")),
                "global_mad": gm,
                "ntested": int(_safe_float(r.get("ntested")) or 0),
                "nhit": int(_safe_float(r.get("nhit")) or 0),
            }
    global_mad_v43 = float(np.median(global_mads))

    # 2) Load analytical QC (by spid and substance-level fallback)
    qc_rows = _read_xlsx_dicts(raw_dir / "analytical_qc_invitrodb_v4_3_AUG2025.xlsx")
    qc_by_spid: dict[str, str] = {}
    qc_by_dtx: dict[str, list[str]] = defaultdict(list)
    for r in qc_rows:
        dtx = str(r.get("dsstox_substance_id") or "").strip()
        if dtx not in panel_dtxsids:
            continue
        call = str(r.get("pass_or_caution") or "").strip()
        if not call or call == "#N/A":
            continue
        spid = str(r.get("spid") or "").strip()
        if spid and spid != "#N/A":
            qc_by_spid[spid] = call
        else:
            qc_by_dtx[dtx].append(call)

    # 3) Load assay annotations & target mappings and select aeids across the 9 receptor axes
    ann_rows = _read_xlsx_dicts(
        raw_dir / "assay_annotations_invitrodb_v4_3_AUG2025.xlsx",
        sheet="annotations_combined",
    )
    ann_by_aeid = {int(r["aeid"]): r for r in ann_rows if r.get("aeid") is not None}

    tmap_rows = _read_xlsx_dicts(raw_dir / "assay_target_mappings_invitrodb_v4_3_AUG2025.xlsx")
    gene_to_axis: dict[str, str] = {}
    canon_to_axis: dict[str, str] = {}
    axis_meta: dict[str, dict[str, Any]] = {}
    for ax in pathways_cfg["receptor_axes"]:
        aid = ax["axis_id"]
        axis_meta[aid] = ax
        for g in ax["genes"]:
            gene_to_axis[g.upper()] = aid
        for ca in ax["canonical_assays"]:
            canon_to_axis[ca.lower()] = aid

    selected_aeids: dict[int, dict[str, Any]] = {}
    # (a) Target-gene mapping
    for r in tmap_rows:
        if r.get("aeid") is None:
            continue
        aeid = int(r["aeid"])
        sym = str(r.get("official_symbol") or "").upper().strip()
        if sym not in gene_to_axis:
            continue
        ann = ann_by_aeid.get(aeid)
        if ann is None:
            continue
        aenm = str(ann.get("assay_component_endpoint_name") or "").strip()
        if _is_artifact_endpoint(aenm, ann):
            continue
        axis_id = gene_to_axis[sym]
        is_canon = any(aenm.lower().startswith(c) for c in canon_to_axis if canon_to_axis[c] == axis_id)
        entry = selected_aeids.setdefault(
            aeid,
            {
                "aeid": aeid,
                "aenm": aenm,
                "axes": set(),
                "genes": set(),
                "is_canonical": False,
                "assay_source": str(ann.get("assay_source_name") or "").strip(),
                "organism": str(ann.get("organism") or "").strip(),
                "signal_direction": str(ann.get("signal_direction") or "").strip(),
                "assay_function_type": str(ann.get("assay_function_type") or "").strip(),
                "cell_short_name": str(ann.get("cell_short_name") or "").strip(),
            },
        )
        entry["axes"].add(axis_id)
        entry["genes"].add(sym)
        entry["is_canonical"] = entry["is_canonical"] or is_canon

    # (b) Ensure any canonical assay prefix not in tmap is also captured
    for aeid, ann in ann_by_aeid.items():
        aenm = str(ann.get("assay_component_endpoint_name") or "").strip()
        if _is_artifact_endpoint(aenm, ann):
            continue
        alow = aenm.lower()
        for cp, axis_id in canon_to_axis.items():
            if alow == cp or (alow.startswith(cp + "_") and "viability" not in alow):
                entry = selected_aeids.setdefault(
                    aeid,
                    {
                        "aeid": aeid,
                        "aenm": aenm,
                        "axes": set(),
                        "genes": set(axis_meta[axis_id]["genes"]),
                        "is_canonical": True,
                        "assay_source": str(ann.get("assay_source_name") or "").strip(),
                        "organism": str(ann.get("organism") or "").strip(),
                        "signal_direction": str(ann.get("signal_direction") or "").strip(),
                        "assay_function_type": str(ann.get("assay_function_type") or "").strip(),
                        "cell_short_name": str(ann.get("cell_short_name") or "").strip(),
                    },
                )
                entry["axes"].add(axis_id)
                entry["is_canonical"] = True

    # 4) Load NTP ICE v4.2 concordance lookup
    ice_lookup, ice_meta = _load_ntp_ice_lookup(
        raw_dir / "ntp_ice_cHTS_34_chemicals.json",
        panel_dtxsids,
    )

    # 5) Stream ONLY selected aeid xlsx files from pubchem_invitrodb_v4_3_19AUG2026.zip
    zip_path = raw_dir / "pubchem_invitrodb_v4_3_19AUG2026.zip"
    csv_rows: list[dict[str, Any]] = []
    aeids_scanned = 0
    aeids_missing_in_zip: list[int] = []
    raw_sample_rows_matched = 0

    with zipfile.ZipFile(zip_path) as zf:
        zip_by_aeid: dict[int, str] = {}
        for name in zf.namelist():
            m = re.search(r"aeid(\d+)_", name)
            if m and name.endswith(".xlsx"):
                zip_by_aeid[int(m.group(1))] = name

        for aeid in sorted(selected_aeids):
            meta = selected_aeids[aeid]
            zname = zip_by_aeid.get(aeid)
            if zname is None:
                aeids_missing_in_zip.append(aeid)
                continue
            aeids_scanned += 1
            data_bytes = zf.read(zname)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", UserWarning)
                wb = openpyxl.load_workbook(io.BytesIO(data_bytes), read_only=True, data_only=True)
                try:
                    ws = wb["Results"]
                    ws.reset_dimensions()
                    it = ws.iter_rows(values_only=True)
                    hdr = [str(x).strip().upper() if x is not None else "" for x in next(it)]
                    idx_spid = hdr.index("PUBCHEM_EXT_DATASOURCE_REGID")
                    idx_outcome = hdr.index("PUBCHEM_ACTIVITY_OUTCOME")
                    idx_url = hdr.index("PUBCHEM_ACTIVITY_URL")
                    idx_ac50 = hdr.index("AC50") if "AC50" in hdr else -1
                    idx_hitc = hdr.index("HITC") if "HITC" in hdr else -1
                    idx_bmd = hdr.index("BMD") if "BMD" in hdr else -1

                    samples_by_dtx: dict[str, list[dict[str, Any]]] = defaultdict(list)
                    for row in it:
                        if not row or len(row) <= idx_url:
                            continue
                        url_val = row[idx_url]
                        if not url_val:
                            continue
                        m_dtx = DTXSID_URL_RE.search(str(url_val))
                        if not m_dtx:
                            continue
                        dtx = m_dtx.group(1)
                        if dtx not in panel_dtxsids:
                            continue
                        raw_sample_rows_matched += 1
                        spid = str(row[idx_spid] or "").strip()
                        outcome = str(row[idx_outcome] or "").strip()
                        ac50 = _safe_float(row[idx_ac50]) if idx_ac50 >= 0 and len(row) > idx_ac50 else None
                        hitc = _safe_float(row[idx_hitc]) if idx_hitc >= 0 and len(row) > idx_hitc else None
                        bmd = _safe_float(row[idx_bmd]) if idx_bmd >= 0 and len(row) > idx_bmd else None
                        samples_by_dtx[dtx].append(
                            {
                                "spid": spid,
                                "outcome": outcome,
                                "ac50": ac50,
                                "hitc": hitc,
                                "bmd": bmd,
                                "qc": qc_by_spid.get(spid, ""),
                            }
                        )
                finally:
                    wb.close()

            aenm = meta["aenm"]
            axes_sorted = sorted(meta["axes"])
            genes_sorted = sorted(meta["genes"])

            for dtx in sorted(samples_by_dtx):
                samps = samples_by_dtx[dtx]
                chem = chem_by_dtx[dtx]
                hitcs = [s["hitc"] for s in samps if s["hitc"] is not None]
                max_hitc = float(max(hitcs)) if hitcs else None
                med_hitc = float(np.median(hitcs)) if hitcs else None

                act90 = [
                    s for s in samps
                    if s["hitc"] is not None and s["hitc"] >= hitc_primary and s["ac50"] is not None and s["ac50"] > 0
                ]
                act50 = [
                    s for s in samps
                    if s["hitc"] is not None and s["hitc"] >= hitc_sens and s["ac50"] is not None and s["ac50"] > 0
                ]
                is_active_raw = len(act90) > 0
                is_active_hitc50 = len(act50) > 0

                if act90:
                    ac50_vals = [s["ac50"] for s in act90]
                    bmd_vals = [s["bmd"] for s in act90 if s["bmd"] is not None and s["bmd"] > 0]
                elif act50:
                    ac50_vals = [s["ac50"] for s in act50]
                    bmd_vals = [s["bmd"] for s in act50 if s["bmd"] is not None and s["bmd"] > 0]
                else:
                    ac50_vals = []
                    bmd_vals = []

                ac50_med = float(np.median(ac50_vals)) if ac50_vals else None
                ac50_min = float(min(ac50_vals)) if ac50_vals else None
                log10_ac50 = float(math.log10(ac50_med)) if ac50_med is not None else None
                bmd_med = float(np.median(bmd_vals)) if bmd_vals else None

                cyto = cyto_by_dtx.get(dtx)
                if cyto is not None and cyto["cytotox_median_log"] is not None:
                    cyto_med_log = cyto["cytotox_median_log"]
                    cyto_med_um = cyto["cytotox_median_um"]
                    cyto_lb_um = cyto["cytotox_lower_bound_um"]
                    gmad = cyto["global_mad"] or global_mad_v43
                    cyto_nhit = cyto["nhit"]
                    cyto_ntested = cyto["ntested"]
                else:
                    cyto_med_log = None
                    cyto_med_um = None
                    cyto_lb_um = None
                    gmad = global_mad_v43
                    cyto_nhit = 0
                    cyto_ntested = 0

                z_score: float | None = None
                if ac50_med is not None and cyto_med_log is not None:
                    z_score = compute_cytotoxicity_z_score(ac50_med, cyto_med_log, gmad)

                below_lb = (
                    ac50_med is not None and cyto_lb_um is not None and ac50_med < cyto_lb_um
                )
                is_selective_z3 = bool(is_active_raw and z_score is not None and z_score >= z_thresh and below_lb)
                is_burst_artifact = bool(is_active_raw and not is_selective_z3)

                # Analytical QC call across sample replicates
                qc_calls = [s["qc"] for s in samps if s["qc"]] or qc_by_dtx.get(dtx, [])
                if not qc_calls:
                    qc_summary = "not_assessed"
                elif any("pass" in q.lower() for q in qc_calls):
                    qc_summary = "pass"
                else:
                    qc_summary = qc_calls[0]

                # NTP ICE invitroDBv4.2 record (fallback/concordance)
                ice = ice_lookup.get((dtx, aenm), {})
                ice_flag_count = int(ice.get("ice_flag_count", 0))
                is_selective_z3_qc = bool(is_selective_z3 and ice_flag_count <= max_mc6)

                is_human = meta["organism"].strip().lower() == "human"
                is_empirical_cyto = bool(
                    cyto_nhit >= 3 and cyto_lb_um is not None and cyto_lb_um < 1000.0
                )

                for axis_id in axes_sorted:
                    csv_rows.append(
                        {
                            "dtxsid": dtx,
                            "casrn": chem["casrn"],
                            "chemical_name": chem["name"],
                            "short_name": chem["short_name"],
                            "family": chem["family"],
                            "role": chem["role"],
                            "persistence": chem["persistence"],
                            "receptor_axis": axis_id,
                            "target_genes": ";".join(genes_sorted),
                            "aeid": aeid,
                            "aenm": aenm,
                            "is_canonical_assay": str(meta["is_canonical"]),
                            "assay_source": meta["assay_source"],
                            "organism": meta["organism"],
                            "is_human": str(is_human),
                            "cell_short_name": meta["cell_short_name"],
                            "signal_direction": meta["signal_direction"],
                            "n_samples_tested": len(samps),
                            "n_samples_active_hitc90": len(act90),
                            "n_samples_active_hitc50": len(act50),
                            "max_hitc": f"{max_hitc:.6f}" if max_hitc is not None else "",
                            "median_hitc": f"{med_hitc:.6f}" if med_hitc is not None else "",
                            "ac50_um": f"{ac50_med:.6g}" if ac50_med is not None else "",
                            "ac50_min_um": f"{ac50_min:.6g}" if ac50_min is not None else "",
                            "log10_ac50_um": f"{log10_ac50:.6f}" if log10_ac50 is not None else "",
                            "bmd_um": f"{bmd_med:.6g}" if bmd_med is not None else "",
                            "cytotox_median_log": f"{cyto_med_log:.6f}" if cyto_med_log is not None else "",
                            "cytotox_median_um": f"{cyto_med_um:.6g}" if cyto_med_um is not None else "",
                            "cytotox_lower_bound_um": f"{cyto_lb_um:.6g}" if cyto_lb_um is not None else "",
                            "global_mad": f"{gmad:.6f}",
                            "cytotox_nhit": cyto_nhit,
                            "cytotox_ntested": cyto_ntested,
                            "is_empirical_cytotox": str(is_empirical_cyto),
                            "z_score": f"{z_score:.4f}" if z_score is not None else "",
                            "below_cytotox_lower_bound": str(below_lb),
                            "is_active_raw": str(is_active_raw),
                            "is_active_hitc50": str(is_active_hitc50),
                            "is_selective_z3": str(is_selective_z3),
                            "is_selective_z3_qc": str(is_selective_z3_qc),
                            "is_burst_artifact": str(is_burst_artifact),
                            "analytical_qc": qc_summary,
                            "ice_v42_call": ice.get("ice_call", ""),
                            "ice_v42_ac50_um": f"{ice['ice_ac50_um']:.6g}" if ice.get("ice_ac50_um") is not None else "",
                            "ice_v42_acc_um": f"{ice['ice_acc_um']:.6g}" if ice.get("ice_acc_um") is not None else "",
                            "ice_v42_top_of_curve": f"{ice['ice_top_of_curve']:.4f}" if ice.get("ice_top_of_curve") is not None else "",
                            "ice_v42_flag_count": ice_flag_count if ice else "",
                            "ice_v42_flags": ice.get("ice_flags", ""),
                            "data_source": "invitrodb_v4.3_pubchem_export",
                        }
                    )

    # Sort deterministically
    csv_rows.sort(key=lambda r: (r["receptor_axis"], r["family"], r["dtxsid"], int(r["aeid"])))

    fieldnames = [
        "dtxsid", "casrn", "chemical_name", "short_name", "family", "role", "persistence",
        "receptor_axis", "target_genes", "aeid", "aenm", "is_canonical_assay",
        "assay_source", "organism", "is_human", "cell_short_name", "signal_direction",
        "n_samples_tested", "n_samples_active_hitc90", "n_samples_active_hitc50",
        "max_hitc", "median_hitc", "ac50_um", "ac50_min_um", "log10_ac50_um", "bmd_um",
        "cytotox_median_log", "cytotox_median_um", "cytotox_lower_bound_um", "global_mad",
        "cytotox_nhit", "cytotox_ntested", "is_empirical_cytotox", "z_score", "below_cytotox_lower_bound",
        "is_active_raw", "is_active_hitc50", "is_selective_z3", "is_selective_z3_qc",
        "is_burst_artifact", "analytical_qc",
        "ice_v42_call", "ice_v42_ac50_um", "ice_v42_acc_um", "ice_v42_top_of_curve",
        "ice_v42_flag_count", "ice_v42_flags", "data_source",
    ]
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with out_csv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(csv_rows)

    # Deduplicated (dtxsid, aeid) metrics so multi-axis assays are not double-counted
    uniq_pairs: dict[tuple[str, int], dict[str, Any]] = {}
    for r in csv_rows:
        uniq_pairs[(r["dtxsid"], int(r["aeid"]))] = r

    n_pairs = len(uniq_pairs)
    n_raw_active = sum(1 for r in uniq_pairs.values() if r["is_active_raw"] == "True")
    n_hitc50 = sum(1 for r in uniq_pairs.values() if r["is_active_hitc50"] == "True")
    n_sel_z3 = sum(1 for r in uniq_pairs.values() if r["is_selective_z3"] == "True")
    n_sel_z3_qc = sum(1 for r in uniq_pairs.values() if r["is_selective_z3_qc"] == "True")
    n_burst = sum(1 for r in uniq_pairs.values() if r["is_burst_artifact"] == "True")

    canon_pairs = [r for r in uniq_pairs.values() if r["is_canonical_assay"] == "True"]
    canon_raw = sum(1 for r in canon_pairs if r["is_active_raw"] == "True")
    canon_sel = sum(1 for r in canon_pairs if r["is_selective_z3"] == "True")

    # Concordance with NTP ICE invitroDBv4.2 on overlapping (dtxsid, aenm)
    tp = fp = fn = tn = 0
    log_v43: list[float] = []
    log_v42: list[float] = []
    for r in uniq_pairs.values():
        ic = r["ice_v42_call"].lower()
        if ic not in {"active", "inactive"}:
            continue
        a43 = r["is_active_raw"] == "True"
        a42 = ic == "active"
        if a43 and a42:
            tp += 1
            if r["ac50_um"] and r["ice_v42_ac50_um"]:
                log_v43.append(math.log10(float(r["ac50_um"])))
                log_v42.append(math.log10(float(r["ice_v42_ac50_um"])))
        elif a43 and not a42:
            fp += 1
        elif not a43 and a42:
            fn += 1
        else:
            tn += 1

    n_ov = tp + fp + fn + tn
    spearman_r = spearman_p = pearson_r = mad_log10 = None
    if len(log_v43) >= 3:
        sr = stats.spearmanr(log_v43, log_v42)
        pr = stats.pearsonr(log_v43, log_v42)
        spearman_r = float(sr.statistic)
        spearman_p = float(sr.pvalue)
        pearson_r = float(pr.statistic)
        mad_log10 = float(np.median(np.abs(np.array(log_v43) - np.array(log_v42))))

    # Axis-level summaries (both all mapped assays & canonical assays)
    by_axis: dict[str, dict[str, Any]] = {}
    for ax in pathways_cfg["receptor_axes"]:
        aid = ax["axis_id"]
        sub = [r for r in csv_rows if r["receptor_axis"] == aid]
        raw_hits = [r for r in sub if r["is_active_raw"] == "True"]
        sel_hits = [r for r in sub if r["is_selective_z3"] == "True"]
        sel_chems = sorted({r["short_name"] for r in sel_hits})
        raw_chems = sorted({r["short_name"] for r in raw_hits})
        sel_ac50s = [float(r["ac50_um"]) for r in sel_hits if r["ac50_um"]]
        fams_sel = sorted({r["family"] for r in sel_hits})
        by_axis[aid] = {
            "label": ax["label"],
            "genes": ax["genes"],
            "n_assays_in_v43": len({int(r["aeid"]) for r in sub}),
            "n_canonical_assays_in_v43": len({int(r["aeid"]) for r in sub if r["is_canonical_assay"] == "True"}),
            "n_chem_assay_tested": len(sub),
            "n_active_raw_hitc90": len(raw_hits),
            "n_selective_z3": len(sel_hits),
            "n_burst_removed": len(raw_hits) - len(sel_hits),
            "pct_burst_removed": round(100.0 * (len(raw_hits) - len(sel_hits)) / len(raw_hits), 2) if raw_hits else 0.0,
            "n_chemicals_active_raw": len(raw_chems),
            "n_chemicals_selective_z3": len(sel_chems),
            "selective_chemicals": sel_chems,
            "n_families_converging_selective": len(fams_sel),
            "selective_families": fams_sel,
            "min_selective_ac50_um": round(min(sel_ac50s), 6) if sel_ac50s else None,
            "median_selective_ac50_um": round(float(np.median(sel_ac50s)), 6) if sel_ac50s else None,
        }

    # Per-chemical summary
    by_chemical: list[dict[str, Any]] = []
    tested_dtxs = {r["dtxsid"] for r in uniq_pairs.values()}
    for c in panel:
        dtx = c["dtxsid"]
        sub_u = [r for (d, _), r in uniq_pairs.items() if d == dtx]
        sub_ax = [r for r in csv_rows if r["dtxsid"] == dtx]
        sel_u = [r for r in sub_u if r["is_selective_z3"] == "True"]
        raw_u = [r for r in sub_u if r["is_active_raw"] == "True"]
        sel_axes = sorted({r["receptor_axis"] for r in sub_ax if r["is_selective_z3"] == "True"})
        cyto = cyto_by_dtx.get(dtx)
        ac50_sel = [float(r["ac50_um"]) for r in sel_u if r["ac50_um"]]
        by_chemical.append(
            {
                "dtxsid": dtx,
                "casrn": c["casrn"],
                "short_name": c["short_name"],
                "name": c["name"],
                "family": c["family"],
                "role": c["role"],
                "in_cytotox_table": cyto is not None,
                "cytotox_median_um": round(cyto["cytotox_median_um"], 4) if cyto and cyto["cytotox_median_um"] is not None else None,
                "cytotox_lower_bound_um": round(cyto["cytotox_lower_bound_um"], 4) if cyto and cyto["cytotox_lower_bound_um"] is not None else None,
                "cytotox_nhit": cyto["nhit"] if cyto else 0,
                "cytotox_ntested": cyto["ntested"] if cyto else 0,
                "cytotox_nhit_lt_3": bool(cyto["nhit"] < 3) if cyto else None,
                "cytotox_is_default_1000_um": bool(
                    cyto["cytotox_lower_bound_um"] is not None and cyto["cytotox_lower_bound_um"] >= 1000.0
                )
                if cyto
                else None,
                "n_assays_tested": len(sub_u),
                "n_active_raw_hitc90": len(raw_u),
                "n_selective_z3": len(sel_u),
                "n_burst_removed": len(raw_u) - len(sel_u),
                "n_selective_axes": len(sel_axes),
                "selective_axes": sel_axes,
                "min_selective_ac50_um": round(min(ac50_sel), 6) if ac50_sel else None,
            }
        )

    qc_counts = dict(sorted(Counter(r["analytical_qc"] for r in uniq_pairs.values()).items()))

    # Comprehensive selectivity quality audit (flags, default 1,000 uM cytotox, species, QC, replicates, direction)
    all_u = list(uniq_pairs.values())
    raw_u_list = [r for r in all_u if r["is_active_raw"] == "True"]
    sel_u_list = [r for r in all_u if r["is_selective_z3"] == "True"]
    axes_by_pair: dict[tuple[str, int], list[str]] = defaultdict(list)
    for r in csv_rows:
        axes_by_pair[(r["dtxsid"], int(r["aeid"]))].append(r["receptor_axis"])

    def _subset_selective_summary(pred_fn: Any) -> dict[str, Any]:
        sub_u = [r for r in all_u if pred_fn(r)]
        sub_raw = [r for r in sub_u if r["is_active_raw"] == "True"]
        sub_sel = [r for r in sub_u if r["is_selective_z3"] == "True"]
        sub_ax_sel = [r for r in csv_rows if r["is_selective_z3"] == "True" and pred_fn(r)]
        by_ax: dict[str, int] = {}
        n_5fam = 0
        for ax in pathways_cfg["receptor_axes"]:
            aid = ax["axis_id"]
            hits_a = [r for r in sub_ax_sel if r["receptor_axis"] == aid]
            by_ax[aid] = len(hits_a)
            if len({r["family"] for r in hits_a}) == 5:
                n_5fam += 1
        n_r = len(sub_raw)
        n_s = len(sub_sel)
        return {
            "n_tested_pairs": len(sub_u),
            "n_active_raw": n_r,
            "n_selective_hits": n_s,
            "pct_of_primary_selective_hits": round(100.0 * n_s / n_sel_z3, 2) if n_sel_z3 else 0.0,
            "n_burst_removed": n_r - n_s,
            "pct_burst_removed": round(100.0 * (n_r - n_s) / n_r, 2) if n_r else 0.0,
            "n_chemicals_selective": len({r["short_name"] for r in sub_sel}),
            "n_axes_with_selective_hits": sum(1 for v in by_ax.values() if v > 0),
            "n_axes_with_all_5_families": n_5fam,
            "selective_hits_by_axis_rows": by_ax,
        }

    # (1) Quality flags (ICE v4.2 only; PubChem v4.3 export lacks mc6 flags)
    def _flag_dist(rows_in: list[dict[str, Any]]) -> tuple[dict[str, int], int]:
        cnt: Counter[str] = Counter()
        max_obs = 0
        for r in rows_in:
            fc = r["ice_v42_flag_count"]
            if fc == "" or fc is None:
                cnt["unmatched"] += 1
            else:
                iv = int(fc)
                cnt[str(iv)] += 1
                if iv > max_obs:
                    max_obs = iv
        ordered = {k: cnt[k] for k in sorted(cnt, key=lambda x: (x == "unmatched", int(x) if x.isdigit() else 999))}
        return ordered, max_obs

    flag_dist_raw, max_flag_raw = _flag_dist(raw_u_list)
    flag_dist_sel, max_flag_sel = _flag_dist(sel_u_list)
    unmatched_sel_pairs = sorted(
        [
            {
                "dtxsid": r["dtxsid"],
                "short_name": r["short_name"],
                "family": r["family"],
                "receptor_axes": sorted(axes_by_pair[(r["dtxsid"], int(r["aeid"]))]),
                "aeid": int(r["aeid"]),
                "aenm": r["aenm"],
                "ac50_um": float(r["ac50_um"]) if r["ac50_um"] else None,
            }
            for r in sel_u_list
            if r["ice_v42_flag_count"] == "" or r["ice_v42_flag_count"] is None
        ],
        key=lambda x: (x["short_name"], x["aeid"]),
    )

    # (2) Cytotoxicity default 1,000 uM placeholder audit (both nhit < 3 and lb == 1000.0)
    tested_chem_cyto = [c for c in by_chemical if c["n_assays_tested"] > 0]
    nhit_lt3_chems = sorted(c["short_name"] for c in tested_chem_cyto if c["cytotox_nhit"] < 3)
    nhit_3_4_def_chems = sorted(
        c["short_name"]
        for c in tested_chem_cyto
        if c["cytotox_nhit"] >= 3 and c["cytotox_lower_bound_um"] is not None and c["cytotox_lower_bound_um"] == 1000.0
    )
    lb_eq_1000_chems = sorted(
        c["short_name"]
        for c in tested_chem_cyto
        if c["cytotox_lower_bound_um"] is not None and c["cytotox_lower_bound_um"] == 1000.0
    )
    lb_ge_1000_chems = sorted(
        c["short_name"]
        for c in tested_chem_cyto
        if c["cytotox_lower_bound_um"] is not None and c["cytotox_lower_bound_um"] >= 1000.0
    )
    med_eq_1000_chems = sorted(
        c["short_name"]
        for c in tested_chem_cyto
        if c["cytotox_median_um"] is not None and c["cytotox_median_um"] == 1000.0
    )
    emp_chems = sorted(
        c["short_name"]
        for c in tested_chem_cyto
        if c["cytotox_nhit"] >= 3 and c["cytotox_lower_bound_um"] is not None and c["cytotox_lower_bound_um"] < 1000.0
    )
    emp_objs = [c for c in tested_chem_cyto if c["short_name"] in set(emp_chems)]
    pfhxs_obj = next((c for c in tested_chem_cyto if c["short_name"] == "PFHxS"), None)
    other_ntested = [c["cytotox_ntested"] for c in tested_chem_cyto if c["short_name"] != "PFHxS"]

    sel_nhit_lt3 = [r for r in sel_u_list if int(r["cytotox_nhit"]) < 3]
    sel_nhit_3_4_def = [
        r for r in sel_u_list
        if int(r["cytotox_nhit"]) >= 3 and r["cytotox_lower_bound_um"] and float(r["cytotox_lower_bound_um"]) == 1000.0
    ]
    sel_lb_eq_1000 = [r for r in sel_u_list if r["cytotox_lower_bound_um"] and float(r["cytotox_lower_bound_um"]) == 1000.0]
    sel_lb_ge_1000 = [r for r in sel_u_list if r["cytotox_lower_bound_um"] and float(r["cytotox_lower_bound_um"]) >= 1000.0]
    sel_med_eq_1000 = [r for r in sel_u_list if r["cytotox_median_um"] and float(r["cytotox_median_um"]) == 1000.0]
    emp_summary = _subset_selective_summary(lambda r: r["is_empirical_cytotox"] == "True")
    emp_summary.update(
        {
            "n_tested_chemicals": len(emp_chems),
            "chemicals": emp_chems,
            "cytotox_nhit_range": [min(c["cytotox_nhit"] for c in emp_objs), max(c["cytotox_nhit"] for c in emp_objs)]
            if emp_objs
            else [],
            "cytotox_lower_bound_um_range": [
                min(c["cytotox_lower_bound_um"] for c in emp_objs),
                max(c["cytotox_lower_bound_um"] for c in emp_objs),
            ]
            if emp_objs
            else [],
        }
    )

    # (3) Species breakdown & human-only summary
    org_all_counts = dict(sorted(Counter(r["organism"] for r in all_u).items(), key=lambda kv: (-kv[1], kv[0])))
    org_sel_counts = dict(sorted(Counter(r["organism"] for r in sel_u_list).items(), key=lambda kv: (-kv[1], kv[0])))
    non_human_sel_pairs = sorted(
        [
            {
                "dtxsid": r["dtxsid"],
                "short_name": r["short_name"],
                "family": r["family"],
                "receptor_axes": sorted(axes_by_pair[(r["dtxsid"], int(r["aeid"]))]),
                "aeid": int(r["aeid"]),
                "aenm": r["aenm"],
                "organism": r["organism"],
                "signal_direction": r["signal_direction"],
                "ac50_um": float(r["ac50_um"]) if r["ac50_um"] else None,
                "z_score": float(r["z_score"]) if r["z_score"] else None,
                "analytical_qc": r["analytical_qc"],
            }
            for r in sel_u_list
            if r["is_human"] != "True"
        ],
        key=lambda x: (x["ac50_um"] if x["ac50_um"] is not None else 1e9, x["short_name"], x["aeid"]),
    )
    n_tested_human = org_all_counts.get("human", 0)
    n_sel_human = org_sel_counts.get("human", 0)

    # (4) Analytical QC breakdown across selective hits & pass-only summary
    qc_sel_counts = dict(sorted(Counter(r["analytical_qc"] for r in sel_u_list).items()))
    caution_by_chem = dict(
        sorted(Counter(r["short_name"] for r in sel_u_list if r["analytical_qc"] == "caution").items(), key=lambda kv: (-kv[1], kv[0]))
    )
    caution_by_fam = dict(
        sorted(Counter(r["family"] for r in sel_u_list if r["analytical_qc"] == "caution").items(), key=lambda kv: (-kv[1], kv[0]))
    )
    na_qc_by_chem = dict(
        sorted(Counter(r["short_name"] for r in sel_u_list if r["analytical_qc"] == "not_assessed").items(), key=lambda kv: (-kv[1], kv[0]))
    )

    # (5) Multi-sample replicate concordance across selective hits
    n_sel_single = sum(1 for r in sel_u_list if int(r["n_samples_tested"]) == 1)
    n_sel_multi = sum(1 for r in sel_u_list if int(r["n_samples_tested"]) > 1)
    n_discordant_spid = sum(
        1 for r in sel_u_list if int(r["n_samples_tested"]) > 1 and int(r["n_samples_active_hitc90"]) < int(r["n_samples_tested"])
    )
    n_med_ge_090 = sum(1 for r in sel_u_list if r["median_hitc"] and float(r["median_hitc"]) >= 0.90)
    n_med_ge_050 = sum(1 for r in sel_u_list if r["median_hitc"] and float(r["median_hitc"]) >= 0.50)

    # (6) Signal direction breakdown
    dir_all_counts = dict(sorted(Counter(r["signal_direction"] for r in all_u).items(), key=lambda kv: (-kv[1], kv[0])))
    dir_sel_counts = dict(sorted(Counter(r["signal_direction"] for r in sel_u_list).items(), key=lambda kv: (-kv[1], kv[0])))
    dir_by_axis: dict[str, dict[str, int]] = {}
    for ax in pathways_cfg["receptor_axes"]:
        aid = ax["axis_id"]
        sub_ax = [r for r in csv_rows if r["receptor_axis"] == aid and r["is_selective_z3"] == "True"]
        dc = Counter(r["signal_direction"] for r in sub_ax)
        dir_by_axis[aid] = {k: int(dc.get(k, 0)) for k in ("gain", "loss", "bidirectional")}

    selectivity_quality_audit: dict[str, Any] = {
        "primary_rule_statement": (
            "Primary is_selective_z3 enforces hitc >= 0.90, Z >= 3.0, and ac50_um < cytotox_lower_bound_um "
            "with NO quality-flag filter applied. Secondary is_selective_z3_qc additionally requires "
            f"matched NTP ICE invitroDBv4.2 'Flag information' count <= {max_mc6} (invitrodb v4.3 mc6 flags "
            "are absent from the PubChem summary export); unmatched pairs default to 0 flags, and the maximum "
            f"observed ICE v4.2 flag count among active pairs is {max_flag_raw}, so selective_z3_primary == "
            f"selective_z3_and_ice_qc ({n_sel_z3} == {n_sel_z3_qc})."
        ),
        "ice_v42_flag_audit": {
            "max_ice_flag_count_threshold": max_mc6,
            "max_ice_flag_count_observed": max_flag_raw,
            "max_ice_flag_count_observed_selective": max_flag_sel,
            "unmatched_defaults_to_zero": True,
            "flag_count_distribution": flag_dist_raw,
            "flag_count_distribution_selective": flag_dist_sel,
            "n_unmatched_selective": len(unmatched_sel_pairs),
            "unmatched_selective_pairs": unmatched_sel_pairs,
        },
        "cytotoxicity_default_1000_um_audit": {
            "rule_explanation": (
                "EPA invitrodb v4.3 (tcplCytoPt) assigns the arbitrary default placeholder "
                "cytotox_median_um = cytotox_lower_bound_um = 1000.0 uM whenever <5% of tested burst assays "
                "are active (cytotox_nhit / cytotox_ntested < 0.05). This covers both the 13 tested chemicals "
                "with cytotox_nhit < 3 (109/301 selective hits) and 5 additional tested chemicals with "
                "cytotox_nhit in {3, 4} and hit rate <5% (2,5-DCP 3/85, BPF 3/82, MEHP 3/87, PFOA 4/89, "
                "PrPB 4/87; 99/301 selective hits), totaling 18/31 tested chemicals (208/301 selective hits) "
                "at cytotox_lower_bound_um == 1000.0 uM. The remaining 13/31 tested chemicals carry empirical "
                "burst cytotoxicity estimates (cytotox_nhit >= 3 and cytotox_lower_bound_um < 1000.0 uM; "
                "93/301 selective hits)."
            ),
            "pfhxs_cytotox_nhit": pfhxs_obj["cytotox_nhit"] if pfhxs_obj else None,
            "pfhxs_cytotox_ntested": pfhxs_obj["cytotox_ntested"] if pfhxs_obj else None,
            "other_tested_cytotox_ntested_range": [min(other_ntested), max(other_ntested)] if other_ntested else [],
            "cytotox_nhit_lt_3": {
                "n_tested_chemicals": len(nhit_lt3_chems),
                "n_chemicals_with_selective_hits": len({r["short_name"] for r in sel_nhit_lt3}),
                "chemicals": nhit_lt3_chems,
                "n_selective_hits": len(sel_nhit_lt3),
                "pct_of_selective_hits": round(100.0 * len(sel_nhit_lt3) / n_sel_z3, 2) if n_sel_z3 else 0.0,
            },
            "cytotox_nhit_3_or_4_below_5pct_default_1000_um": {
                "n_tested_chemicals": len(nhit_3_4_def_chems),
                "n_chemicals_with_selective_hits": len({r["short_name"] for r in sel_nhit_3_4_def}),
                "chemicals": nhit_3_4_def_chems,
                "n_selective_hits": len(sel_nhit_3_4_def),
                "pct_of_selective_hits": round(100.0 * len(sel_nhit_3_4_def) / n_sel_z3, 2) if n_sel_z3 else 0.0,
            },
            "cytotox_lower_bound_eq_1000_um": {
                "n_tested_chemicals": len(lb_eq_1000_chems),
                "n_chemicals_with_selective_hits": len({r["short_name"] for r in sel_lb_eq_1000}),
                "chemicals": lb_eq_1000_chems,
                "n_selective_hits": len(sel_lb_eq_1000),
                "pct_of_selective_hits": round(100.0 * len(sel_lb_eq_1000) / n_sel_z3, 2) if n_sel_z3 else 0.0,
            },
            "cytotox_lower_bound_ge_1000_um": {
                "n_tested_chemicals": len(lb_ge_1000_chems),
                "n_selective_hits": len(sel_lb_ge_1000),
                "pct_of_selective_hits": round(100.0 * len(sel_lb_ge_1000) / n_sel_z3, 2) if n_sel_z3 else 0.0,
            },
            "cytotox_median_eq_1000_um": {
                "n_tested_chemicals": len(med_eq_1000_chems),
                "n_selective_hits": len(sel_med_eq_1000),
                "pct_of_selective_hits": round(100.0 * len(sel_med_eq_1000) / n_sel_z3, 2) if n_sel_z3 else 0.0,
            },
            "empirical_cytotox_only_summary": emp_summary,
        },
        "species_audit": {
            "all_tested_unique_pairs_by_organism": org_all_counts,
            "n_tested_human": n_tested_human,
            "n_tested_non_human": n_pairs - n_tested_human,
            "pct_tested_human": round(100.0 * n_tested_human / n_pairs, 2) if n_pairs else 0.0,
            "selective_unique_pairs_by_organism": org_sel_counts,
            "n_selective_human": n_sel_human,
            "n_selective_non_human": n_sel_z3 - n_sel_human,
            "pct_selective_human": round(100.0 * n_sel_human / n_sel_z3, 2) if n_sel_z3 else 0.0,
            "non_human_selective_pairs": non_human_sel_pairs,
            "human_only_selective_summary": _subset_selective_summary(lambda r: r["is_human"] == "True"),
        },
        "analytical_qc_selective_audit": {
            "selective_unique_pairs_by_qc": qc_sel_counts,
            "pct_selective_by_qc": {
                k: round(100.0 * v / n_sel_z3, 2) if n_sel_z3 else 0.0 for k, v in qc_sel_counts.items()
            },
            "caution_selective_by_chemical": caution_by_chem,
            "caution_selective_by_family": caution_by_fam,
            "not_assessed_selective_by_chemical": na_qc_by_chem,
            "analytical_qc_pass_sensitivity_summary": _subset_selective_summary(
                lambda r: r["analytical_qc"] == "pass"
            ),
        },
        "replicate_concordance_selective_audit": {
            "n_selective_total": n_sel_z3,
            "n_single_sample": n_sel_single,
            "n_multi_sample": n_sel_multi,
            "n_concordant_multi_sample": n_sel_multi - n_discordant_spid,
            "n_discordant_spid": n_discordant_spid,
            "pct_discordant_spid": round(100.0 * n_discordant_spid / n_sel_z3, 2) if n_sel_z3 else 0.0,
            "n_median_hitc_ge_090": n_med_ge_090,
            "n_median_hitc_lt_090": n_sel_z3 - n_med_ge_090,
            "n_median_hitc_ge_050": n_med_ge_050,
            "n_median_hitc_lt_050": n_sel_z3 - n_med_ge_050,
            "median_hitc_ge_090_sensitivity_summary": _subset_selective_summary(
                lambda r: bool(r["median_hitc"] and float(r["median_hitc"]) >= 0.90)
            ),
        },
        "signal_direction_audit": {
            "all_tested_unique_pairs_by_direction": dir_all_counts,
            "selective_unique_pairs_by_direction": dir_sel_counts,
            "selective_axis_rows_by_direction": dir_by_axis,
            "note": (
                "Primary EXP-2 hit counts pool gain, loss, and bidirectional receptor endpoints; "
                "signal_direction is exported in data/curated/toxcast_v43_selective_ac50.csv for "
                "agonist (gain) vs antagonist (loss) stratified EXP-3 CA/BER sensitivity analyses."
            ),
        },
    }

    return {
        "invitrodb_version": "v4.3 (Aug 2025 annotations/cytotox; 19 Aug 2026 PubChem export)",
        "global_mad_log10_um": round(global_mad_v43, 8),
        "thresholds": {
            "primary_hitc": hitc_primary,
            "sensitivity_hitc": hitc_sens,
            "z_score_min": z_thresh,
            "require_ac50_below_cytotox_lower_bound": True,
            "max_ice_mc6_flags_for_qc_subset": max_mc6,
        },
        "panel_coverage": {
            "total_panel_chemicals": len(panel),
            "in_cytotox_v43": len(cyto_by_dtx),
            "missing_in_cytotox_v43": sorted(panel_dtxsids - set(cyto_by_dtx)),
            "tested_in_receptor_panel_v43": len(tested_dtxs),
            "not_tested_in_receptor_panel_v43": sorted(panel_dtxsids - tested_dtxs),
            "selected_aeids_total": len(selected_aeids),
            "aeids_scanned_in_zip": aeids_scanned,
            "aeids_missing_in_zip": sorted(aeids_missing_in_zip),
            "raw_sample_rows_matched": raw_sample_rows_matched,
            "csv_rows_exported": len(csv_rows),
        },
        "burst_filter_impact": {
            "unique_chem_assay_pairs_tested": n_pairs,
            "active_hitc50_sensitivity": n_hitc50,
            "active_raw_hitc90": n_raw_active,
            "selective_z3_primary": n_sel_z3,
            "selective_z3_and_ice_qc": n_sel_z3_qc,
            "burst_artifacts_removed": n_burst,
            "pct_raw_hits_removed_by_burst_filter": round(100.0 * n_burst / n_raw_active, 2) if n_raw_active else 0.0,
            "canonical_subset_tested": len(canon_pairs),
            "canonical_subset_active_raw": canon_raw,
            "canonical_subset_selective_z3": canon_sel,
            "canonical_subset_burst_removed": canon_raw - canon_sel,
            "analytical_qc_distribution": qc_counts,
        },
        "selectivity_quality_audit": selectivity_quality_audit,
        "ice_v42_concordance": {
            **ice_meta,
            "overlapping_pairs_with_binary_call": n_ov,
            "confusion_matrix": {"tp": tp, "fp": fp, "fn": fn, "tn": tn},
            "percent_agreement": round(100.0 * (tp + tn) / n_ov, 2) if n_ov else None,
            "cohens_kappa": round(_cohens_kappa(tp, fp, fn, tn), 4) if n_ov else None,
            "concordant_active_ac50_pairs": len(log_v43),
            "log10_ac50_spearman_rho": round(spearman_r, 4) if spearman_r is not None else None,
            "log10_ac50_spearman_p": spearman_p,
            "log10_ac50_pearson_r": round(pearson_r, 4) if pearson_r is not None else None,
            "log10_ac50_median_abs_diff": round(mad_log10, 4) if mad_log10 is not None else None,
        },
        "by_receptor_axis": by_axis,
        "by_chemical": by_chemical,
    }
