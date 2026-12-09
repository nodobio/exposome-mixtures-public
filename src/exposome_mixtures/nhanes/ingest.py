"""CDC NHANES .XPT streaming downloader, harmonization, and strict lock guard."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

import httpx
import numpy as np
import pandas as pd
import yaml

from exposome_mixtures.io_provenance import (
    download_file,
    sha256_file,
    write_manifest_sha256,
)


def load_cycles_config(repo_root: Path) -> dict[str, Any]:
    """Load config/nhanes_cycles.yaml."""
    cfg_path = repo_root / "config" / "nhanes_cycles.yaml"
    return yaml.safe_load(cfg_path.read_text(encoding="utf-8"))


POST_LOCK_DOCUMENTED_ERRATA: dict[str, dict[str, str]] = {
    "data/curated/regulatory_benchmarks_2026.csv": {
        "locked_v0_1_0_sha256": "fefa77f2001f1200c7177fb047902b3840bed2658f28db4b4a64b6baca93313e",
        "erratum_v0_1_1_sha256": "eedfcb5d7ad566d8012e8bef92ec9b4089fa9a9903f0f4f753e83132898ce3da",
        "note": (
            "v0.1.1 erratum: PFHxS ATSDR 2021 intermediate oral MRL corrected 10x "
            "(2.0e-06 -> 2.0e-05 mg/kg/d); EXP-1 and EXP-2 unchanged."
        ),
    }
}


def verify_preregistration_lock(repo_root: Path) -> dict[str, str]:
    """Verify PREREGISTRATION_LOCK.sha256 exists and all locked files match digests."""
    lock_path = repo_root / "preregistration" / "PREREGISTRATION_LOCK.sha256"
    if not lock_path.is_file():
        raise RuntimeError(
            "Validation download blocked: preregistration/PREREGISTRATION_LOCK.sha256 does not exist."
        )
    verified: dict[str, str] = {}
    for line in lock_path.read_text(encoding="utf-8").splitlines():
        stripped = line.strip()
        if not stripped:
            continue
        expected_hex, rel_posix = stripped.split(None, 1)
        rel_posix = rel_posix.lstrip("*")
        fp = repo_root / rel_posix
        if not fp.is_file():
            raise RuntimeError(f"Locked file missing: {rel_posix}")
        actual_hex = sha256_file(fp)
        if actual_hex != expected_hex.lower():
            err = POST_LOCK_DOCUMENTED_ERRATA.get(rel_posix)
            if not (
                err is not None
                and expected_hex.lower() == err["locked_v0_1_0_sha256"]
                and actual_hex == err["erratum_v0_1_1_sha256"]
            ):
                raise RuntimeError(
                    f"Locked file digest mismatch for {rel_posix}: expected {expected_hex}, got {actual_hex}"
                )
        verified[rel_posix] = actual_hex
    if not verified:
        raise RuntimeError("PREREGISTRATION_LOCK.sha256 is empty.")
    return verified


def _download_one_xpt(
    url: str,
    dest: Path,
    repo_root: Path,
    *,
    optional: bool = False,
) -> tuple[Path, dict[str, Any]] | None:
    try:
        rec = download_file(url, dest, repo_root=repo_root, timeout=120.0)
        return dest, rec
    except httpx.HTTPStatusError as exc:
        if optional and exc.response.status_code == 404:
            return None
        raise


def download_cycle_group(
    repo_root: Path,
    cycle_key: str,
    *,
    max_workers: int = 6,
    allow_optional_404: bool = False,
    timestamp_key: str = "generated_utc",
    write_manifest: bool = True,
) -> tuple[list[Path], dict[str, dict[str, Any]], list[str]]:
    """Download all .XPT files for a configured NHANES cycle group."""
    cfg = load_cycles_config(repo_root)
    if cycle_key == "validation_2017_2018":
        verify_preregistration_lock(repo_root)

    spec = cfg["cycles"][cycle_key]
    raw_dir = repo_root / spec["raw_dir"]
    raw_dir.mkdir(parents=True, exist_ok=True)
    tmpl = cfg["base_url_template"]
    year = spec["year"]

    tasks = [(tmpl.format(year=year, file=fn), raw_dir / f"{fn}.xpt", fn) for fn in spec["files"]]
    files_ok: list[Path] = []
    records_by_rel: dict[str, dict[str, Any]] = {}
    missing_404: list[str] = []

    with ThreadPoolExecutor(max_workers=max_workers) as pool:
        futs = [
            (fn, pool.submit(_download_one_xpt, u, d, repo_root, optional=allow_optional_404))
            for u, d, fn in tasks
        ]
        for fn, fut in futs:
            res = fut.result()
            if res is None:
                missing_404.append(fn)
            else:
                fp, rec = res
                files_ok.append(fp)
                records_by_rel[rec["relative_path"]] = rec

    if write_manifest and "manifest_path" in spec:
        write_manifest_sha256(
            files_ok,
            repo_root / spec["manifest_path"],
            repo_root=repo_root,
            records_by_rel=records_by_rel,
            timestamp_key=timestamp_key,
            extra_metadata={
                "cycle_key": cycle_key,
                "cycle_label": spec["label"],
                "role": spec["role"],
                "missing_optional_404": missing_404,
            },
        )
    return files_ok, records_by_rel, missing_404


def download_ancillary_cycles(repo_root: Path, *, max_workers: int = 6) -> dict[str, Any]:
    """Download non-validation ancillary NHANES cycles (G 2011-12, H 2013-14, L 2021-23)."""
    cfg = load_cycles_config(repo_root)
    all_files: list[Path] = []
    all_recs: dict[str, dict[str, Any]] = {}
    missing_map: dict[str, list[str]] = {}

    for ck in (
        "ancillary_2011_2012_thyroid",
        "ancillary_2013_2014_edc",
        "ancillary_2021_2023_pfas",
    ):
        fs, recs, miss = download_cycle_group(
            repo_root,
            ck,
            max_workers=max_workers,
            allow_optional_404=(ck == "ancillary_2021_2023_pfas"),
            write_manifest=False,
        )
        all_files.extend(fs)
        all_recs.update(recs)
        missing_map[ck] = miss

    return write_manifest_sha256(
        all_files,
        repo_root / cfg["ancillary_manifest_path"],
        repo_root=repo_root,
        records_by_rel=all_recs,
        timestamp_key="generated_utc",
        extra_metadata={
            "cycle_keys": [
                "ancillary_2011_2012_thyroid",
                "ancillary_2013_2014_edc",
                "ancillary_2021_2023_pfas",
            ],
            "missing_optional_404": missing_map,
        },
    )


def read_xpt_clean(path: Path) -> pd.DataFrame:
    """Read a SAS XPORT v5 (.xpt) file replacing SAS near-zero encoding artifacts."""
    df = pd.read_sas(path, format="xport", encoding="infer")
    # pandas can emit ~5.3976e-79 for SAS floating-point zero in XPORT v5
    num_cols = df.select_dtypes(include=[np.number]).columns
    for col in num_cols:
        arr = df[col].to_numpy(dtype=float, copy=True)
        tiny = np.isfinite(arr) & (np.abs(arr) < 1e-70) & (arr != 0.0)
        if np.any(tiny):
            arr[tiny] = 0.0
            df[col] = arr
    if "SEQN" in df.columns:
        df["SEQN"] = df["SEQN"].round().astype("Int64")
    return df


def merge_cycle_xpts(raw_dir: Path, file_stems: list[str], *, keep_weights: bool = True) -> pd.DataFrame:
    """Left-merge cycle XPT files on SEQN starting from DEMO_*, preserving unique weights."""
    demo_stem = file_stems[0]
    base = read_xpt_clean(raw_dir / f"{demo_stem}.xpt")
    for stem in file_stems[1:]:
        fp = raw_dir / f"{stem}.xpt"
        if not fp.is_file():
            continue
        sub = read_xpt_clean(fp)
        if "SEQN" not in sub.columns:
            continue
        if sub["SEQN"].duplicated().any():
            sub = sub.drop_duplicates(subset=["SEQN"], keep="first")
        # Rename colliding subsample weight columns to avoid overwriting PFAS WTSB2YR
        rename_map: dict[str, str] = {}
        drop_cols: list[str] = []
        for col in sub.columns:
            if col == "SEQN":
                continue
            if col in base.columns:
                if keep_weights and col.startswith("WT"):
                    rename_map[col] = f"{col}__{stem}"
                else:
                    drop_cols.append(col)
        if drop_cols:
            sub = sub.drop(columns=drop_cols)
        if rename_map:
            sub = sub.rename(columns=rename_map)
        base = base.merge(sub, on="SEQN", how="left", validate="one_to_one")
    return base


def compute_egfr_ckdepi_2021(scr_mg_dl: np.ndarray, age_yr: np.ndarray, sex_code: np.ndarray) -> np.ndarray:
    """Race-free CKD-EPI 2021 creatinine eGFR (mL/min/1.73 m^2; Inker et al. 2021 NEJM).

    NHANES RIAGENDR coding: 1 = male, 2 = female.
    """
    scr = np.asarray(scr_mg_dl, dtype=float)
    age = np.asarray(age_yr, dtype=float)
    female = np.asarray(sex_code, dtype=float) == 2.0
    kappa = np.where(female, 0.7, 0.9)
    alpha = np.where(female, -0.241, -0.302)
    sex_factor = np.where(female, 1.012, 1.0)
    out = np.full_like(scr, np.nan, dtype=float)
    valid = np.isfinite(scr) & (scr > 0.0) & np.isfinite(age) & (age > 0.0) & np.isin(sex_code, [1, 2])
    ratio = np.empty_like(scr)
    ratio[valid] = scr[valid] / kappa[valid]
    out[valid] = (
        142.0
        * (np.minimum(ratio[valid], 1.0) ** alpha[valid])
        * (np.maximum(ratio[valid], 1.0) ** -1.200)
        * (0.9938 ** age[valid])
        * sex_factor[valid]
    )
    return out


def apply_deming_bridging(df: pd.DataFrame, cfg: dict[str, Any], *, cycle_code: str) -> pd.DataFrame:
    """Apply CDC NCHS Deming forward equations mapping DxC 660i (H, I) to Cobas 6000 (J)."""
    out = df.copy()
    if cycle_code not in {"H", "I"}:
        return out
    bridge = cfg["deming_bridging_to_cobas"]
    for col, spec in bridge.items():
        if col not in out.columns:
            continue
        vals = out[col].to_numpy(dtype=float, copy=True)
        out[f"{col}_raw_dxc"] = vals.copy()
        slope = float(spec["slope"])
        intercept = float(spec["intercept"])
        mask = np.isfinite(vals)
        if "max_dxc" in spec:
            mask = mask & (vals <= float(spec["max_dxc"]))
        adjusted = vals.copy()
        adjusted[mask] = np.maximum(slope * vals[mask] + intercept, 1e-4)
        out[col] = adjusted
    return out


def derive_covariates_and_outcomes(df: pd.DataFrame, *, cycle_code: str) -> pd.DataFrame:
    """Harmonize demographic, behavioral, anthropometric, renal, and outcome columns."""
    out = df.copy()
    out["cycle_code"] = cycle_code
    out["age"] = pd.to_numeric(out.get("RIDAGEYR"), errors="coerce")
    out["sex_female"] = np.where(out.get("RIAGENDR") == 2, 1.0, np.where(out.get("RIAGENDR") == 1, 0.0, np.nan))
    # Harmonize race/ethnicity (RIDRETH3 available G..L)
    race_col = "RIDRETH3" if "RIDRETH3" in out.columns else "RIDRETH1"
    out["race_eth"] = pd.to_numeric(out.get(race_col), errors="coerce")
    out["pir"] = pd.to_numeric(out.get("INDFMPIR"), errors="coerce")
    educ = pd.to_numeric(out.get("DMDEDUC2"), errors="coerce")
    out["educ_cat"] = np.where(educ.isin([1, 2, 3, 4, 5]), educ, np.nan)
    out["bmi"] = pd.to_numeric(out.get("BMXBMI"), errors="coerce")
    out["height_cm"] = pd.to_numeric(out.get("BMXHT"), errors="coerce")
    out["weight_kg"] = pd.to_numeric(out.get("BMXWT"), errors="coerce")
    out["pregnant"] = (pd.to_numeric(out.get("RIDEXPRG"), errors="coerce") == 1).astype(float)
    out["exam_season"] = pd.to_numeric(out.get("RIDEXMON"), errors="coerce")

    # Serum cotinine (ng/mL)
    cot = pd.to_numeric(out.get("LBXCOT"), errors="coerce")
    out["log2_cotinine"] = np.where(np.isfinite(cot) & (cot > 0), np.log2(cot), np.nan)

    # Smoking status from SMQ020 (100 cigs life) & SMQ040 (now smoke)
    smq020 = pd.to_numeric(out.get("SMQ020"), errors="coerce")
    smq040 = pd.to_numeric(out.get("SMQ040"), errors="coerce")
    smoke = np.full(len(out), np.nan)
    smoke[smq020 == 2] = 0.0  # never
    smoke[(smq020 == 1) & (smq040 == 3)] = 1.0  # former
    smoke[(smq020 == 1) & (smq040.isin([1, 2]))] = 2.0  # current
    out["smoking_status"] = smoke

    # Alcohol status (binary heavy/any recent harmonized across ALQ changes in J/L)
    alq = np.full(len(out), np.nan)
    if "ALQ120Q" in out.columns:
        q = pd.to_numeric(out["ALQ120Q"], errors="coerce")
        q = q.where((q >= 0) & (q < 777))
        alq = np.where(np.isfinite(q), (q > 0).astype(float), np.nan)
        if "ALQ101" in out.columns:
            a101 = pd.to_numeric(out["ALQ101"], errors="coerce")
            alq = np.where(np.isnan(alq) & (a101 == 2), 0.0, alq)
    elif "ALQ121" in out.columns:
        a121 = pd.to_numeric(out["ALQ121"], errors="coerce")
        a121 = a121.where(a121.isin(list(range(0, 11))))
        alq = np.where(np.isfinite(a121), (a121 > 0).astype(float), np.nan)
        if "ALQ111" in out.columns:
            a111 = pd.to_numeric(out["ALQ111"], errors="coerce")
            alq = np.where(np.isnan(alq) & (a111 == 2), 0.0, alq)
    out["alcohol_any_12m"] = alq

    # Physical activity MET-min/week (PAQ GPAQ in G/H/I/J; fallback simplified in L)
    if all(c in out.columns for c in ("PAQ605", "PAQ650")):
        met = np.zeros(len(out), dtype=float)
        for flag_c, days_c, min_c, mult in (
            ("PAQ605", "PAQ610", "PAD615", 8.0),
            ("PAQ620", "PAQ625", "PAD630", 4.0),
            ("PAQ635", "PAQ640", "PAD645", 4.0),
            ("PAQ650", "PAQ655", "PAD660", 8.0),
            ("PAQ665", "PAQ670", "PAD675", 4.0),
        ):
            if all(c in out.columns for c in (flag_c, days_c, min_c)):
                fl = pd.to_numeric(out[flag_c], errors="coerce")
                dy = pd.to_numeric(out[days_c], errors="coerce").where(lambda s: (s >= 0) & (s <= 7), 0.0)
                mn = pd.to_numeric(out[min_c], errors="coerce").where(lambda s: (s >= 0) & (s < 7777), 0.0)
                met += np.where(fl == 1, dy * mn * mult, 0.0)
        out["log1p_met_min_wk"] = np.log1p(np.clip(met, 0.0, 50000.0))
    else:
        out["log1p_met_min_wk"] = 0.0

    # Total energy intake (kcal)
    kcal = pd.to_numeric(out.get("DR1TKCAL"), errors="coerce")
    out["kcal_day"] = np.where(np.isfinite(kcal) & (kcal > 100) & (kcal < 15000), kcal, np.nan)

    # Fasting hours
    fhr = pd.to_numeric(out.get("PHAFSTHR"), errors="coerce")
    out["fasting_hr"] = np.where(np.isfinite(fhr) & (fhr >= 0) & (fhr <= 72), fhr, np.nan)

    # Urinary creatinine (mg/dL)
    ucr = pd.to_numeric(out.get("URXUCR"), errors="coerce")
    out["ucr_mg_dl"] = np.where(np.isfinite(ucr) & (ucr > 0), ucr, np.nan)
    out["log_ucr"] = np.where(np.isfinite(out["ucr_mg_dl"]), np.log(out["ucr_mg_dl"]), np.nan)

    # Serum creatinine & race-free CKD-EPI 2021 eGFR
    scr = pd.to_numeric(out.get("LBXSCR"), errors="coerce")
    out["egfr"] = compute_egfr_ckdepi_2021(
        scr.to_numpy(dtype=float),
        out["age"].to_numpy(dtype=float),
        pd.to_numeric(out.get("RIAGENDR"), errors="coerce").to_numpy(dtype=float),
    )

    # Clinical outcomes
    hscrp = pd.to_numeric(out.get("LBXHSCRP"), errors="coerce")
    out["hscrp"] = np.where(np.isfinite(hscrp) & (hscrp > 0), hscrp, np.nan)
    out["log_hscrp"] = np.where(np.isfinite(out["hscrp"]), np.log(out["hscrp"]), np.nan)

    glu = pd.to_numeric(out.get("LBXGLU"), errors="coerce")
    ins = pd.to_numeric(out.get("LBXIN"), errors="coerce")
    homair = (glu * ins) / 405.0
    out["homair"] = np.where(np.isfinite(homair) & (homair > 0), homair, np.nan)
    out["log_homair"] = np.where(np.isfinite(out["homair"]), np.log(out["homair"]), np.nan)

    alt = pd.to_numeric(out.get("LBXSATSI"), errors="coerce")
    ast = pd.to_numeric(out.get("LBXSASSI"), errors="coerce")
    ggt = pd.to_numeric(out.get("LBXSGTSI"), errors="coerce")
    out["log_alt"] = np.where(np.isfinite(alt) & (alt > 0), np.log(alt), np.nan)
    out["log_ast"] = np.where(np.isfinite(ast) & (ast > 0), np.log(ast), np.nan)
    out["log_ggt"] = np.where(np.isfinite(ggt) & (ggt > 0), np.log(ggt), np.nan)

    tc = pd.to_numeric(out.get("LBXTC"), errors="coerce")
    hdl = pd.to_numeric(out.get("LBDHDD"), errors="coerce")
    tg = pd.to_numeric(out.get("LBXTR"), errors="coerce")
    out["non_hdl"] = np.where(np.isfinite(tc) & np.isfinite(hdl), tc - hdl, np.nan)
    out["tc_hdl_ratio"] = np.where(np.isfinite(tc) & np.isfinite(hdl) & (hdl > 0), tc / hdl, np.nan)
    out["log_tg"] = np.where(np.isfinite(tg) & (tg > 0), np.log(tg), np.nan)

    # Thyroid outcomes (when present, e.g., 2011-2012 G)
    if "LBXTSH1" in out.columns:
        tsh = pd.to_numeric(out["LBXTSH1"], errors="coerce")
        ft4 = pd.to_numeric(out.get("LBXT4F"), errors="coerce")
        ft3 = pd.to_numeric(out.get("LBXT3F"), errors="coerce")
        out["log_tsh"] = np.where(np.isfinite(tsh) & (tsh > 0), np.log(tsh), np.nan)
        out["ft4"] = np.where(np.isfinite(ft4) & (ft4 > 0), ft4, np.nan)
        out["ft3_ft4_ratio"] = np.where(
            np.isfinite(ft3) & (ft3 > 0) & np.isfinite(ft4) & (ft4 > 0), ft3 / ft4, np.nan
        )

    return out


def compute_analytes(
    df: pd.DataFrame,
    specs: list[dict[str, Any]],
    *,
    domain_mask: np.ndarray | None = None,
) -> tuple[pd.DataFrame, list[dict[str, Any]]]:
    """Compute harmonized analyte columns (ng/mL, ug/L, or molar nmol/L) and detection rates."""
    out = df.copy()
    if domain_mask is None:
        domain_mask = np.ones(len(out), dtype=bool)
    summary: list[dict[str, Any]] = []

    for sp in specs:
        aid = sp["id"]
        stype = sp["type"]
        if stype == "single":
            vc = sp["var"]
            lc = sp["lc_var"]
            if vc not in out.columns:
                out[aid] = np.nan
                summary.append({"id": aid, "family": sp["family"], "matrix": sp["matrix"], "present": False, "n_valid": 0, "detection_rate": 0.0, "lod_estimate": None})
                continue
            vals = pd.to_numeric(out[vc], errors="coerce").to_numpy(dtype=float)
            valid = domain_mask & np.isfinite(vals) & (vals > 0)
            lc_found = lc if lc in out.columns else (lc[:-1] if lc.endswith("LC") and lc[:-1] in out.columns else (f"{lc}C" if f"{lc}C" in out.columns else None))
            if lc_found is not None:
                lcv = pd.to_numeric(out[lc_found], errors="coerce").to_numpy(dtype=float)
                detected = valid & (lcv == 0)
                below = valid & (lcv == 1)
                lod_est = float(np.median(vals[below]) * np.sqrt(2.0)) if np.any(below) else float(np.min(vals[valid])) if np.any(valid) else None
                out[f"{aid}__below_lod"] = np.where(valid, (lcv == 1).astype(float), np.nan)
            else:
                detected = valid
                lod_est = float(np.min(vals[valid])) if np.any(valid) else None
                out[f"{aid}__below_lod"] = np.where(valid, 0.0, np.nan)
            out[aid] = np.where(np.isfinite(vals) & (vals > 0), vals, np.nan)
            n_val = int(np.sum(valid))
            det_rate = float(np.sum(detected) / n_val) if n_val > 0 else 0.0
            summary.append(
                {
                    "id": aid,
                    "label": sp.get("label", aid),
                    "family": sp["family"],
                    "matrix": sp["matrix"],
                    "dtxsid": sp.get("dtxsid", ""),
                    "present": True,
                    "n_valid": n_val,
                    "n_detected": int(np.sum(detected)),
                    "detection_rate": round(det_rate, 6),
                    "lod_estimate": round(lod_est, 6) if lod_est is not None else None,
                }
            )
        elif stype in {"sum_ng_mL", "molar_sum_nmol_L"}:
            vcols = sp["vars"]
            lcols = sp["lc_vars"]
            if not all(c in out.columns for c in vcols):
                out[aid] = np.nan
                summary.append({"id": aid, "family": sp["family"], "matrix": sp["matrix"], "present": False, "n_valid": 0, "detection_rate": 0.0, "lod_estimate": None})
                continue
            mat = np.column_stack([pd.to_numeric(out[c], errors="coerce").to_numpy(dtype=float) for c in vcols])
            all_ok = np.all(np.isfinite(mat) & (mat > 0), axis=1)
            if stype == "sum_ng_mL":
                comb = np.sum(mat, axis=1)
            else:
                mws = np.asarray(sp["mws"], dtype=float)
                # (ng/mL) / (g/mol) * 1000 = nmol/L
                comb = np.sum((mat / mws[None, :]) * 1000.0, axis=1)
            out[aid] = np.where(all_ok, comb, np.nan)
            valid = domain_mask & all_ok
            # Detected if at least one component analyte is above LOD
            any_det = np.zeros(len(out), dtype=bool)
            for lc in lcols:
                if lc in out.columns:
                    any_det |= pd.to_numeric(out[lc], errors="coerce").to_numpy(dtype=float) == 0
                else:
                    any_det |= True
            detected = valid & any_det
            out[f"{aid}__below_lod"] = np.where(valid, (~any_det).astype(float), np.nan)
            n_val = int(np.sum(valid))
            det_rate = float(np.sum(detected) / n_val) if n_val > 0 else 0.0
            summary.append(
                {
                    "id": aid,
                    "label": sp.get("label", aid),
                    "family": sp["family"],
                    "matrix": sp["matrix"],
                    "dtxsid": sp.get("dtxsid", ""),
                    "present": True,
                    "n_valid": n_val,
                    "n_detected": int(np.sum(detected)),
                    "detection_rate": round(det_rate, 6),
                    "lod_estimate": None,
                }
            )
    return out, summary
