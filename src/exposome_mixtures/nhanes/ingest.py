"""CDC NHANES .XPT streaming downloader, harmonization, and strict lock guard."""

from __future__ import annotations

import re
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


HISTORICAL_V0_1_0_LOCK_SHA256 = (
    "db7286020e36afda5e3b5eeaa71a0de203d7267576bd0bcecebda5364a1c2587"
)

_RX_THYROID_RE = re.compile(
    r"\b(?:LEVOTHYROXINE|LIOTHYRONINE|LIOTRIX|THYROID|METHIMAZOLE|PROPYLTHIOURACIL)\b",
    re.IGNORECASE,
)
_RX_PARATHYROID_RE = re.compile(r"\bPARATHYROID\b", re.IGNORECASE)
_RX_LIPID_RE = re.compile(
    r"\b(?:ATORVASTATIN|SIMVASTATIN|ROSUVASTATIN|PRAVASTATIN|LOVASTATIN|FLUVASTATIN|"
    r"PITAVASTATIN|EZETIMIBE|FENOFIBRATE|FENOFIBRIC|GEMFIBROZIL|CHOLESTYRAMINE|"
    r"COLESEVELAM|COLESTIPOL|EVOLOCUMAB|ALIROCUMAB|NIACIN|ICOSAPENT|OMEGA-3-ACID)\b",
    re.IGNORECASE,
)
_RX_ANTIDIABETIC_RE = re.compile(
    r"\b(?:INSULIN|METFORMIN|GLIPIZIDE|GLYBURIDE|GLIMEPIRIDE|SITAGLIPTIN|LINAGLIPTIN|"
    r"SAXAGLIPTIN|ALOGLIPTIN|PIOGLITAZONE|ROSIGLITAZONE|LIRAGLUTIDE|EXENATIDE|"
    r"DULAGLUTIDE|SEMAGLUTIDE|ALBIGLUTIDE|EMPAGLIFLOZIN|CANAGLIFLOZIN|DAPAGLIFLOZIN|"
    r"ERTUGLIFLOZIN|REPAGLINIDE|NATEGLINIDE|ACARBOSE|MIGLITOL|PRAMLINTIDE|"
    r"CHLORPROPAMIDE|TOLBUTAMIDE|TOLAZAMIDE|TIRZEPATIDE)\b",
    re.IGNORECASE,
)
_RX_STEROID_RE = re.compile(
    r"\b(?:PREDNISONE|PREDNISOLONE|METHYLPREDNISOLONE|DEXAMETHASONE|HYDROCORTISONE|"
    r"BETAMETHASONE|TRIAMCINOLONE|FLUDROCORTISONE|CORTISONE|BUDESONIDE|DEFLAZACORT)\b",
    re.IGNORECASE,
)
_RX_NONSYSTEMIC_RE = re.compile(
    r"\b(?:NASAL|INHAL\w*|OPHTHALMIC|OTIC|TOPICAL|RECTAL|CREAM|OINTMENT|LOTION|"
    r"SPRAY|DROPS|FOAM|GEL|ENEMA)\b",
    re.IGNORECASE,
)
_FASTQX_PRIORITY_COLS = frozenset({"PHAFSTHR", "PHAFSTMN"})


def verify_preregistration_lock(repo_root: Path) -> dict[str, str]:
    """Verify PREREGISTRATION_LOCK.sha256 exists and EVERY locked file matches strictly."""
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
            raise RuntimeError(
                f"Locked file digest mismatch for {rel_posix}: expected {expected_hex}, got {actual_hex}"
            )
        verified[rel_posix] = actual_hex
    if not verified:
        raise RuntimeError("PREREGISTRATION_LOCK.sha256 is empty.")
    return verified


def aggregate_rxq_rx(sub: pd.DataFrame) -> pd.DataFrame:
    """Aggregate NHANES prescription medication file (RXQ_RX_*) safely to one row per SEQN.

    Cycles G-J supply multi-row generic drug entries via ``RXDDRUG``. Cycle L (2021-2023)
    was redesigned by NCHS as a person-level summary (``RXQ033``, ``RXQ050``) with no
    public-use drug names; in that case class-specific ``rx_*`` columns remain ``NaN``.
    """
    if "RXDDRUG" not in sub.columns:
        out = sub.drop_duplicates(subset=["SEQN"], keep="first")[["SEQN"]].copy()
        rxq033 = pd.to_numeric(
            sub.drop_duplicates(subset=["SEQN"], keep="first").get("RXQ033"), errors="coerce"
        )
        out["rx_has_drug_names"] = 0.0
        out["rx_any_use"] = np.where(rxq033 == 1, 1.0, np.where(rxq033 == 2, 0.0, np.nan))
        out["rx_thyroid"] = np.nan
        out["rx_lipid"] = np.nan
        out["rx_antidiabetic"] = np.nan
        out["rx_systemic_steroid"] = np.nan
        return out

    tmp = pd.DataFrame({"SEQN": sub["SEQN"]})
    drugs = sub["RXDDRUG"].fillna("").astype(str).str.strip()
    is_thy = drugs.str.contains(_RX_THYROID_RE) & (~drugs.str.contains(_RX_PARATHYROID_RE))
    is_lip = drugs.str.contains(_RX_LIPID_RE)
    is_dm = drugs.str.contains(_RX_ANTIDIABETIC_RE)
    is_ste = drugs.str.contains(_RX_STEROID_RE) & (~drugs.str.contains(_RX_NONSYSTEMIC_RE))
    rxduse = pd.to_numeric(sub.get("RXDUSE"), errors="coerce")
    tmp["rx_any_use"] = np.where(rxduse == 1, 1.0, np.where(rxduse == 2, 0.0, np.nan))
    tmp["rx_thyroid"] = is_thy.astype(float)
    tmp["rx_lipid"] = is_lip.astype(float)
    tmp["rx_antidiabetic"] = is_dm.astype(float)
    tmp["rx_systemic_steroid"] = is_ste.astype(float)
    agg = tmp.groupby("SEQN", as_index=False, dropna=True).max(numeric_only=True)
    agg["rx_has_drug_names"] = 1.0
    return agg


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
    """Left-merge cycle XPT files on SEQN starting from DEMO_*, preserving unique weights.

    Aggregates multi-row ``RXQ_RX_*`` prescription tables to one row per participant before
    merging, gives ``FASTQX_*`` strict precedence for ``PHAFSTHR`` / ``PHAFSTMN`` (coalescing
    with any prior fasting-subsample lab file via ``combine_first``), and coalesces any other
    colliding non-weight column instead of dropping non-null entries.
    """
    demo_stem = file_stems[0]
    base = read_xpt_clean(raw_dir / f"{demo_stem}.xpt")
    phafsthr_audit: dict[str, Any] = {
        "prior_source": None,
        "prior_non_null": 0,
        "fastqx_non_null": 0,
        "coalesced_non_null": 0,
        "total_rows": int(len(base)),
    }
    first_source: dict[str, str] = {c: demo_stem for c in base.columns}
    for stem in file_stems[1:]:
        fp = raw_dir / f"{stem}.xpt"
        if not fp.is_file():
            continue
        sub = read_xpt_clean(fp)
        if "SEQN" not in sub.columns:
            continue
        if stem.upper().startswith("RXQ_RX"):
            sub = aggregate_rxq_rx(sub)
        elif sub["SEQN"].duplicated().any():
            sub = sub.drop_duplicates(subset=["SEQN"], keep="first")

        is_fastqx = stem.upper().startswith("FASTQX")
        rename_map: dict[str, str] = {}
        coalesce_cols: list[tuple[str, str, bool]] = []
        for col in sub.columns:
            if col == "SEQN":
                continue
            if col in base.columns:
                if keep_weights and col.startswith("WT"):
                    rename_map[col] = f"{col}__{stem}"
                else:
                    tmp_name = f"__dup__{col}__{stem}"
                    rename_map[col] = tmp_name
                    prefer_new = bool(is_fastqx and col in _FASTQX_PRIORITY_COLS)
                    coalesce_cols.append((col, tmp_name, prefer_new))
            else:
                first_source[col] = stem
        if rename_map:
            sub = sub.rename(columns=rename_map)
        base = base.merge(sub, on="SEQN", how="left", validate="one_to_one")
        for col, tmp_name, prefer_new in coalesce_cols:
            if col == "PHAFSTHR" and is_fastqx:
                phafsthr_audit["prior_source"] = first_source.get(col)
                phafsthr_audit["prior_non_null"] = int(base[col].notna().sum())
                phafsthr_audit["fastqx_non_null"] = int(base[tmp_name].notna().sum())
            if prefer_new:
                base[col] = base[tmp_name].combine_first(base[col])
                first_source[col] = stem
            else:
                base[col] = base[col].combine_first(base[tmp_name])
            if col == "PHAFSTHR" and is_fastqx:
                phafsthr_audit["coalesced_non_null"] = int(base[col].notna().sum())
            base = base.drop(columns=[tmp_name])

    if phafsthr_audit["fastqx_non_null"] == 0 and "PHAFSTHR" in base.columns:
        nn = int(base["PHAFSTHR"].notna().sum())
        phafsthr_audit["prior_source"] = first_source.get("PHAFSTHR")
        phafsthr_audit["prior_non_null"] = nn
        phafsthr_audit["fastqx_non_null"] = nn
        phafsthr_audit["coalesced_non_null"] = nn
    base.attrs["phafsthr_merge_audit"] = phafsthr_audit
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

    # Alcohol status (binary any_12m + 3-level NIAAA category: 0=none, 1=light/mod, 2=heavy)
    alq = np.full(len(out), np.nan)
    days_yr = np.full(len(out), np.nan)
    if "ALQ120Q" in out.columns:
        q = pd.to_numeric(out["ALQ120Q"], errors="coerce")
        q = q.where((q >= 0) & (q < 777))
        alq = np.where(np.isfinite(q), (q > 0).astype(float), np.nan)
        u = pd.to_numeric(out.get("ALQ120U"), errors="coerce")
        u_mult = np.where(u == 1, 52.0, np.where(u == 2, 12.0, np.where(u == 3, 1.0, np.nan)))
        days_yr = np.where(q == 0, 0.0, q.to_numpy(dtype=float) * u_mult)
        if "ALQ101" in out.columns:
            a101 = pd.to_numeric(out["ALQ101"], errors="coerce")
            alq = np.where(np.isnan(alq) & (a101 == 2), 0.0, alq)
            days_yr = np.where(np.isnan(days_yr) & (a101 == 2), 0.0, days_yr)
    elif "ALQ121" in out.columns:
        a121 = pd.to_numeric(out["ALQ121"], errors="coerce")
        a121 = a121.where(a121.isin(list(range(0, 11))))
        alq = np.where(np.isfinite(a121), (a121 > 0).astype(float), np.nan)
        a121_days_map = {
            0.0: 0.0,
            1.0: 365.0,
            2.0: 286.0,
            3.0: 182.0,
            4.0: 104.0,
            5.0: 52.0,
            6.0: 30.0,
            7.0: 12.0,
            8.0: 9.0,
            9.0: 4.5,
            10.0: 1.5,
        }
        days_yr = a121.map(a121_days_map).to_numpy(dtype=float)
        if "ALQ111" in out.columns:
            a111 = pd.to_numeric(out["ALQ111"], errors="coerce")
            alq = np.where(np.isnan(alq) & (a111 == 2), 0.0, alq)
            days_yr = np.where(np.isnan(days_yr) & (a111 == 2), 0.0, days_yr)
    out["alcohol_any_12m"] = alq
    dpd = pd.to_numeric(out.get("ALQ130"), errors="coerce")
    dpd = dpd.where((dpd >= 1) & (dpd < 777)).to_numpy(dtype=float)
    dpw = (days_yr * np.where(days_yr == 0.0, 0.0, dpd)) / 52.0
    heavy_cut = np.where(out["sex_female"].to_numpy(dtype=float) == 1.0, 7.0, 14.0)
    alq_cat = np.full(len(out), np.nan)
    alq_cat[alq == 0.0] = 0.0
    alq_cat[(alq == 1.0) & np.isfinite(dpw) & (dpw <= heavy_cut) & (np.nan_to_num(dpd, nan=0.0) < 5.0)] = 1.0
    alq_cat[(alq == 1.0) & ((np.isfinite(dpw) & (dpw > heavy_cut)) | (np.isfinite(dpd) & (dpd >= 5.0)))] = 2.0
    alq_cat[(alq == 1.0) & np.isnan(alq_cat)] = 1.0
    out["alcohol_cat_3"] = alq_cat

    # Physical activity MET-min/week (GPAQ in G/H/I/J; redesigned PAQ_L in 2021-2023 [L])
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
    elif all(c in out.columns for c in ("PAD790Q", "PAD790U", "PAD800", "PAD810Q", "PAD810U", "PAD820")):
        freq_mult = {
            "D": 7.0,
            "W": 1.0,
            "M": 12.0 / 52.0,
            "Y": 1.0 / 52.0,
            b"D": 7.0,
            b"W": 1.0,
            b"M": 12.0 / 52.0,
            b"Y": 1.0 / 52.0,
        }
        met = np.zeros(len(out), dtype=float)
        any_valid_paq = np.zeros(len(out), dtype=bool)
        for q_c, u_c, m_c, mult in (
            ("PAD790Q", "PAD790U", "PAD800", 4.0),
            ("PAD810Q", "PAD810U", "PAD820", 8.0),
        ):
            qv = pd.to_numeric(out[q_c], errors="coerce")
            q_ok = np.isfinite(qv) & (qv >= 0.0) & (qv < 7777.0)
            any_valid_paq |= q_ok.to_numpy(dtype=bool)
            q_num = np.where(q_ok, qv.to_numpy(dtype=float), 0.0)
            uv_series = out[u_c].map(lambda x: x.strip().upper() if isinstance(x, (str, bytes)) else x)
            u_num = uv_series.map(freq_mult).fillna(0.0).to_numpy(dtype=float)
            mv = pd.to_numeric(out[m_c], errors="coerce")
            m_num = np.where(np.isfinite(mv) & (mv >= 0.0) & (mv < 7777.0), mv.to_numpy(dtype=float), 0.0)
            met += np.where(q_num > 0.0, q_num * u_num * m_num * mult, 0.0)
        out["log1p_met_min_wk"] = np.where(any_valid_paq, np.log1p(np.clip(met, 0.0, 50000.0)), np.nan)
    else:
        out["log1p_met_min_wk"] = np.nan

    # Prescription medication & clinical diagnosis flags (RXQ_RX_* aggregated + DIQ/BPQ/MCQ)
    has_rx_names = (
        pd.to_numeric(out["rx_has_drug_names"], errors="coerce").to_numpy(dtype=float) == 1.0
        if "rx_has_drug_names" in out.columns
        else np.zeros(len(out), dtype=bool)
    )
    rx_thy = pd.to_numeric(out.get("rx_thyroid"), errors="coerce").to_numpy(dtype=float) == 1.0 if "rx_thyroid" in out.columns else np.zeros(len(out), dtype=bool)
    rx_lip = pd.to_numeric(out.get("rx_lipid"), errors="coerce").to_numpy(dtype=float) == 1.0 if "rx_lipid" in out.columns else np.zeros(len(out), dtype=bool)
    rx_dm = pd.to_numeric(out.get("rx_antidiabetic"), errors="coerce").to_numpy(dtype=float) == 1.0 if "rx_antidiabetic" in out.columns else np.zeros(len(out), dtype=bool)
    rx_ste = pd.to_numeric(out.get("rx_systemic_steroid"), errors="coerce").to_numpy(dtype=float) == 1.0 if "rx_systemic_steroid" in out.columns else np.zeros(len(out), dtype=bool)
    mcq170m = pd.to_numeric(out.get("MCQ170M"), errors="coerce").to_numpy(dtype=float) == 1.0 if "MCQ170M" in out.columns else np.zeros(len(out), dtype=bool)
    mcq160m = pd.to_numeric(out.get("MCQ160M"), errors="coerce").to_numpy(dtype=float) == 1.0 if "MCQ160M" in out.columns else np.zeros(len(out), dtype=bool)
    bpq100d = pd.to_numeric(out.get("BPQ100D"), errors="coerce").to_numpy(dtype=float) == 1.0 if "BPQ100D" in out.columns else np.zeros(len(out), dtype=bool)
    bpq101d = pd.to_numeric(out.get("BPQ101D"), errors="coerce").to_numpy(dtype=float) == 1.0 if "BPQ101D" in out.columns else np.zeros(len(out), dtype=bool)
    diq050 = pd.to_numeric(out.get("DIQ050"), errors="coerce").to_numpy(dtype=float) == 1.0 if "DIQ050" in out.columns else np.zeros(len(out), dtype=bool)
    diq070 = pd.to_numeric(out.get("DIQ070"), errors="coerce").to_numpy(dtype=float) == 1.0 if "DIQ070" in out.columns else np.zeros(len(out), dtype=bool)

    out["rx_thyroid_drug_only"] = np.where(has_rx_names, rx_thy.astype(float), np.nan)
    out["thyroid_ever_mcq160m"] = mcq160m.astype(float)
    out["levothyroxine_or_thyroid_rx"] = (rx_thy | mcq170m).astype(float)
    out["statin_or_lipid_rx"] = (rx_lip | bpq100d | bpq101d).astype(float)
    out["antidiabetic_or_insulin_rx"] = (rx_dm | diq050 | diq070).astype(float)
    out["systemic_steroid_rx"] = np.where(has_rx_names, rx_ste.astype(float), np.nan)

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
    out["tc"] = np.where(np.isfinite(tc) & (tc > 0), tc, np.nan)
    out["hdl"] = np.where(np.isfinite(hdl) & (hdl > 0), hdl, np.nan)
    out["non_hdl"] = np.where(np.isfinite(tc) & np.isfinite(hdl), tc - hdl, np.nan)
    out["tc_hdl_ratio"] = np.where(np.isfinite(tc) & np.isfinite(hdl) & (hdl > 0), tc / hdl, np.nan)
    out["log_tg"] = np.where(np.isfinite(tg) & (tg > 0), np.log(tg), np.nan)

    # Thyroid outcomes (when present, e.g., 2011-2012 G; conventional units ng/dL, pg/mL, ug/dL)
    if "LBXTSH1" in out.columns:
        tsh = pd.to_numeric(out["LBXTSH1"], errors="coerce")
        ft4 = pd.to_numeric(out.get("LBXT4F"), errors="coerce")
        ft3 = pd.to_numeric(out.get("LBXT3F"), errors="coerce")
        tt4 = pd.to_numeric(out.get("LBXTT4"), errors="coerce")
        out["log_tsh"] = np.where(np.isfinite(tsh) & (tsh > 0), np.log(tsh), np.nan)
        out["ft4"] = np.where(np.isfinite(ft4) & (ft4 > 0), ft4, np.nan)
        out["ft3"] = np.where(np.isfinite(ft3) & (ft3 > 0), ft3, np.nan)
        out["tt4"] = np.where(np.isfinite(tt4) & (tt4 > 0), tt4, np.nan)
        out["ft3_ft4_ratio"] = np.where(
            np.isfinite(ft3) & (ft3 > 0) & np.isfinite(ft4) & (ft4 > 0), ft3 / ft4, np.nan
        )

    out.attrs.update(df.attrs)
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
