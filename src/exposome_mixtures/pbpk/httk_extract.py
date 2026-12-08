"""Download CRAN httk 3.0.0 source archive and extract human TK parameters to CSV.

Supports the normalized relational schema introduced in ``httk`` v3.0.0
(``chemicals``, ``chemprop``, ``invitrotk``, ``refs``, ``pfas.clearance``)
inside ``httk/data/Tables.RData``.
"""

from __future__ import annotations

import io
import math
import tarfile
import warnings
from pathlib import Path
from typing import Any

import pandas as pd
import rdata

from exposome_mixtures.io_provenance import download_file, write_manifest_sha256

HTTK_CRAN_URL = "https://cran.r-project.org/src/contrib/httk_3.0.0.tar.gz"
HTTK_ARCHIVE_URL = "https://cran.r-project.org/src/contrib/Archive/httk/httk_3.0.0.tar.gz"

TARGET_DTXSIDS: dict[str, tuple[str, str]] = {
    "DTXSID8031865": ("PFOA", "335-67-1"),
    "DTXSID3031864": ("PFOS", "1763-23-1"),
    "DTXSID8031863": ("PFNA", "375-95-1"),
    "DTXSID7040150": ("PFHxS", "355-46-4"),
    "DTXSID3031860": ("PFDA", "335-76-2"),
    "DTXSID8047553": ("PFUnDA", "2058-94-8"),
    "DTXSID10624392": ("MeFOSAA", "2355-31-9"),
    "DTXSID7020182": ("BPA", "80-05-7"),
    "DTXSID3022409": ("BPS", "80-09-1"),
    "DTXSID9022445": ("BPF", "620-92-8"),
    "DTXSID3022405": ("BP3", "131-57-7"),
    "DTXSID5032498": ("TCS", "3380-34-5"),
    "DTXSID4022529": ("MPB", "99-76-3"),
    "DTXSID9022528": ("EPB", "120-47-8"),
    "DTXSID4022527": ("PPB", "94-13-3"),
    "DTXSID7025003": ("DCP25", "583-78-8"),
    "DTXSID7020439": ("DCP24", "120-83-2"),
    "DTXSID5020607": ("DEHP", "117-81-7"),
    "DTXSID2025680": ("MEHP", "4376-20-9"),
    "DTXSID2021781": ("DBP", "84-74-2"),
    "DTXSID4040002": ("MBP", "131-70-4"),
    "DTXSID3020205": ("BBzP", "85-68-7"),
    "DTXSID9043938": ("MBzP", "2528-16-7"),
    "DTXSID7021780": ("DEP", "84-66-2"),
    "DTXSID3052696": ("MEP", "2306-33-4"),
    "DTXSID9022522": ("DiBP", "84-69-5"),
    "DTXSID5052701": ("MiBP", "30833-53-5"),
    "DTXSID8025121": ("DiNP", "28553-12-0"),
    "DTXSID4020458": ("Chlorpyrifos", "2921-88-2"),
    "DTXSID7038317": ("TCPy", "6515-38-4"),
    "DTXSID0020442": ("D24", "94-75-7"),
    "DTXSID8022292": ("Permethrin", "52645-53-1"),
    "DTXSID8020381": ("Deltamethrin", "52918-63-5"),
    "DTXSID1038321": ("PBA3", "3739-38-6"),
    "DTXSID1024122": ("Glyphosate", "1071-83-6"),
    "DTXSID5032442": ("Imidacloprid", "138261-41-3"),
    "DTXSID0034300": ("Acetamiprid", "135410-20-7"),
    "DTXSID9020112": ("Atrazine", "1912-24-9"),
    "DTXSID0021834": ("pNP", "100-02-7"),
}


def _parse_median_numeric(val: Any) -> float | None:
    """Parse httk scalar or comma-separated Bayesian distribution string."""
    if val is None or pd.isna(val):
        return None
    if isinstance(val, (int, float)):
        f = float(val)
        return f if math.isfinite(f) else None
    text = str(val).strip()
    if not text or text.lower() in {"na", "<na>", "nan", "null", "none", "inf", "-inf"}:
        return None
    first = text.split(",")[0].strip().lstrip("<")
    try:
        f = float(first)
        return f if math.isfinite(f) else None
    except ValueError:
        return None


def _clean_str(val: Any) -> str:
    if val is None or pd.isna(val):
        return ""
    s = str(val).strip()
    return "" if s.lower() in {"nan", "<na>", "none", "na", "null", "inf", "-inf"} else s


def extract_httk_v3(repo_root: Path) -> Path:
    """Download httk_3.0.0.tar.gz if needed, seal manifest, and export CSV."""
    raw_dir = repo_root / "data" / "raw_exp3"
    tar_path = raw_dir / "httk_3.0.0.tar.gz"
    try:
        rec = download_file(HTTK_CRAN_URL, tar_path, repo_root=repo_root, timeout=180.0)
    except Exception:
        rec = download_file(HTTK_ARCHIVE_URL, tar_path, repo_root=repo_root, timeout=180.0)

    write_manifest_sha256(
        [tar_path],
        repo_root / "data" / "curated" / "manifest_raw_exp3_sha256.json",
        repo_root=repo_root,
        records_by_rel={rec["relative_path"]: rec},
        extra_metadata={"source": "CRAN httk 3.0.0 source tarball", "dataset": "exp3_raw"},
    )

    with tarfile.open(tar_path, "r:gz") as tf:
        buf = tf.extractfile("httk/data/Tables.RData").read()

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        parsed = rdata.parser.parse_data(buf)
        converted = rdata.conversion.convert(parsed)

    tbl = converted["chem.physical_and_invitro.data"]
    chems: pd.DataFrame = tbl["chemicals"].copy()
    chems.columns = [str(c) for c in chems.columns]
    props: pd.DataFrame = tbl["chemprop"].copy()
    props.columns = [str(c) for c in props.columns]
    ivt: pd.DataFrame = tbl["invitrotk"].copy()
    ivt.columns = [str(c) for c in ivt.columns]
    refs: pd.DataFrame = tbl["refs"].copy()
    refs.columns = [str(c) for c in refs.columns]
    ref_map = {int(r["ref_id"]): _clean_str(r["reference"]) for _, r in refs.iterrows() if pd.notna(r["ref_id"])}

    pfas_cl = converted.get("pfas.clearance")
    if isinstance(pfas_cl, pd.DataFrame):
        pfas_cl = pfas_cl.copy()
        pfas_cl.columns = [str(c) for c in pfas_cl.columns]
        pfas_hum = pfas_cl[pfas_cl["Species"].astype(str).str.lower() == "human"].copy()
    else:
        pfas_hum = pd.DataFrame()

    # Optional in-silico QSPR fallback (dawson2021 / pradeep2020) when measured value absent
    qspr_dfs: list[tuple[str, pd.DataFrame]] = []
    for qname in ("dawson2021", "pradeep2020", "sipes2017"):
        qobj = converted.get(qname)
        if isinstance(qobj, pd.DataFrame):
            qdf = qobj.copy()
            qdf.columns = [str(c) for c in qdf.columns]
            qspr_dfs.append((qname, qdf))

    # Index chemprop and invitrotk by chem_id_fk
    props_by_id = {int(k): g for k, g in props.groupby("chem_id_fk")}
    ivt_hum = ivt[ivt["species"].astype(str).str.lower() == "human"]
    ivt_by_id = {int(k): g for k, g in ivt_hum.groupby("chem_id_fk")}

    dtx_s = chems["DTXSID"].astype(str).str.strip()
    cas_s = chems["CASRN"].astype(str).str.strip()

    rows: list[dict[str, Any]] = []
    for dtxsid, (short_id, casrn) in TARGET_DTXSIDS.items():
        m = dtx_s == dtxsid
        if not m.any():
            m = cas_s == casrn
        cid: int | None = None
        formula = ""
        if m.any():
            cr = chems.loc[m].iloc[0]
            cid = int(cr["chem_id"])
            formula = _clean_str(cr["Formula"])

        prop_vals: dict[str, str] = {}
        if cid is not None and cid in props_by_id:
            for _, pr in props_by_id[cid].iterrows():
                pk = _clean_str(pr["property"])
                pv = _clean_str(pr["value"])
                if pk and pv and pk not in prop_vals:
                    prop_vals[pk] = pv

        fup_raw, fup_val, fup_ref, fup_src = "", None, "", ""
        clint_raw, clint_val, clint_ref, clint_src = "", None, "", ""
        if cid is not None and cid in ivt_by_id:
            g = ivt_by_id[cid]
            for _, ir in g.iterrows():
                pname = _clean_str(ir["parameter"])
                ptype = _clean_str(ir["type"])
                pval = _clean_str(ir["value"])
                rid = int(ir["ref_id_fk"]) if pd.notna(ir["ref_id_fk"]) else -1
                rtxt = ref_map.get(rid, "")
                if pname == "Funbound.plasma" and pval:
                    num = _parse_median_numeric(pval)
                    if num is not None and (fup_val is None or ptype == "measured"):
                        fup_raw, fup_val, fup_ref, fup_src = pval, num, rtxt, ptype or "httk_invitrotk"
                elif pname == "Clint" and pval:
                    num = _parse_median_numeric(pval)
                    if num is not None and (clint_val is None or ptype == "measured"):
                        clint_raw, clint_val, clint_ref, clint_src = pval, num, rtxt, ptype or "httk_invitrotk"

        # QSPR fallback strictly flagged as in_silico when measured human data missing
        for qname, qdf in qspr_dfs:
            if fup_val is not None and clint_val is not None:
                break
            dcol = next((c for c in qdf.columns if c.upper() == "DTXSID"), None)
            ccol = next((c for c in qdf.columns if c.upper() in {"CAS", "CASRN"}), None)
            qm = pd.Series(False, index=qdf.index)
            if dcol:
                qm = qdf[dcol].astype(str).str.strip() == dtxsid
            if not qm.any() and ccol:
                qm = qdf[ccol].astype(str).str.strip() == casrn
            if not qm.any():
                continue
            qr = qdf.loc[qm].iloc[0]
            if fup_val is None:
                fc = next((c for c in qdf.columns if "fup" in c.lower() or "funbound" in c.lower()), None)
                if fc:
                    num = _parse_median_numeric(qr[fc])
                    if num is not None and 0.0 < num <= 1.0:
                        fup_val, fup_raw, fup_ref, fup_src = num, _clean_str(qr[fc]), f"httk::{qname}", "qspr"
            if clint_val is None:
                clc = next((c for c in qdf.columns if "clint" in c.lower() and "p" not in c.lower().replace("plasma", "")), None)
                if clc:
                    num = _parse_median_numeric(qr[clc])
                    if num is not None and num >= 0.0:
                        clint_val, clint_raw, clint_ref, clint_src = num, _clean_str(qr[clc]), f"httk::{qname}", "qspr"

        # Sex-specific human PFAS clearance directly from httk pfas.clearance
        hl_f, hl_m, vd_l_kg, cl_l_h_kg, pfas_ref = None, None, None, None, ""
        if not pfas_hum.empty:
            pm = pfas_hum["DTXSID"].astype(str).str.strip() == dtxsid
            if pm.any():
                subp = pfas_hum.loc[pm]
                pf = subp[subp["Sex"].astype(str).str.lower() == "female"]
                pmale = subp[subp["Sex"].astype(str).str.lower() == "male"]
                if not pf.empty:
                    hl_f = _parse_median_numeric(pf.iloc[0]["HalfLifeHours"])
                if not pmale.empty:
                    hl_m = _parse_median_numeric(pmale.iloc[0]["HalfLifeHours"])
                vd_l_kg = _parse_median_numeric(subp["VdLpkgbw"].median())
                cl_l_h_kg = _parse_median_numeric(subp["ClLphpkgbw"].median())
                pfas_ref = _clean_str(subp.iloc[0]["HlReference"])

        rows.append(
            {
                "short_id": short_id,
                "dtxsid": dtxsid,
                "casrn": casrn,
                "in_httk_v3": cid is not None,
                "formula": formula,
                "MW": _parse_median_numeric(prop_vals.get("MW")),
                "logP": _parse_median_numeric(prop_vals.get("logP")),
                "logWSol": _parse_median_numeric(prop_vals.get("logWSol")),
                "logMA": _parse_median_numeric(prop_vals.get("logMA")),
                "pKa_Donor": prop_vals.get("pKa_Donor", ""),
                "pKa_Accept": prop_vals.get("pKa_Accept", ""),
                "Human.Funbound.plasma": fup_val,
                "fup_raw": fup_raw,
                "fup_source_type": fup_src,
                "fup_reference": fup_ref,
                "Human.Clint": clint_val,
                "clint_raw": clint_raw,
                "clint_source_type": clint_src,
                "clint_reference": clint_ref,
                "pfas_hl_female_hr": hl_f,
                "pfas_hl_male_hr": hl_m,
                "pfas_vd_L_kg": vd_l_kg,
                "pfas_cl_L_h_kg": cl_l_h_kg,
                "pfas_hl_reference": pfas_ref,
            }
        )

    out_df = pd.DataFrame(rows)
    out_path = repo_root / "data" / "curated" / "httk_v3_parameters.csv"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    buf_csv = io.StringIO()
    out_df.to_csv(buf_csv, index=False, na_rep="")
    out_path.write_text(buf_csv.getvalue(), encoding="utf-8")
    return out_path
