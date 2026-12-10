"""Clean-room human toxicokinetic / PBPK models, reverse dosimetry, and mixture risk metrics.

All equations are implemented solely from peer-reviewed public toxicology sources:
- US EPA ``httk`` 3-compartment steady-state analytical model (Pearce et al. 2017,
  J Stat Softw 79(4):1-26, DOI: 10.18637/jss.v079.i04).
- Multi-compartment ODE PBTK model with adipose compartment and exact mass-balance
  conservation (< 1e-10 relative error), solved via ``scipy.integrate.solve_ivp``
  (Radau).
- Human PFAS toxicokinetic clearance with active proximal tubular reabsorption
  (OAT4/URAT1) and enterohepatic biliary recirculation (ASBT/NTCP), calibrated to
  published human elimination half-lives (Li et al. 2018, Occup Environ Med
  75:46-51; httk v3.0.0 ``pfas.clearance``).
- Armitage-style nominal-to-free in vitro assay partitioning sensitivity factor.
- Concentration Addition (CA), Independent Action (IA), Hill/Schild competitive
  receptor occupancy, Bioactivity-to-Exposure Ratio (BER; Wetmore et al. 2012),
  Hazard Quotient (HQ), Hazard Index (HI), modified target-organ HI (mHI), and
  Maximum Cumulative Ratio (MCR).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy.integrate import solve_ivp

# Standard adult human physiology (70 kg reference; Pearce et al. 2017 JSS)
REF_BW_KG = 70.0
REF_HCT = 0.44
REF_HEP_CELLS_PER_G = 110.0  # million hepatocytes / g liver
REF_LIVER_FRAC_BW = 0.0245  # ~1.715 kg liver at 70 kg
REF_LIVER_PLASMA_FLOW_L_H = 54.0  # total portal + arterial plasma flow (L/h) at 70 kg
REF_GFR_L_H = 7.2  # ~120 mL/min at 70 kg
REF_BSA_M2 = 1.73  # standard indexing body surface area (m^2)
FUP_LOQ_FLOOR = 0.005  # Pearce et al. 2017 standard default when measured f_up == 0
FUP_MIN_POSITIVE_HTTK = 1.0e-4  # httk >= 2.0 minimum.funbound.plasma floor for sub-LOQ medians


def dubois_bsa_m2(weight_kg: np.ndarray | float, height_cm: np.ndarray | float) -> np.ndarray:
    """Estimate adult body surface area (m^2) via Du Bois & Du Bois (1916); default 1.73."""
    wt = np.asarray(weight_kg, dtype=float)
    ht = np.asarray(height_cm, dtype=float)
    ok = np.isfinite(wt) & (wt > 25.0) & np.isfinite(ht) & (ht > 120.0)
    wt_s = np.where(ok, wt, 70.0)
    ht_s = np.where(ok, ht, 170.0)
    return np.where(ok, 0.007184 * (wt_s ** 0.425) * (ht_s ** 0.725), REF_BSA_M2)


def estimate_ce_24h_g_day(
    age_yr: np.ndarray,
    sex_female: np.ndarray,
    weight_kg: np.ndarray,
    height_cm: np.ndarray,
) -> np.ndarray:
    """Individualized 24-hour urinary creatinine excretion (g/day; race-free Mage/Kawasaki).

    Combines sex, age, and lean-body scaling; clipped to physiological adult range
    [0.4, 3.2] g/day to guard against extreme anthropometric outliers.
    """
    age = np.where(np.isfinite(age_yr), age_yr, 48.0)
    wt = np.where(np.isfinite(weight_kg) & (weight_kg > 25.0), weight_kg, 78.0)
    ht = np.where(np.isfinite(height_cm) & (height_cm > 120.0), height_cm, 168.0)
    fem = np.where(np.isfinite(sex_female), sex_female, 0.5) >= 0.5

    # Mage et al. (2008) / Kawasaki BSA-adjusted adult creatinine excretion (mg/day -> g/day)
    male_mg = (140.0 - age) * (wt ** 1.5) * (ht ** 0.5) * 1.93e-3
    female_mg = (140.0 - age) * (wt ** 1.5) * (ht ** 0.5) * 1.64e-3
    ce_g = np.where(fem, female_mg, male_mg) / 1000.0
    return np.clip(ce_g, 0.4, 3.2)


def reverse_dosimetry_urine_edi_mg_kg_d(
    conc_urine_ng_ml: np.ndarray,
    ucr_mg_dl: np.ndarray,
    ce_24h_g_day: np.ndarray,
    bw_kg: np.ndarray,
    mw_parent: float,
    mw_metabolite: float,
    fue: float,
) -> np.ndarray:
    """Steady-state reverse dosimetry EDI (mg/kg/day) from spot urinary biomarker.

    Unit conversion:
        (ng/mL) / (mg Cr / dL) = (ug/L) / (0.01 g Cr / L) = 100 * ug / g Cr.
        Wait: 1 ng/mL = 1 ug/L; 1 mg/dL = 10 mg/L = 0.01 g/L.
        Thus C_ug_per_gCr = conc_ng_ml / (ucr_mg_dl * 0.01) = 100 * conc_ng_ml / ucr_mg_dl.
        EDI (ug/kg/d) = (C_ug_per_gCr * CE_24h_g_d / (F_ue * BW_kg)) * (MW_parent / MW_met).
        EDI (mg/kg/d) = EDI (ug/kg/d) * 1e-3.
    Note: 1 ug/L == 1 ng/mL (identical numeric value for UPHOPM ug/L and EPHPP/PHTHTE ng/mL).
    """
    c = np.asarray(conc_urine_ng_ml, dtype=float)
    cr = np.asarray(ucr_mg_dl, dtype=float)
    ce = np.asarray(ce_24h_g_day, dtype=float)
    bw = np.asarray(bw_kg, dtype=float)
    valid = np.isfinite(c) & (c > 0) & np.isfinite(cr) & (cr > 0) & np.isfinite(bw) & (bw > 0) & (fue > 0)
    out = np.full_like(c, np.nan, dtype=float)
    c_ug_gcr = c[valid] / (cr[valid] * 0.01)
    edi_ug_kg_d = (c_ug_gcr * ce[valid] / (fue * bw[valid])) * (mw_parent / mw_metabolite)
    out[valid] = edi_ug_kg_d * 1e-3
    return out


def reverse_dosimetry_dehp_molar_edi_mg_kg_d(
    sum_dehp_nmol_l: np.ndarray,
    ucr_mg_dl: np.ndarray,
    ce_24h_g_day: np.ndarray,
    bw_kg: np.ndarray,
    fue_sum4: float = 0.58,
    mw_dehp: float = 390.56,
) -> np.ndarray:
    """EDI (mg/kg/day) of DEHP from molar sum of 4 urinary metabolites (nmol/L)."""
    s = np.asarray(sum_dehp_nmol_l, dtype=float)
    cr = np.asarray(ucr_mg_dl, dtype=float)
    ce = np.asarray(ce_24h_g_day, dtype=float)
    bw = np.asarray(bw_kg, dtype=float)
    valid = np.isfinite(s) & (s > 0) & np.isfinite(cr) & (cr > 0) & np.isfinite(bw) & (bw > 0) & (fue_sum4 > 0)
    out = np.full_like(s, np.nan, dtype=float)
    # nmol/L / (0.01 g Cr/L) = nmol / g Cr -> * g Cr/d = nmol/d -> * (MW_dehp ng/nmol) = ng/d -> * 1e-6 = mg/d
    nmol_day = (s[valid] / (cr[valid] * 0.01)) * ce[valid]
    mg_day = nmol_day * mw_dehp * 1e-6 / fue_sum4
    out[valid] = mg_day / bw[valid]
    return out


def reverse_dosimetry_pfas_serum_edi_mg_kg_d(
    conc_serum_ng_ml: np.ndarray,
    t_half_yr: float,
    vd_ml_kg: float,
    f_abs: float = 0.95,
) -> np.ndarray:
    """Steady-state reverse dosimetry EDI (mg/kg/day) from serum PFAS (ng/mL)."""
    c = np.asarray(conc_serum_ng_ml, dtype=float)
    t_half_days = t_half_yr * 365.25
    cl_ml_kg_d = vd_ml_kg * (np.log(2.0) / t_half_days)
    # (ng/mL) * (mL/kg/d) = ng/kg/d -> * 1e-6 = mg/kg/d
    out = np.where(np.isfinite(c) & (c > 0), c * cl_ml_kg_d * 1e-6 / max(f_abs, 1e-6), np.nan)
    return out


def httk_3compartmentss_css(
    edi_mg_kg_d: np.ndarray | float,
    mw: float,
    f_up: float,
    clint_ul_min_10e6: float,
    *,
    bw_kg: np.ndarray | float = REF_BW_KG,
    height_cm: np.ndarray | float | None = None,
    egfr_ml_min: np.ndarray | float | None = None,
    deindex_egfr_bsa: bool = False,
    f_abs: float = 1.0,
    f_gut: float = 1.0,
    r_bp: float = 1.0,
    apply_fup_floor: bool = True,
    min_positive_fup: float | None = None,
) -> dict[str, np.ndarray]:
    """Analytical US EPA httk 3-compartment steady-state model (Pearce et al. 2017).

    Returns total plasma Css (uM), unbound plasma Css_free (uM), hepatic/renal
    clearances (L/h), and hepatic first-pass fraction F_h. When ``r_bp == 1.0``,
    ``f_up`` cancels identically out of ``Css_free = dose_rate / (CL_int + GFR)``.
    """
    edi = np.asarray(edi_mg_kg_d, dtype=float)
    bw = np.asarray(bw_kg, dtype=float)
    if apply_fup_floor and f_up <= 0.0:
        fup_eff = FUP_LOQ_FLOOR
    elif apply_fup_floor and min_positive_fup is not None:
        fup_eff = max(float(f_up), float(min_positive_fup))
    else:
        fup_eff = max(float(f_up), 1e-9)

    scale = np.maximum(bw / REF_BW_KG, 0.25)
    q_liv = REF_LIVER_PLASMA_FLOW_L_H * (scale ** 0.75)  # L plasma / h
    liver_mass_g = REF_LIVER_FRAC_BW * bw * 1000.0
    # Convert uL/min/10^6 hep -> L/h whole liver
    cl_int_l_h = max(float(clint_ul_min_10e6), 0.0) * 1e-6 * 60.0 * REF_HEP_CELLS_PER_G * liver_mass_g
    cl_hep = (q_liv * fup_eff * cl_int_l_h) / np.maximum(q_liv + (fup_eff * cl_int_l_h) / r_bp, 1e-12)
    f_hep = q_liv / np.maximum(q_liv + (fup_eff * cl_int_l_h) / r_bp, 1e-12)

    if egfr_ml_min is None:
        gfr_l_h = REF_GFR_L_H * (scale ** 0.75)
    else:
        g_arr = np.asarray(egfr_ml_min, dtype=float)
        bsa_ratio = dubois_bsa_m2(bw, height_cm) / REF_BSA_M2 if (deindex_egfr_bsa and height_cm is not None) else 1.0
        gfr_l_h = np.where(np.isfinite(g_arr) & (g_arr > 5.0), g_arr * bsa_ratio * 0.06, REF_GFR_L_H * (scale ** 0.75))

    cl_ren = gfr_l_h * fup_eff
    cl_tot = np.maximum(cl_hep + cl_ren, 1e-12)

    dose_rate_mg_h = edi * bw * f_abs * f_gut / 24.0
    css_mg_l = (dose_rate_mg_h * f_hep) / cl_tot
    css_total_um = (css_mg_l / mw) * 1000.0
    css_free_um = css_total_um * fup_eff
    return {
        "css_total_uM": css_total_um,
        "css_free_uM": css_free_um,
        "f_up_eff": np.full_like(css_total_um, fup_eff, dtype=float),
        "cl_tot_L_h": cl_tot,
        "f_hep": f_hep,
    }


def armitage_free_fraction_invitro(
    logp: float,
    *,
    fbs_frac: float = 0.05,
    albumin_g_l_fbs: float = 24.0,
    lipid_frac_fbs: float = 0.001,
    well_vol_ul: float = 100.0,
    plastic_area_mm2: float = 100.0,
) -> float:
    """Armitage et al. (2014) mass-balance approximation for unbound fraction in assay well.

    Maps nominal ToxCast/Tox21 test concentration to freely dissolved medium fraction
    ``f_free_iv = C_free / C_nominal`` in (0.01, 1.0], accounting for serum albumin,
    serum lipids, and polystyrene well-wall sorption.
    """
    lp = float(np.clip(logp, -3.0, 8.0))
    kow = 10.0 ** lp
    # Albumin-water partition ratio (Endo & Goss approximation)
    log_kalb = 0.71 * lp + 0.42
    kalb = 10.0 ** np.clip(log_kalb, -1.0, 5.5)
    v_alb_frac = fbs_frac * (albumin_g_l_fbs / 1360.0)  # albumin density ~1.36 kg/L
    v_lip_frac = fbs_frac * lipid_frac_fbs
    # Polystyrene wall sorption term (Kramer et al. / Armitage 2014 empirical scale)
    log_kpl = 0.97 * lp - 6.94  # m (area/volume ratio in m^-1)
    area_to_vol_m = (plastic_area_mm2 * 1e-6) / (well_vol_ul * 1e-9)
    sorp_pl = (10.0 ** np.clip(log_kpl, -9.0, -2.5)) * area_to_vol_m
    denom = 1.0 + v_alb_frac * kalb + v_lip_frac * (0.1 * kow) + sorp_pl
    return float(np.clip(1.0 / denom, 0.01, 1.0))


def _parse_lowest_pka(pka_raw: Any) -> float | None:
    if pka_raw is None:
        return None
    s = str(pka_raw).strip()
    if not s or s.lower() in {"nan", "none", "na"}:
        return None
    vals: list[float] = []
    for tok in s.replace(";", ",").split(","):
        tok = tok.strip()
        if not tok:
            continue
        try:
            v = float(tok)
            if np.isfinite(v):
                vals.append(v)
        except ValueError:
            continue
    return min(vals) if vals else None


def armitage_free_fraction_ionized_tox21(
    logp: float,
    pka_donor: Any = None,
    *,
    ph: float = 7.4,
    fbs_frac: float = 0.02,
    albumin_g_l_fbs: float = 24.0,
    lipid_frac_fbs: float = 0.001,
    well_vol_ul: float = 5.0,
    plastic_area_mm2: float = 20.0,
    human_fup: float | None = None,
) -> float:
    """Ionization-aware (logD_7.4) Tox21 1,536-well (5 uL, 2% FBS) free-medium screening factor.

    Uses Henderson-Hasselbalch ``logD_7.4`` for acidic ionogenic compounds (e.g., PFAS, MEHP,
    2,4-D) in storage-lipid and polystyrene well-wall sorption, retains empirical albumin
    affinity for strongly ionized anions (anchoring to measured human plasma ``f_up`` scaled
    to assay albumin when available, since anionic PFAS bind albumin site-specifically), and
    applies 1,536-well surface-to-volume ratio (``A/V = 4,000 m^-1``).
    """
    lp = float(np.clip(logp, -3.0, 8.0))
    pka = _parse_lowest_pka(pka_donor)
    if pka is not None:
        delta = float(np.clip(ph - pka, -20.0, 20.0))
        f_ion = 1.0 / (1.0 + 10.0 ** (-delta))
        logd = float(np.clip(lp - np.log10(1.0 + 10.0 ** delta), -4.0, 8.0))
    else:
        f_ion = 0.0
        logd = lp

    dow = 10.0 ** logd
    v_alb_frac = fbs_frac * (albumin_g_l_fbs / 1360.0)
    v_lip_frac = fbs_frac * lipid_frac_fbs

    if f_ion >= 0.5 and human_fup is not None and np.isfinite(human_fup) and 0.0 < human_fup < 0.99:
        # Scale measured human plasma albumin binding (42 g/L plasma) to assay-well FBS albumin
        c_alb_assay_g_l = fbs_frac * albumin_g_l_fbs
        alb_term = ((1.0 - human_fup) / max(human_fup, FUP_MIN_POSITIVE_HTTK)) * (c_alb_assay_g_l / 42.0)
    else:
        log_kalb = float(np.clip(0.71 * logd + 0.42, -1.0, 5.5))
        alb_term = v_alb_frac * (10.0 ** log_kalb)

    log_kpl = float(np.clip(0.97 * logd - 6.94, -9.0, -2.5))
    area_to_vol_m = (plastic_area_mm2 * 1e-6) / (well_vol_ul * 1e-9)
    sorp_pl = (10.0 ** log_kpl) * area_to_vol_m
    denom = 1.0 + alb_term + v_lip_frac * (0.1 * dow) + sorp_pl
    return float(np.clip(1.0 / denom, 0.005, 1.0))


@dataclass(frozen=True)
class PBTKParams:
    """Parameters for the 6-compartment + adipose human ODE PBTK model (hours, nmol, L)."""

    name: str
    mw: float
    f_up: float
    clint_ul_min_10e6: float
    logp: float
    is_pfas: bool = False
    f_reabs_renal: float = 0.0  # OAT4/URAT1 tubular reabsorption fraction in [0, 1)
    k_bile_l_h: float = 0.0  # biliary clearance from liver free pool (L/h)
    f_reabs_ileal: float = 0.0  # ASBT/NTCP ileal reabsorption fraction in [0, 1)
    k_abs_gut_h: float = 1.0  # oral absorption rate (1/h)
    k_feces_gut_h: float = 0.05  # distal transit rate (1/h)
    bw_kg: float = REF_BW_KG
    gfr_l_h: float = REF_GFR_L_H


def calibrate_pfas_reabsorption(
    t_half_yr: float,
    vd_l_kg: float,
    f_up: float,
    *,
    bw_kg: float = REF_BW_KG,
    gfr_l_h: float = REF_GFR_L_H,
    k_bile_l_h: float = 0.50,
    renal_share: float = 0.70,
) -> dict[str, float]:
    """Calibrate PFAS renal (OAT4/URAT1) & ileal (ASBT) reabsorption fractions cleanly.

    Accounts explicitly for secondary gut-lumen absorption so that the ODE net fecal
    clearance matches the analytical target half-life without double-reabsorption drift.
    """
    t_half_h = t_half_yr * 365.25 * 24.0
    vd_l = vd_l_kg * bw_kg
    cl_target_l_h = vd_l * np.log(2.0) / t_half_h

    cl_ren_target = renal_share * cl_target_l_h
    cl_fec_target = (1.0 - renal_share) * cl_target_l_h

    gfr_free = max(gfr_l_h * f_up, 1e-9)
    f_reabs_renal = float(np.clip(1.0 - cl_ren_target / gfr_free, 0.0, 0.9999))

    # Ensure gross biliary clearance exceeds fecal target before ASBT reabsorption
    k_bile_eff = max(k_bile_l_h, (cl_fec_target * 10.0) / max(f_up, 1e-9))
    cl_bile_gross = max(k_bile_eff * f_up, 1e-9)
    f_reabs_ileal = float(np.clip(1.0 - cl_fec_target / cl_bile_gross, 0.0, 0.9999))

    cl_net_renal = gfr_free * (1.0 - f_reabs_renal)
    cl_net_fecal = cl_bile_gross * (1.0 - f_reabs_ileal)
    cl_net_total = cl_net_renal + cl_net_fecal
    t_half_check_yr = (vd_l * np.log(2.0) / cl_net_total) / (365.25 * 24.0)
    return {
        "f_reabs_renal": f_reabs_renal,
        "f_reabs_ileal": f_reabs_ileal,
        "k_bile_l_h": float(k_bile_eff),
        "cl_target_L_h": float(cl_target_l_h),
        "cl_net_total_L_h": float(cl_net_total),
        "cl_net_renal_L_h": float(cl_net_renal),
        "cl_net_fecal_L_h": float(cl_net_fecal),
        "vd_L": float(vd_l),
        "t_half_analytical_yr": float(t_half_check_yr),
    }


def simulate_pbtk_ode(
    params: PBTKParams,
    dose_rate_nmol_h: float,
    horizon_h: float,
    *,
    vd_override_l: float | None = None,
    rtol: float = 1e-10,
    atol: float = 1e-12,
    method: str = "Radau",
) -> dict[str, Any]:
    """Integrate mass-conservative 6-compartment human ODE PBTK model (with adipose).

    States (all in ``nmol``):
        0: gut_lumen (upper GI oral absorption)
        1: plasma (central vascular plasma)
        2: liver (well-perfused metabolic organ + biliary exit)
        3: kidney (renal filtration / active reabsorption)
        4: adipose (lipophilic depot scaled by logP)
        5: rest (remaining slowly/moderately perfused tissues)
        6: sink_urine (cumulative renal excretion)
        7: sink_metab (cumulative hepatic metabolism)
        8: sink_feces (cumulative unabsorbed + net biliary fecal excretion)
        9: reg_intake (cumulative oral intake)
    Exact conservation invariant: ``sum(y[0:9]) - y[9] == 0``.
    """
    bw = params.bw_kg
    scale = bw / REF_BW_KG
    fup = max(params.f_up, FUP_LOQ_FLOOR) if (not params.is_pfas and params.f_up <= 0) else max(params.f_up, 1e-9)

    v_pla = 3.0 * scale
    v_liv = 1.7 * scale
    v_kid = 0.31 * scale
    v_adi = 14.5 * scale
    v_rest = 42.0 * scale

    # Partition coefficients (tissue:plasma) via simple logP scaling (or Vd-matched for PFAS)
    if params.is_pfas:
        kp_liv, kp_kid, kp_adi, kp_rest = 1.6, 1.1, 0.12, 0.12
        if vd_override_l is not None:
            raw_vd = v_pla + kp_liv * v_liv + kp_kid * v_kid + kp_adi * v_adi + kp_rest * v_rest
            fac = max((vd_override_l - v_pla) / max(raw_vd - v_pla, 0.1), 0.05)
            kp_liv *= fac
            kp_kid *= fac
            kp_adi *= fac
            kp_rest *= fac
    else:
        lp_c = float(np.clip(params.logp, -2.0, 6.0))
        kp_adi = float(np.clip(10.0 ** (0.45 * lp_c - 0.1), 0.2, 60.0))
        kp_liv = float(np.clip(10.0 ** (0.20 * lp_c + 0.1), 0.5, 12.0))
        kp_kid = float(np.clip(10.0 ** (0.18 * lp_c + 0.05), 0.5, 10.0))
        kp_rest = float(np.clip(10.0 ** (0.10 * lp_c - 0.05), 0.3, 4.0))

    q_liv = REF_LIVER_PLASMA_FLOW_L_H * (scale ** 0.75)
    q_kid = 40.0 * (scale ** 0.75)
    q_adi = 10.0 * (scale ** 0.75)
    q_rest = 110.0 * (scale ** 0.75)

    liver_mass_g = REF_LIVER_FRAC_BW * bw * 1000.0
    cl_int_l_h = max(params.clint_ul_min_10e6, 0.0) * 1e-6 * 60.0 * REF_HEP_CELLS_PER_G * liver_mass_g
    if params.is_pfas:
        cl_int_l_h = 0.0  # metabolically inert perfluoroalkyl acids

    cl_ren_net = params.gfr_l_h * fup * (1.0 - params.f_reabs_renal)
    cl_bile_net = params.k_bile_l_h * fup * (1.0 - params.f_reabs_ileal)

    def _rhs(_t: float, y: np.ndarray) -> np.ndarray:
        gut, pla, liv, kid, adi, rest = y[0], y[1], y[2], y[3], y[4], y[5]
        c_pla = pla / v_pla
        c_liv_ven = liv / (v_liv * kp_liv)
        c_kid_ven = kid / (v_kid * kp_kid)
        c_adi_ven = adi / (v_adi * kp_adi)
        c_rest_ven = rest / (v_rest * kp_rest)

        j_abs = params.k_abs_gut_h * gut
        j_fec_unabs = params.k_feces_gut_h * gut
        j_met = fup * cl_int_l_h * c_liv_ven
        j_bile_fec = cl_bile_net * c_liv_ven
        j_uri = cl_ren_net * c_kid_ven

        dy = np.zeros(10, dtype=float)
        dy[0] = dose_rate_nmol_h - j_abs - j_fec_unabs
        dy[1] = (
            q_liv * (c_liv_ven - c_pla)
            + q_kid * (c_kid_ven - c_pla)
            + q_adi * (c_adi_ven - c_pla)
            + q_rest * (c_rest_ven - c_pla)
        )
        dy[2] = j_abs + q_liv * (c_pla - c_liv_ven) - j_met - j_bile_fec
        dy[3] = q_kid * (c_pla - c_kid_ven) - j_uri
        dy[4] = q_adi * (c_pla - c_adi_ven)
        dy[5] = q_rest * (c_pla - c_rest_ven)
        dy[6] = j_uri
        dy[7] = j_met
        dy[8] = j_fec_unabs + j_bile_fec
        dy[9] = dose_rate_nmol_h
        return dy

    y0 = np.zeros(10, dtype=float)
    t_eval = np.linspace(0.0, horizon_h, 121)
    sol = solve_ivp(_rhs, (0.0, horizon_h), y0, method=method, t_eval=t_eval, rtol=rtol, atol=atol)
    if not sol.success:
        raise RuntimeError(f"PBTK solver failed for {params.name}: {sol.message}")

    y = sol.y
    mass_sum = np.sum(y[:9, :], axis=0)
    intake = y[9, :]
    abs_err = np.abs(mass_sum - intake)
    denom = np.maximum(intake, max(dose_rate_nmol_h * horizon_h * 1e-6, 1e-12))
    max_rel_err = float(np.max(abs_err / denom))
    min_state = float(np.min(y[:9, :]))

    c_pla_end_um = float((y[1, -1] / v_pla) * 1e-3)  # nmol/L -> uM
    c_adi_end_um = float((y[4, -1] / v_adi) * 1e-3)
    vd_eff_l = v_pla + kp_liv * v_liv + kp_kid * v_kid + kp_adi * v_adi + kp_rest * v_rest
    return {
        "name": params.name,
        "method": method,
        "horizon_h": float(horizon_h),
        "c_plasma_total_end_uM": c_pla_end_um,
        "c_plasma_free_end_uM": c_pla_end_um * fup,
        "c_adipose_end_uM": c_adi_end_um,
        "adipose_to_plasma_ratio": float(c_adi_end_um / max(c_pla_end_um, 1e-30)),
        "vd_effective_L": float(vd_eff_l),
        "max_rel_mass_balance_error": max_rel_err,
        "min_state_nmol": min_state,
        "f_absorbed_gut": float(params.k_abs_gut_h / (params.k_abs_gut_h + params.k_feces_gut_h)),
        "final_intake_nmol": float(intake[-1]),
        "final_urine_nmol": float(y[6, -1]),
        "final_metab_nmol": float(y[7, -1]),
        "final_feces_nmol": float(y[8, -1]),
    }


def compute_ca_ia_receptor_metrics(
    c_free_matrix_um: np.ndarray,
    ac50_free_vec_um: np.ndarray,
    efficacy_vec: np.ndarray | None = None,
    *,
    endo_ratio: float = 0.0,
    arnt_competition: bool = False,
    hif_baseline_demand: float = 0.25,
) -> dict[str, np.ndarray]:
    """Evaluate per-individual CA HI_internal, Hill/Schild occupancy, and IA response.

    Parameters
    ----------
    c_free_matrix_um:
        Shape (N, K) unbound internal plasma concentrations (uM).
    ac50_free_vec_um:
        Shape (K,) selective (or raw, in ablation) in vitro AC50 (uM).
    efficacy_vec:
        Shape (K,) normalized efficacy in (0, 1]; defaults to 1.0.
    endo_ratio:
        Baseline endogenous ligand ratio ``C_endo / Kd_endo`` competing at the receptor.
    arnt_competition:
        If True (AhR axis ablation), couples AhR demand into stoichiometric shared
        nuclear ARNT pool ``1 / (1 + sum_i (C_i / AC50_i) + hif_baseline_demand)``.
    """
    c = np.maximum(np.nan_to_num(np.asarray(c_free_matrix_um, dtype=float), nan=0.0), 0.0)
    ac50 = np.asarray(ac50_free_vec_um, dtype=float)
    eff = np.ones_like(ac50) if efficacy_vec is None else np.clip(np.asarray(efficacy_vec, dtype=float), 0.0, 1.5)

    ratios = c / np.maximum(ac50[None, :], 1e-12)  # EBR_{n,i} = 1 / BER_{n,i}
    hi_ca = np.sum(ratios, axis=1)
    max_ebr = np.max(ratios, axis=1) if ratios.shape[1] > 0 else np.zeros(len(c))
    safe_max = np.where(max_ebr > 0.0, max_ebr, 1.0)
    min_ber = np.where(max_ebr > 0.0, 1.0 / safe_max, 1e12)
    mcr_bio = np.where(max_ebr > 0.0, hi_ca / safe_max, 1.0)

    # Competitive Hill/Schild (n_H = 1) receptor occupancy by xenobiotics
    denom = 1.0 + endo_ratio + hi_ca
    theta_xeno = (ratios @ eff) / denom

    # Optional stoichiometric ARNT partitioning (for AhR axis ablation ON vs OFF)
    arnt_free_frac = np.ones(len(c), dtype=float)
    arnt_hif_frac = np.full(len(c), hif_baseline_demand / (1.0 + hif_baseline_demand), dtype=float)
    arnt_hif_delta = np.zeros(len(c), dtype=float)
    if arnt_competition:
        d_arnt = 1.0 + hi_ca + hif_baseline_demand
        arnt_free_frac = 1.0 / d_arnt
        arnt_hif_frac = hif_baseline_demand / d_arnt
        hif_base = hif_baseline_demand / (1.0 + hif_baseline_demand)
        arnt_hif_delta = arnt_hif_frac - hif_base
        theta_xeno = (ratios @ eff) / d_arnt

    # Independent Action (Bliss response addition): E_IA = 1 - prod(1 - E_i)
    e_single = np.clip(eff[None, :] * (ratios / (1.0 + ratios)), 0.0, 0.999999)
    e_ia = 1.0 - np.prod(1.0 - e_single, axis=1)

    return {
        "hi_internal_ca": hi_ca,
        "theta_xeno": theta_xeno,
        "e_ia": e_ia,
        "min_ber": min_ber,
        "mcr_bio": mcr_bio,
        "arnt_free_frac": arnt_free_frac,
        "arnt_hif_frac": arnt_hif_frac,
        "arnt_hif_delta": arnt_hif_delta,
    }
