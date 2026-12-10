"""Unit and integration tests for EXP-3 httk v3.0.0, PBPK ODE mass balance, and BER/CA/IA."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from exposome_mixtures.io_provenance import parse_utc_iso, read_json_strict
from exposome_mixtures.pbpk.models import (
    FUP_MIN_POSITIVE_HTTK,
    PBTKParams,
    armitage_free_fraction_invitro,
    armitage_free_fraction_ionized_tox21,
    calibrate_pfas_reabsorption,
    compute_ca_ia_receptor_metrics,
    dubois_bsa_m2,
    estimate_ce_24h_g_day,
    httk_3compartmentss_css,
    reverse_dosimetry_dehp_molar_edi_mg_kg_d,
    reverse_dosimetry_pfas_serum_edi_mg_kg_d,
    reverse_dosimetry_urine_edi_mg_kg_d,
    simulate_pbtk_ode,
)

REPO_ROOT = Path(__file__).resolve().parents[1]


def test_curated_regulatory_benchmarks_and_httk_tables() -> None:
    bench = pd.read_csv(REPO_ROOT / "data" / "curated" / "regulatory_benchmarks_2026.csv")
    bm = {str(r["chemical_id"]): r for _, r in bench.iterrows()}
    assert np.isclose(bm["PFOA"]["hbgv_current_mg_kg_d"], 3.0e-8)
    assert np.isclose(bm["PFOS"]["hbgv_current_mg_kg_d"], 1.0e-7)
    assert np.isclose(bm["PFDA"]["hbgv_current_mg_kg_d"], 2.0e-9)
    assert np.isclose(bm["PFHxS"]["hbgv_current_mg_kg_d"], 4.0e-10)
    assert np.isclose(bm["PFHxS"]["hbgv_legacy_mg_kg_d"], 2.0e-5)
    assert np.isclose(bm["BPA"]["hbgv_current_mg_kg_d"], 2.0e-7)
    assert np.isclose(bm["BPA"]["hbgv_legacy_mg_kg_d"], 0.05)
    assert np.isclose(bm["D24"]["hbgv_current_mg_kg_d"], 0.21)
    assert np.isclose(bm["D24"]["hbgv_legacy_mg_kg_d"], 0.005)
    assert np.isclose(bm["BP3"]["fue_mean"], 0.01)
    assert np.isclose(bm["BP3"]["fue_systemic_mean"], 0.10)
    assert np.isclose(bm["BP3"]["hbgv_systemic_alt_mg_kg_d"], 0.679)
    assert {"benchmark_tier", "jurisdiction", "fue_systemic_mean", "hbgv_systemic_alt_mg_kg_d"}.issubset(bench.columns)
    for proxy_id in ("BPS", "BP3", "PPB", "DiBP"):
        assert bm[proxy_id]["benchmark_tier"] == "screening_or_proxy"

    httk_path = REPO_ROOT / "data" / "curated" / "httk_v3_parameters.csv"
    assert httk_path.is_file()
    hk = pd.read_csv(httk_path)
    assert int(hk["in_httk_v3"].sum()) >= 35
    pfoa_row = hk[hk["short_id"] == "PFOA"].iloc[0]
    assert 1e-4 < float(pfoa_row["Human.Funbound.plasma"]) < 0.02
    assert float(pfoa_row["pfas_hl_male_hr"]) > 15000.0


def test_reverse_dosimetry_units_and_scaling() -> None:
    ce = estimate_ce_24h_g_day(np.array([40.0, 40.0]), np.array([0.0, 1.0]), np.array([80.0, 65.0]), np.array([175.0, 162.0]))
    assert ce[0] > ce[1]
    assert np.all((ce >= 0.4) & (ce <= 3.2))

    # 1.0 ng/mL (= 1 ug/L) in 100 mg/dL (= 1.0 g/L) creatinine -> 1.0 ug/g Cr
    # With CE=1.5 g/d, BW=75 kg, Fue=1.0, MW ratio=1 -> 0.02 ug/kg/d = 2e-5 mg/kg/d
    edi = reverse_dosimetry_urine_edi_mg_kg_d(
        np.array([1.0]), np.array([100.0]), np.array([1.5]), np.array([75.0]), 228.29, 228.29, 1.0
    )
    assert np.isclose(edi[0], 2.0e-5, rtol=1e-12)

    edi_dehp = reverse_dosimetry_dehp_molar_edi_mg_kg_d(
        np.array([100.0]), np.array([100.0]), np.array([1.5]), np.array([75.0]), fue_sum4=0.58, mw_dehp=390.56
    )
    assert edi_dehp[0] > 0 and np.isfinite(edi_dehp[0])

    # PFOA 1.5 ng/mL, t1/2=2.7 yr, Vd=170 mL/kg, F_abs=1.0
    edi_pfoa = reverse_dosimetry_pfas_serum_edi_mg_kg_d(np.array([1.5]), 2.7, 170.0, f_abs=1.0)
    expected = 1.5 * 170.0 * (np.log(2.0) / (2.7 * 365.25)) * 1e-6
    assert np.isclose(edi_pfoa[0], expected, rtol=1e-12)


def test_httk_3compartmentss_and_armitage_monotonicity() -> None:
    low_cl = httk_3compartmentss_css(1e-3, 228.29, 0.04, 5.0)
    hi_cl = httk_3compartmentss_css(1e-3, 228.29, 0.04, 100.0)
    assert float(low_cl["css_free_uM"]) > float(hi_cl["css_free_uM"])
    assert np.isclose(float(low_cl["css_free_uM"]), 0.04 * float(low_cl["css_total_uM"]))

    # Zero f_up invokes Pearce 2017 LOQ floor 0.005
    zero_fup = httk_3compartmentss_css(1e-3, 390.56, 0.0, 2.6, apply_fup_floor=True)
    assert np.isclose(float(zero_fup["f_up_eff"]), 0.005)

    # Positive f_up floor (httk 1e-4), DuBois BSA de-indexing, and gut first-pass scaling
    bsa_ref = float(dubois_bsa_m2(70.0, 170.0))
    assert 1.75 < bsa_ref < 1.88
    floored = httk_3compartmentss_css(1e-3, 312.36, 3.22e-6, 427.0, apply_fup_floor=True, min_positive_fup=FUP_MIN_POSITIVE_HTTK)
    assert np.isclose(float(floored["f_up_eff"]), FUP_MIN_POSITIVE_HTTK)
    fg1 = httk_3compartmentss_css(1e-3, 228.29, 0.04, 20.0, f_gut=1.0)
    fg02 = httk_3compartmentss_css(1e-3, 228.29, 0.04, 20.0, f_gut=0.02)
    assert np.isclose(float(fg02["css_free_uM"]), 0.02 * float(fg1["css_free_uM"]))
    deidx = httk_3compartmentss_css(1e-3, 228.29, 0.04, 0.0, bw_kg=100.0, egfr_ml_min=90.0, height_cm=185.0, deindex_egfr_bsa=True)
    raw_idx = httk_3compartmentss_css(1e-3, 228.29, 0.04, 0.0, bw_kg=100.0, egfr_ml_min=90.0, height_cm=185.0, deindex_egfr_bsa=False)
    assert float(deidx["css_free_uM"]) < float(raw_idx["css_free_uM"])

    # Armitage free fraction declines with increasing lipophilicity; ionized Tox21 stays bounded
    f_hydro = armitage_free_fraction_invitro(-1.0)
    f_mid = armitage_free_fraction_invitro(3.0)
    f_lipo = armitage_free_fraction_invitro(6.5)
    assert 1.0 >= f_hydro >= f_mid >= f_lipo >= 0.01
    f_pfoa_ion = armitage_free_fraction_ionized_tox21(3.106, "-4.2", human_fup=0.00224)
    assert 0.0 < f_pfoa_ion <= 1.0


def test_pbtk_ode_mass_balance_and_pfas_analytical_consistency() -> None:
    # 1. Persistent PFAS with calibrated renal + ileal reabsorption
    cal = calibrate_pfas_reabsorption(t_half_yr=2.7, vd_l_kg=0.17, f_up=0.00224)
    assert np.isclose(cal["t_half_analytical_yr"], 2.7, rtol=1e-6)
    pp = PBTKParams(
        name="PFOA_test",
        mw=414.07,
        f_up=0.00224,
        clint_ul_min_10e6=0.0,
        logp=3.1,
        is_pfas=True,
        f_reabs_renal=cal["f_reabs_renal"],
        k_bile_l_h=cal["k_bile_l_h"],
        f_reabs_ileal=cal["f_reabs_ileal"],
    )
    dose = 0.01
    hor = 5.0 * 2.7 * 365.25 * 24.0
    sim = simulate_pbtk_ode(pp, dose, hor, vd_override_l=cal["vd_L"], method="Radau")
    assert sim["max_rel_mass_balance_error"] < 1e-10
    assert sim["min_state_nmol"] >= -1e-10
    # Verify ODE matches analytical steady-state formula (no double-reabsorption drift!)
    expected_um = ((dose * sim["f_absorbed_gut"]) / cal["cl_net_total_L_h"]) * 1e-3 * (1.0 - 2.0 ** -5)
    assert abs(sim["c_plasma_total_end_uM"] - expected_um) / expected_um < 0.02

    # 2. Lipophilic non-persistent chemical with adipose compartment
    pp_cpf = PBTKParams(name="CPF_test", mw=350.59, f_up=0.008, clint_ul_min_10e6=2.6, logp=4.96, is_pfas=False)
    sim_cpf = simulate_pbtk_ode(pp_cpf, 1.0, 720.0, method="Radau")
    assert sim_cpf["max_rel_mass_balance_error"] < 1e-10
    assert sim_cpf["adipose_to_plasma_ratio"] > 5.0


def test_ca_ia_and_arnt_pool_conservation() -> None:
    c = np.array([[0.01, 0.02], [1.0, 2.0]])
    ac50 = np.array([1.0, 2.0])
    off = compute_ca_ia_receptor_metrics(c, ac50, arnt_competition=False)
    on = compute_ca_ia_receptor_metrics(c, ac50, arnt_competition=True, hif_baseline_demand=0.25)

    assert np.allclose(off["hi_internal_ca"], [0.02, 2.0])
    assert np.allclose(off["min_ber"], [100.0, 1.0])
    assert np.all(off["hi_internal_ca"] >= off["e_ia"])
    # Conservation: free + AhR:ARNT + HIF:ARNT == 1.0
    ahr_frac = on["theta_xeno"]  # since efficacy defaults to 1.0
    assert np.allclose(on["arnt_free_frac"] + ahr_frac + on["arnt_hif_frac"], 1.0, atol=1e-14)
    # At low exposure (0.02), HIF shift is tiny
    assert abs(on["arnt_hif_delta"][0]) < 0.01


def test_exp3_output_invariants_when_present() -> None:
    p3 = REPO_ROOT / "results" / "exp3_pbpk_ber_ablations.json"
    if not p3.is_file():
        pytest.skip("results/exp3_pbpk_ber_ablations.json not generated yet")
    d3 = read_json_strict(p3)
    pv = REPO_ROOT / "results" / "exp1_validation_2017_2018_oneshot.json"
    if pv.is_file():
        dv = read_json_strict(pv)
        assert parse_utc_iso(dv["validation_oneshot_eval_utc"]) < parse_utc_iso(d3["exp3_eval_utc"])

    for cname, cv in d3["ode_pbtk_radau_verification"].items():
        assert cv["mass_balance_pass_1e_10"] is True, f"ODE mass balance failed for {cname}"
        assert cv["ode_simulation"]["max_rel_mass_balance_error"] < 1e-10

    gsa = d3["global_sensitivity_analysis"]
    assert gsa["sobol_base_N"] == 2048
    assert gsa["lhs_prcc_N"] == 2000
    assert set(d3["pooled_2015_2018"]["ablations"].keys()) >= {
        "A1_arnt_competition_ON",
        "A2_no_albumin_binding_fup_1",
        "A2b_unfloored_fup_no_binding",
        "A3_unfiltered_cytotox_burst_fup",
        "A4_hbgv_current_vs_legacy_delta_pct_hi_ge_1",
    }
    assert d3["preregistration_lock_verified"] is True
    pool = d3["pooled_2015_2018"]
    assert pool["a3_monotonicity_check"]["n_potency_inversions"] == 0
    assert pool["a3_monotonicity_check"]["n_participant_ber_inversions"] == 0
    assert pool["ablations"]["A3_unfiltered_cytotox_burst_fup"]["global_min_ber"]["p50"] <= pool["bioactivity_primary_selective_fup"]["global_min_ber"]["p50"] + 1e-9
    assert pool["bioactivity_primary_selective_fup"]["global_e_ia_differs_from_ca_hill"] is True
    assert pool["regulatory_risk"]["efsa_2019_phthalates_group_hq"]["n"] < pool["n_domain"]
    cmp_j = d3["clinical_explanatory_comparison_validation_J"]
    assert cmp_j["continuous_bh_fdr_summary"]["m_total"] == 30
    first_oid = next(iter(cmp_j["continuous_models"]))
    first_pred = next(iter(cmp_j["continuous_models"][first_oid]))
    assert "q_bh_all30" in cmp_j["continuous_models"][first_oid][first_pred]
