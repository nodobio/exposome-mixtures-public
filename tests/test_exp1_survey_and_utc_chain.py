"""Unit and integration tests for EXP-1 complex survey math, mixtures, and UTC lock chain."""

from __future__ import annotations

import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from exposome_mixtures import SEED
from exposome_mixtures.io_provenance import parse_utc_iso, read_json_strict, sha256_file
from exposome_mixtures.nhanes.ingest import (
    apply_deming_bridging,
    compute_egfr_ckdepi_2021,
    load_cycles_config,
    verify_preregistration_lock,
)
from exposome_mixtures.nhanes.mixtures import (
    apply_obrien_standardization,
    compute_quartile_cutpoints,
    digitize_quantiles,
    fit_obrien_creatinine_model,
    fit_qgcomp,
    fit_wqs_repeated_holdout,
)
from exposome_mixtures.nhanes.survey_stats import (
    benjamini_hochberg,
    rao_wu_bootstrap_weights,
    rubin_pool,
    survey_mean_and_se,
    survey_wls,
    weighted_quantile,
)

REPO_ROOT = Path(__file__).resolve().parents[1]


def test_survey_wls_domain_preserves_full_design_df_and_lonely_psu() -> None:
    rng = np.random.default_rng(SEED)
    # 10 strata x 2 PSUs = 20 PSUs -> df = 10; keep domain subset inside 8 strata
    strata = np.repeat(np.arange(1, 11), 20).astype(float)
    psu = np.tile(np.repeat([1.0, 2.0], 10), 10)
    w = rng.uniform(500.0, 2500.0, size=200)
    x1 = rng.normal(0.0, 1.0, size=200)
    y = 2.0 + 0.75 * x1 + rng.normal(0.0, 0.4, size=200)
    dom = strata <= 8

    res = survey_wls(y, np.column_stack([np.ones(200), x1]), w, strata, psu, domain=dom, names=("int", "x1"))
    assert res.df == 10
    assert res.n_domain == 160
    assert abs(res.coef[1] - 0.75) < 0.25
    assert res.se[1] > 0.0
    assert res.ci_low[1] < res.coef[1] < res.ci_high[1]

    # Single-PSU (lonely) stratum must not raise or return NaN
    psu_lonely = psu.copy()
    psu_lonely[strata == 10] = 1.0
    res_l = survey_wls(y, np.column_stack([np.ones(200), x1]), w, strata, psu_lonely, domain=dom)
    assert np.all(np.isfinite(res_l.se)) and np.all(res_l.se > 0)


def test_survey_mean_weighted_quantile_and_bh_fdr() -> None:
    vals = np.array([1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0])
    w = np.array([1.0, 1.0, 1.0, 1.0, 3.0, 3.0, 3.0, 3.0])
    st = np.array([1, 1, 1, 1, 2, 2, 2, 2], dtype=float)
    ps = np.array([1, 1, 2, 2, 1, 1, 2, 2], dtype=float)
    sm = survey_mean_and_se(vals, w, st, ps)
    assert np.isclose(sm["mean"], np.sum(w * vals) / np.sum(w))
    assert sm["se"] > 0

    q = weighted_quantile(vals, w, [0.25, 0.5, 0.75])
    assert q[0] < q[1] < q[2]

    qs = benjamini_hochberg([0.001, 0.04, 0.03, 0.8])
    assert np.isclose(qs[0], 0.004)
    assert np.isclose(qs[2], 0.04 * 4 / 3) or qs[2] <= qs[1] + 1e-12
    assert all(0.0 <= v <= 1.0 for v in qs)


def test_rao_wu_bootstrap_nonnegative_and_rubin_pool() -> None:
    rng = np.random.default_rng(SEED)
    strata = np.repeat(np.arange(1, 6), 10).astype(float)
    psu = np.tile(np.repeat([1.0, 2.0], 5), 5)
    w = np.full(50, 100.0)
    rw = rao_wu_bootstrap_weights(strata, psu, w, n_boot=40, rng=rng)
    assert rw.shape == (40, 50)
    assert np.min(rw) >= 0.0
    # Each 2-PSU stratum draws 1 PSU at 2x weight -> stratum weight total conserved
    for h in range(1, 6):
        assert np.allclose(rw[:, strata == h].sum(axis=1), 1000.0)

    pooled = rubin_pool([0.2, 0.25, 0.18, 0.22], [0.05, 0.05, 0.05, 0.05], df_complete=15)
    assert np.isclose(pooled["beta"], 0.2125)
    assert pooled["se"] > 0.05
    assert 0.0 < pooled["p"] < 0.05


def test_ckdepi_2021_and_deming_bridging() -> None:
    # Reference adult female age 50, SCr 0.8 mg/dL -> ~87 mL/min/1.73 m^2
    eg = compute_egfr_ckdepi_2021(np.array([0.8, 1.0]), np.array([50.0, 50.0]), np.array([2, 1]))
    assert 80.0 < eg[0] < 95.0
    assert 82.0 < eg[1] < 98.0

    cfg = load_cycles_config(REPO_ROOT)
    df_test = pd.DataFrame({"LBXHSCRP": [2.0, 30.0], "LBXSGTSI": [20.0, 50.0]})
    out_i = apply_deming_bridging(df_test, cfg, cycle_code="I")
    assert np.isclose(out_i["LBXHSCRP"].iloc[0], 0.8695 * 2.0 + 0.2954)
    # Above 23 mg/L is NOT adjusted by CDC equation
    assert np.isclose(out_i["LBXHSCRP"].iloc[1], 30.0)
    assert np.isclose(out_i["LBXSGTSI"].iloc[0], 1.243 * 20.0 - 2.938)
    # Validation cycle J is already on Cobas 6000 -> untouched
    out_j = apply_deming_bridging(df_test, cfg, cycle_code="J")
    assert np.allclose(out_j["LBXHSCRP"], df_test["LBXHSCRP"])


def test_obrien_qgcomp_and_wqs_identities() -> None:
    rng = np.random.default_rng(SEED)
    n = 180
    strata = np.repeat(np.arange(1, 10), 20).astype(float)
    psu = np.tile(np.repeat([1.0, 2.0], 10), 9)
    w = rng.uniform(100.0, 500.0, size=n)
    df = pd.DataFrame(
        {
            "age": rng.uniform(20, 75, size=n),
            "sex_female": rng.integers(0, 2, size=n).astype(float),
            "race_eth": rng.choice([1, 2, 3, 4, 6], size=n).astype(float),
            "bmi": rng.normal(28, 4, size=n),
            "height_cm": rng.normal(168, 8, size=n),
            "egfr": rng.normal(92, 12, size=n),
        }
    )
    df["ucr_mg_dl"] = np.exp(4.6 - 0.3 * df["sex_female"] + rng.normal(0, 0.35, size=n))
    df["log_ucr"] = np.log(df["ucr_mg_dl"])
    for k in ("c1", "c2", "c3", "c4"):
        df[k] = np.exp(rng.normal(0.0, 0.7, size=n))

    dom = np.ones(n, dtype=bool)
    ob = fit_obrien_creatinine_model(df, dom, w)
    df2 = apply_obrien_standardization(df, ["c1", "c2"], ob)
    assert df2["c1__obrien"].notna().all() and (df2["c1__obrien"] > 0).all()

    cols = ["c1__obrien", "c2__obrien", "c3", "c4"]
    cuts = compute_quartile_cutpoints(df2, cols, dom, w, q=4)
    qmat = digitize_quantiles(df2, cols, cuts)
    assert set(np.unique(qmat)).issubset({0.0, 1.0, 2.0, 3.0})

    cov = np.column_stack([(df["age"] - 50) / 15, df["sex_female"]])
    y = 0.5 + 0.4 * qmat[:, 0] + 0.2 * qmat[:, 1] - 0.15 * qmat[:, 2] + rng.normal(0, 0.5, size=n)
    qg = fit_qgcomp(y, qmat, cov, w, strata, psu, dom, ["c1", "c2", "c3", "c4"], n_boot=30, seed=SEED)
    assert np.isclose(qg["psi"], qg["pos_psi"] + qg["neg_psi"], atol=1e-12)
    if qg["pos_psi"] > 0:
        assert np.isclose(sum(qg["pos_weights"].values()), 1.0, atol=1e-12)
    if qg["neg_psi"] < 0:
        assert np.isclose(sum(qg["neg_weights"].values()), 1.0, atol=1e-12)

    wqs = fit_wqs_repeated_holdout(y, qmat, cov, w, dom, ["c1", "c2", "c3", "c4"], direction=1, n_holdouts=6, n_boot=6, seed=SEED)
    w_sum = sum(v["mean"] for v in wqs["weights"].values())
    assert np.isclose(w_sum, 1.0, atol=1e-8)
    assert all(v["mean"] >= -1e-12 for v in wqs["weights"].values())


def test_lock_guard_blocks_when_missing() -> None:
    with tempfile.TemporaryDirectory() as td:
        with pytest.raises(RuntimeError, match="PREREGISTRATION_LOCK"):
            verify_preregistration_lock(Path(td))


def test_exp1_preregistration_lock_and_utc_chain_when_present() -> None:
    lock_file = REPO_ROOT / "preregistration" / "PREREGISTRATION_LOCK.sha256"
    if not lock_file.is_file():
        pytest.skip("PREREGISTRATION_LOCK.sha256 not sealed yet")

    verified = verify_preregistration_lock(REPO_ROOT)
    assert "preregistration/preregistration_protocol_v1.json" in verified
    assert "results/exp1_discovery_2015_2016_frozen.json" in verified
    assert "scripts/01c_ingest_and_eval_validation_2017_2018.py" in verified
    assert "scripts/03_run_exp3_pbpk_ber_and_ablations.py" in verified

    disc = read_json_strict(REPO_ROOT / "results" / "exp1_discovery_2015_2016_frozen.json")
    proto = read_json_strict(REPO_ROOT / "preregistration" / "preregistration_protocol_v1.json")
    assert proto["validation_directory_status_at_lock"]["entry_count"] == 0
    assert proto["validation_directory_status_at_lock"]["verified_empty"] is True
    assert parse_utc_iso(disc["discovery_frozen_utc"]) < parse_utc_iso(proto["preregistration_locked_utc"])

    val_path = REPO_ROOT / "results" / "exp1_validation_2017_2018_oneshot.json"
    man_path = REPO_ROOT / "data" / "curated" / "manifest_nhanes_validation_sha256.json"
    if val_path.is_file() and man_path.is_file():
        val = read_json_strict(val_path)
        man = read_json_strict(man_path)
        assert val["preregistration_lock_sha256"] == sha256_file(lock_file)
        t_lock = parse_utc_iso(proto["preregistration_locked_utc"])
        t_start = parse_utc_iso(val["validation_ingest_start_utc"])
        t_man = parse_utc_iso(man["validation_raw_manifest_utc"])
        t_eval = parse_utc_iso(val["validation_oneshot_eval_utc"])
        assert t_lock < t_start <= t_man < t_eval
        assert len(val["primary_outcomes"]) == 5
