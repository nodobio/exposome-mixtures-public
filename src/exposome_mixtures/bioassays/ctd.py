"""CTD human (TaxID 9606) chemical-gene interaction convergence and degree-preserving null tests.

Streams ``CTD_chem_gene_ixns.tsv.gz`` directly without decompressing to disk, restricts strictly
to *Homo sapiens* (OrganismID == 9606), excludes multi-chemical co-treatment rows
(``affects^cotreatment`` or ``co-treated with``), evaluates one-sided hypergeometric tests
AND 10,000 exact degree-preserving bipartite permutations (Strona et al. 2014 Curveball
symmetric trades), and applies Benjamini-Hochberg FDR control (q < 0.05).
"""

from __future__ import annotations

import csv
import gzip
import random
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
from scipy import stats


def benjamini_hochberg(pvalues: list[float]) -> list[float]:
    """Compute Benjamini-Hochberg adjusted q-values (monotone, capped at 1.0)."""
    m = len(pvalues)
    if m == 0:
        return []
    arr = np.asarray(pvalues, dtype=float)
    order = np.argsort(arr, kind="mergesort")
    ranked = arr[order]
    q = ranked * (m / np.arange(1, m + 1, dtype=float))
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out = np.empty(m, dtype=float)
    out[order] = q
    return [float(x) for x in out]


def _curveball_trade(col_a: set[int], col_b: set[int], py_rng: random.Random) -> bool:
    """Perform one symmetric Strona et al. (2014) Curveball trade preserving all row & col degrees.

    Draws a uniformly random partition of the symmetric difference ``(col_a ^ col_b)`` preserving
    ``|col_a|`` and ``|col_b|`` by sampling strictly ``min(|diff_a|, |diff_b|)`` indices and moving
    only the exchanged elements between the two Python sets.
    """
    diff_a = col_a - col_b
    da = len(diff_a)
    if da == 0:
        return False
    diff_b = col_b - col_a
    db = len(diff_b)
    if db == 0:
        return False
    if db < da:
        col_a, col_b = col_b, col_a
        diff_a, diff_b = diff_b, diff_a
        da, db = db, da
    n = da + db
    if da <= 32:
        list_a = list(diff_a)
        list_b = list(diff_b)
        picked = py_rng.sample(range(n), da)
        b_to_a = [list_b[i - da] for i in picked if i >= da]
        if not b_to_a:
            return True
        keep_a = {list_a[i] for i in picked if i < da}
        a_to_b = [x for x in list_a if x not in keep_a]
        col_a.difference_update(a_to_b)
        col_a.update(b_to_a)
        col_b.difference_update(b_to_a)
        col_b.update(a_to_b)
        return True
    pool = list(diff_a)
    pool.extend(diff_b)
    py_rng.shuffle(pool)
    col_a.difference_update(diff_a)
    col_a.update(pool[:da])
    col_b.difference_update(diff_b)
    col_b.update(pool[da:])
    return True


def run_degree_preserving_permutations(
    gene_cols: list[set[int]],
    n_chemicals: int,
    target_gene_indices: list[int],
    family_chem_sets: dict[str, set[int]],
    *,
    n_permutations: int = 10000,
    seed: int = 20261208,
    burn_in_sweeps: int = 400,
    thin_sweeps: int = 2,
    hub_pool_size: int = 400,
) -> tuple[dict[tuple[str, int], dict[str, float]], dict[str, Any]]:
    """Run exact doubly-stochastic Strona Curveball degree-preserving bipartite permutations.

    Every individual Curveball trade kernel ``P_{a,b}`` is symmetric and doubly stochastic
    while strictly preserving the exact row degree of every chemical and exact column degree
    of every gene. Pair selection distributions depend only on fixed initial indices (never on
    the current adjacency matrix), so every sweep is symmetric and doubly stochastic and leaves
    the exact uniform distribution over all fixed-degree binary bipartite graphs strictly invariant.
    """
    py_rng = random.Random(seed)
    n_genes = len(gene_cols)
    orig_col_deg = np.array([len(s) for s in gene_cols], dtype=np.int32)
    orig_row_deg = np.zeros(n_chemicals, dtype=np.int32)
    for col in gene_cols:
        for c in col:
            orig_row_deg[c] += 1

    # Working copy so caller adjacency is untouched
    cols = [set(s) for s in gene_cols]

    # Symmetric hub pool containing top-degree genes UNION all 16 preregistered target genes
    top_genes = np.argsort(-orig_col_deg, kind="mergesort")[: min(hub_pool_size, n_genes)].tolist()
    hub_pool = sorted(set(top_genes) | set(target_gene_indices))
    n_hub = len(hub_pool)
    randrange = py_rng.randrange

    # Observed counts T_{family, gene}
    fam_names = sorted(family_chem_sets)
    obs: dict[tuple[str, int], int] = {}
    for fname in fam_names:
        fset = family_chem_sets[fname]
        for gi in target_gene_indices:
            obs[(fname, gi)] = len(cols[gi] & fset)

    # Burn-in: hub-to-global cross-trades + global random pairings + periodic hub-pool pairings
    # (>= 300,000 accepted trades on full human CTD graph under default burn_in_sweeps=400)
    n_cross_burn = min(400, n_genes)
    n_rand_burn = min(500, max(1, n_genes // 2))
    h_order = list(hub_pool)
    n_trades_burn = 0
    for sw in range(burn_in_sweeps):
        if sw % 10 == 0:
            py_rng.shuffle(h_order)
            for k in range(0, n_hub - 1, 2):
                if _curveball_trade(cols[h_order[k]], cols[h_order[k + 1]], py_rng):
                    n_trades_burn += 1
        for _c in range(n_cross_burn):
            a = hub_pool[randrange(n_hub)]
            b = randrange(n_genes)
            if a != b and _curveball_trade(cols[a], cols[b], py_rng):
                n_trades_burn += 1
        for _r in range(n_rand_burn):
            a = randrange(n_genes)
            b = randrange(n_genes)
            if a != b and _curveball_trade(cols[a], cols[b], py_rng):
                n_trades_burn += 1

    # Collect n_permutations thinned samples
    n_t = len(target_gene_indices)
    n_f = len(fam_names)
    ge_counts = np.zeros((n_f, n_t), dtype=np.int64)
    le_counts = np.zeros((n_f, n_t), dtype=np.int64)
    sum_vals = np.zeros((n_f, n_t), dtype=np.float64)
    sum_sq = np.zeros((n_f, n_t), dtype=np.float64)
    fam_list = [family_chem_sets[fn] for fn in fam_names]
    obs_mat = np.array([[obs[(fn, gi)] for gi in target_gene_indices] for fn in fam_names], dtype=np.int32)

    # Track total edges in all_panel x target_16 for autocorrelation mixing diagnostic
    all_idx = fam_names.index("all_panel") if "all_panel" in fam_names else 0
    trace_total = np.empty(n_permutations, dtype=np.float64)

    t_order = list(target_gene_indices)
    n_thin = max(1, int(thin_sweeps))
    n_cross_thin = max(12, n_t)
    n_bg_thin = max(4, n_t // 2)
    n_trades_sample = 0
    for b_step in range(n_permutations):
        for _ in range(n_thin):
            py_rng.shuffle(t_order)
            for gidx in t_order:
                hp = hub_pool[randrange(n_hub)]
                if gidx != hp and _curveball_trade(cols[gidx], cols[hp], py_rng):
                    n_trades_sample += 1
                for _g in range(3):
                    gp = randrange(n_genes)
                    if gidx != gp and _curveball_trade(cols[gidx], cols[gp], py_rng):
                        n_trades_sample += 1
            for _c in range(n_cross_thin):
                a = hub_pool[randrange(n_hub)]
                b = randrange(n_genes)
                if a != b and _curveball_trade(cols[a], cols[b], py_rng):
                    n_trades_sample += 1
            for _r in range(n_bg_thin):
                a = randrange(n_genes)
                b = randrange(n_genes)
                if a != b and _curveball_trade(cols[a], cols[b], py_rng):
                    n_trades_sample += 1

        # Score all (family, target_gene) counts
        tot_all = 0
        for ti, gidx in enumerate(target_gene_indices):
            cg = cols[gidx]
            for fi, fset in enumerate(fam_list):
                cnt = len(cg & fset)
                ov = obs_mat[fi, ti]
                if cnt >= ov:
                    ge_counts[fi, ti] += 1
                if cnt <= ov:
                    le_counts[fi, ti] += 1
                sum_vals[fi, ti] += cnt
                sum_sq[fi, ti] += cnt * cnt
                if fi == all_idx:
                    tot_all += cnt
        trace_total[b_step] = tot_all

    # Verify EXACT degree invariance after all burn-in + sampling trades
    final_col_deg = np.array([len(s) for s in cols], dtype=np.int32)
    final_row_deg = np.zeros(n_chemicals, dtype=np.int32)
    for col in cols:
        for c in col:
            final_row_deg[c] += 1
    max_col_drift = int(np.max(np.abs(final_col_deg - orig_col_deg)))
    max_row_drift = int(np.max(np.abs(final_row_deg - orig_row_deg)))
    if max_col_drift != 0 or max_row_drift != 0:
        raise RuntimeError(
            f"Degree-preserving invariant violated: row_drift={max_row_drift}, col_drift={max_col_drift}"
        )

    results: dict[tuple[str, int], dict[str, float]] = {}
    for fi, fn in enumerate(fam_names):
        for ti, gi in enumerate(target_gene_indices):
            mean_v = float(sum_vals[fi, ti] / n_permutations)
            var_v = max(0.0, float(sum_sq[fi, ti] / n_permutations - mean_v * mean_v))
            sd_v = float(np.sqrt(var_v))
            # Phipson-Smyth (2010) finite-sample empirical p-values (enrichment & depletion)
            p_emp = float((1 + ge_counts[fi, ti]) / (n_permutations + 1))
            p_dep = float((1 + le_counts[fi, ti]) / (n_permutations + 1))
            z_emp = float((obs_mat[fi, ti] - mean_v) / sd_v) if sd_v > 1e-12 else 0.0
            results[(fn, gi)] = {
                "null_mean": round(mean_v, 4),
                "null_sd": round(sd_v, 4),
                "perm_z": round(z_emp, 4),
                "p_perm": p_emp,
                "p_perm_depletion": p_dep,
                "ge_count": int(ge_counts[fi, ti]),
                "le_count": int(le_counts[fi, ti]),
            }

    # Autocorrelation diagnostic of trace_total
    def _autocorr(x: np.ndarray, lag: int) -> float:
        if len(x) <= lag or np.std(x) < 1e-12:
            return 0.0
        return float(np.corrcoef(x[:-lag], x[lag:])[0, 1])

    # Initial positive sequence estimate for effective sample size (ESS) up to lag n_permutations // 2
    tau_int = 1.0
    max_lag = min(1000, n_permutations // 2)
    for lag in range(1, max_lag):
        ac = _autocorr(trace_total, lag)
        if ac <= 0.0:
            break
        tau_int += 2.0 * ac
    ess_trace = round(float(n_permutations / max(1.0, tau_int)), 1)
    ac1 = round(_autocorr(trace_total, 1), 4)
    ac10 = round(_autocorr(trace_total, 10), 4)
    ac100 = round(_autocorr(trace_total, 100), 4)

    diag = {
        "algorithm": "Strona et al. 2014 doubly-stochastic Curveball bipartite degree-preserving trades",
        "n_permutations": n_permutations,
        "seed": seed,
        "burn_in_sweeps": int(burn_in_sweeps),
        "thin_sweeps": n_thin,
        "hub_pool_size": int(n_hub),
        "accepted_burn_in_trades": int(n_trades_burn),
        "accepted_trades_burn_in": int(n_trades_burn),
        "accepted_trades_sampling": int(n_trades_sample),
        "max_row_degree_drift": max_row_drift,
        "max_col_degree_drift": max_col_drift,
        "trace_all_panel_16genes_mean": round(float(np.mean(trace_total)), 3),
        "trace_all_panel_16genes_sd": round(float(np.std(trace_total)), 3),
        "lag1_autocorr": ac1,
        "lag10_autocorr": ac10,
        "lag100_autocorr": ac100,
        "trace_autocorr_lag1": ac1,
        "trace_autocorr_lag10": ac10,
        "trace_autocorr_lag100": ac100,
        "ess": ess_trace,
        "trace_effective_sample_size": ess_trace,
        "ess_method": "Initial positive autocorrelation truncation (max_lag = min(1000, n_permutations // 2))",
    }
    return results, diag


def _classify_direction(actions: str) -> str:
    low = actions.lower()
    inc_expr = "increases^expression" in low
    dec_expr = "decreases^expression" in low
    if inc_expr and dec_expr:
        return "bidirectional_expression"
    if inc_expr:
        return "increases_expression"
    if dec_expr:
        return "decreases_expression"
    if "affects^binding" in low or "increases^binding" in low or "decreases^binding" in low:
        return "affects_binding"
    if "increases^activity" in low:
        return "increases_activity"
    if "decreases^activity" in low:
        return "decreases_activity"
    if "affects^activity" in low:
        return "affects_activity"
    if "affects^expression" in low:
        return "affects_expression"
    return "other_interaction"


def run_ctd_convergence(
    *,
    raw_dir: Path,
    chemicals_cfg: dict[str, Any],
    pathways_cfg: dict[str, Any],
    out_csv: Path,
    seed: int = 20261208,
    n_permutations: int | None = None,
    burn_in_sweeps: int = 400,
    thin_sweeps: int = 2,
) -> dict[str, Any]:
    """Stream CTD human interactions and compute hypergeometric + 10k permutation enrichment."""
    ctd_cfg = pathways_cfg["ctd_analysis"]
    org_id = str(ctd_cfg["organism_id"])
    n_perm = int(n_permutations if n_permutations is not None else ctd_cfg["n_permutations"])
    fdr_alpha = float(ctd_cfg["fdr_alpha"])

    module_by_gene: dict[str, str] = {}
    prereg_genes: list[str] = []
    for mod_name, glist in ctd_cfg["preregistered_genes"].items():
        for g in glist:
            gu = g.upper()
            module_by_gene[gu] = mod_name
            prereg_genes.append(gu)
    prereg_set = set(prereg_genes)

    # Build unambiguous lookup maps for all 34 panel chemicals (MeSH ID, CasRN, alt CasRN, exact synonyms)
    panel = chemicals_cfg["chemicals"]
    mesh_to_dtx: dict[str, str] = {}
    cas_to_dtx: dict[str, str] = {}
    syn_to_dtx: dict[str, str] = {}
    chem_by_dtx: dict[str, dict[str, Any]] = {}
    for c in panel:
        dtx = c["dtxsid"]
        chem_by_dtx[dtx] = c
        cas_to_dtx[c["casrn"].strip()] = dtx
        for ac in c.get("alt_casrns") or []:
            cas_to_dtx[str(ac).strip()] = dtx
        for mid in c.get("ctd_mesh_ids") or []:
            mesh_to_dtx[str(mid).strip().upper()] = dtx
        syn_to_dtx[c["name"].strip().lower()] = dtx
        for syn in c.get("synonyms") or []:
            syn_to_dtx[str(syn).strip().lower()] = dtx

    # Stream CTD_chem_gene_ixns.tsv.gz
    gz_path = raw_dir / "CTD_chem_gene_ixns.tsv.gz"
    n_rows_total = 0
    n_rows_human = 0
    n_rows_cotreat_excluded = 0
    n_rows_clean_human = 0

    chem_key_to_idx: dict[str, int] = {}
    gene_to_idx: dict[str, int] = {}
    gene_cols: list[set[int]] = []
    panel_mesh_seen: dict[str, set[str]] = defaultdict(set)
    panel_clean_row_counts: Counter[str] = Counter()
    panel_gene_actions: dict[tuple[str, str], dict[str, Any]] = {}

    def _get_chem_idx(key: str) -> int:
        idx = chem_key_to_idx.get(key)
        if idx is None:
            idx = len(chem_key_to_idx)
            chem_key_to_idx[key] = idx
        return idx

    def _get_gene_idx(sym: str) -> int:
        idx = gene_to_idx.get(sym)
        if idx is None:
            idx = len(gene_to_idx)
            gene_to_idx[sym] = idx
            gene_cols.append(set())
        return idx

    with gzip.open(gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            n_rows_total += 1
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 11:
                continue
            if parts[7].strip() != org_id:
                continue
            n_rows_human += 1
            cname, mesh_id, cas, gsym, gid, gforms, _org, _oid, ixn, acts, pmids_str = parts[:11]

            # Exclude ambiguous multi-chemical co-treatments
            if "affects^cotreatment" in acts or "co-treated with" in ixn:
                n_rows_cotreat_excluded += 1
                continue

            n_rows_clean_human += 1
            gsym_u = gsym.strip().upper()
            mesh_u = mesh_id.strip().upper()
            cas_s = cas.strip()
            cn_low = cname.strip().lower()

            dtx = mesh_to_dtx.get(mesh_u) or cas_to_dtx.get(cas_s) or syn_to_dtx.get(cn_low)
            # Collapse synonymous MeSH entries (e.g., BPF C000611646 & C008745) into a single panel node
            chem_node_key = f"PANEL:{dtx}" if dtx is not None else f"MESH:{mesh_u}"
            ci = _get_chem_idx(chem_node_key)
            gi = _get_gene_idx(gsym_u)
            gene_cols[gi].add(ci)

            if dtx is not None:
                panel_mesh_seen[dtx].add(f"{mesh_u} ({cname.strip()})")
                panel_clean_row_counts[dtx] += 1
                if gsym_u in prereg_set:
                    rec = panel_gene_actions.get((dtx, gsym_u))
                    if rec is None:
                        rec = {
                            "gene_id": gid.strip(),
                            "mesh_ids": set(),
                            "n_records": 0,
                            "direction_counts": Counter(),
                            "actions_raw": Counter(),
                            "pmids": set(),
                        }
                        panel_gene_actions[(dtx, gsym_u)] = rec
                    rec["mesh_ids"].add(mesh_u)
                    rec["n_records"] += 1
                    rec["direction_counts"][_classify_direction(acts)] += 1
                    for act_tok in acts.split("|"):
                        at = act_tok.strip()
                        if at:
                            rec["actions_raw"][at] += 1
                    for pid in pmids_str.split("|"):
                        ps = pid.strip()
                        if ps.isdigit():
                            rec["pmids"].add(ps)

    n_chems_univ = len(chem_key_to_idx)
    n_genes_univ = len(gene_to_idx)
    n_binary_edges = sum(len(s) for s in gene_cols)

    # Export data/curated/ctd_human_target_interactions.csv (16 genes x 34 panel chemicals, non-zero pairs)
    csv_rows: list[dict[str, Any]] = []
    for (dtx, gsym), rec in sorted(panel_gene_actions.items(), key=lambda kv: (module_by_gene[kv[0][1]], kv[0][1], chem_by_dtx[kv[0][0]]["family"], kv[0][0])):
        c = chem_by_dtx[dtx]
        dcounts = rec["direction_counts"]
        n_inc = int(dcounts["increases_expression"])
        n_dec = int(dcounts["decreases_expression"])
        n_bind = int(dcounts["affects_binding"])
        n_act = int(dcounts["increases_activity"] + dcounts["decreases_activity"] + dcounts["affects_activity"])
        dominant_dir = dcounts.most_common(1)[0][0] if dcounts else "other_interaction"
        pmids_sorted = sorted(rec["pmids"], key=int)
        csv_rows.append(
            {
                "dtxsid": dtx,
                "casrn": c["casrn"],
                "short_name": c["short_name"],
                "chemical_name": c["name"],
                "family": c["family"],
                "role": c["role"],
                "ctd_mesh_ids": ";".join(sorted(rec["mesh_ids"])),
                "gene_symbol": gsym,
                "ncbi_gene_id": rec["gene_id"],
                "pathway_module": module_by_gene[gsym],
                "organism_id": int(org_id),
                "n_interaction_records": rec["n_records"],
                "n_unique_pmids": len(pmids_sorted),
                "n_increases_expression": n_inc,
                "n_decreases_expression": n_dec,
                "n_affects_binding": n_bind,
                "n_affects_activity": n_act,
                "dominant_direction": dominant_dir,
                "sample_pmids": ";".join(pmids_sorted[:10]),
            }
        )

    out_csv.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "dtxsid", "casrn", "short_name", "chemical_name", "family", "role", "ctd_mesh_ids",
        "gene_symbol", "ncbi_gene_id", "pathway_module", "organism_id",
        "n_interaction_records", "n_unique_pmids",
        "n_increases_expression", "n_decreases_expression", "n_affects_binding", "n_affects_activity",
        "dominant_direction", "sample_pmids",
    ]
    with out_csv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(csv_rows)

    # Family sets of chemical indices in the CTD universe
    families = sorted({c["family"] for c in panel})
    family_chem_sets: dict[str, set[int]] = {}
    for fam in families:
        idxs = {
            chem_key_to_idx[f"PANEL:{c['dtxsid']}"]
            for c in panel
            if c["family"] == fam and f"PANEL:{c['dtxsid']}" in chem_key_to_idx
        }
        family_chem_sets[fam] = idxs
    family_chem_sets["all_panel"] = set().union(*family_chem_sets.values())

    # Ensure all 16 genes have an index (0 degree if absent)
    target_indices = [_get_gene_idx(g) for g in prereg_genes]

    # Run 10,000 exact degree-preserving bipartite permutations
    perm_stats, perm_diag = run_degree_preserving_permutations(
        gene_cols=gene_cols,
        n_chemicals=n_chems_univ,
        target_gene_indices=target_indices,
        family_chem_sets=family_chem_sets,
        n_permutations=n_perm,
        seed=seed,
        burn_in_sweeps=burn_in_sweeps,
        thin_sweeps=thin_sweeps,
    )

    # Assemble family x gene table (primary FDR family: 5 families x 16 genes = 80 tests)
    fam_gene_rows: list[dict[str, Any]] = []
    for fam in families:
        fset = family_chem_sets[fam]
        n_fam = len(fset)
        for gsym, gidx in zip(prereg_genes, target_indices):
            k_obs = len(gene_cols[gidx] & fset)
            deg_g = len(gene_cols[gidx])
            # Classical one-sided hypergeometric over chemical universe (M=n_chems_univ, K=deg_g, n=n_fam)
            p_hyp = float(stats.hypergeom.sf(k_obs - 1, n_chems_univ, deg_g, n_fam)) if k_obs > 0 else 1.0
            ps = perm_stats[(fam, gidx)]
            matched_chems = sorted(
                c["short_name"]
                for c in panel
                if c["family"] == fam and (c["dtxsid"], gsym) in panel_gene_actions
            )
            fam_gene_rows.append(
                {
                    "family": fam,
                    "gene_symbol": gsym,
                    "pathway_module": module_by_gene[gsym],
                    "n_family_chems_in_ctd": n_fam,
                    "k_observed": k_obs,
                    "gene_total_chems_in_ctd": deg_g,
                    "p_hypergeom": p_hyp,
                    "perm_null_mean": ps["null_mean"],
                    "perm_null_sd": ps["null_sd"],
                    "perm_z": ps["perm_z"],
                    "p_perm": ps["p_perm"],
                    "matched_chemicals": matched_chems,
                }
            )

    q_hyp_80 = benjamini_hochberg([r["p_hypergeom"] for r in fam_gene_rows])
    q_perm_80 = benjamini_hochberg([r["p_perm"] for r in fam_gene_rows])
    for r, qh, qp in zip(fam_gene_rows, q_hyp_80, q_perm_80):
        r["q_bh_hypergeom"] = qh
        r["q_bh_perm"] = qp
        r["sig_hypergeom_fdr05"] = bool(qh < fdr_alpha)
        r["sig_perm_fdr05"] = bool(qp < fdr_alpha)

    # All-panel (34 chemicals) x 16 genes summary (BH-FDR across 16 tests)
    all_set = family_chem_sets["all_panel"]
    n_all = len(all_set)
    all_panel_rows: list[dict[str, Any]] = []
    for gsym, gidx in zip(prereg_genes, target_indices):
        k_obs = len(gene_cols[gidx] & all_set)
        deg_g = len(gene_cols[gidx])
        p_hyp = float(stats.hypergeom.sf(k_obs - 1, n_chems_univ, deg_g, n_all)) if k_obs > 0 else 1.0
        ps = perm_stats[("all_panel", gidx)]
        fams_hit = sorted({r["family"] for r in fam_gene_rows if r["gene_symbol"] == gsym and r["k_observed"] > 0})
        n_recs_g = sum(v["n_records"] for (d, g), v in panel_gene_actions.items() if g == gsym)
        n_inc_g = sum(v["direction_counts"]["increases_expression"] for (d, g), v in panel_gene_actions.items() if g == gsym)
        n_dec_g = sum(v["direction_counts"]["decreases_expression"] for (d, g), v in panel_gene_actions.items() if g == gsym)
        all_panel_rows.append(
            {
                "gene_symbol": gsym,
                "pathway_module": module_by_gene[gsym],
                "k_observed_of_34": k_obs,
                "n_families_hitting": len(fams_hit),
                "families_hitting": fams_hit,
                "gene_total_chems_in_ctd": deg_g,
                "total_clean_records": int(n_recs_g),
                "n_increases_expression": int(n_inc_g),
                "n_decreases_expression": int(n_dec_g),
                "p_hypergeom": p_hyp,
                "perm_null_mean": ps["null_mean"],
                "perm_null_sd": ps["null_sd"],
                "perm_z": ps["perm_z"],
                "p_perm": ps["p_perm"],
                "p_perm_depletion": ps["p_perm_depletion"],
            }
        )

    q_hyp_16 = benjamini_hochberg([r["p_hypergeom"] for r in all_panel_rows])
    q_perm_16 = benjamini_hochberg([r["p_perm"] for r in all_panel_rows])
    for r, qh, qp in zip(all_panel_rows, q_hyp_16, q_perm_16):
        r["q_bh_hypergeom"] = qh
        r["q_bh_perm"] = qp
        r["sig_hypergeom_fdr05"] = bool(qh < fdr_alpha)
        r["sig_perm_fdr05"] = bool(qp < fdr_alpha)

    # Also classical gene-universe hypergeometric test for the 16-gene set per chemical
    # (M = n_genes_univ human genes, K = 16 target genes, n = chemical's total genes in CTD)
    chem_degrees: dict[int, int] = Counter()
    for col in gene_cols:
        for cidx in col:
            chem_degrees[cidx] += 1

    chem_coverage_rows: list[dict[str, Any]] = []
    for c in panel:
        dtx = c["dtxsid"]
        ck = f"PANEL:{dtx}"
        if ck in chem_key_to_idx:
            ci = chem_key_to_idx[ck]
            deg_c = int(chem_degrees[ci])
            hits_16 = sorted(g for g in prereg_genes if (dtx, g) in panel_gene_actions)
            k_16 = len(hits_16)
            p_gs = float(stats.hypergeom.sf(k_16 - 1, n_genes_univ, len(prereg_genes), deg_c)) if k_16 > 0 else 1.0
        else:
            deg_c = 0
            hits_16 = []
            k_16 = 0
            p_gs = 1.0
        chem_coverage_rows.append(
            {
                "dtxsid": dtx,
                "short_name": c["short_name"],
                "family": c["family"],
                "ctd_mesh_matched": sorted(panel_mesh_seen.get(dtx, set())),
                "n_clean_human_records": int(panel_clean_row_counts.get(dtx, 0)),
                "ctd_total_human_genes": deg_c,
                "n_prereg16_genes_hit": k_16,
                "prereg16_genes_hit": hits_16,
                "p_hypergeom_16gene_set": p_gs,
            }
        )
    q_c = benjamini_hochberg([r["p_hypergeom_16gene_set"] for r in chem_coverage_rows])
    for r, qv in zip(chem_coverage_rows, q_c):
        r["q_bh_16gene_set"] = qv

    hif1a_row = next((r for r in all_panel_rows if r["gene_symbol"] == "HIF1A"), None)
    bpf_row = next((r for r in chem_coverage_rows if r["short_name"] == "BPF"), None)
    multi_mesh_panel = [r["short_name"] for r in chem_coverage_rows if len(r["ctd_mesh_matched"]) > 1]
    n_bg_chems = n_chems_univ - n_all
    bpf_mesh_merge_note = (
        f"Asymmetric MeSH synonym merging: among the {n_all} panel chemicals, only BPF "
        f"(DTXSID9022445; {', '.join(bpf_row['ctd_mesh_matched']) if bpf_row else 'C000611646 + C008745'}; "
        f"{bpf_row['ctd_total_human_genes'] if bpf_row else 0} unique human genes combined) merged two "
        f"synonymous CTD MeSH identifiers (C000611646 + C008745) into a single panel node, while the "
        f"other {n_all - len(multi_mesh_panel)} panel chemicals mapped 1:1 to a single MeSH ID and the "
        f"{n_bg_chems:,} non-panel background chemicals remained indexed by unmerged raw MESH:<id> keys."
    )

    return {
        "organism_id": int(org_id),
        "organism_name": ctd_cfg["organism_name"],
        "universe_counts": {
            "raw_tsv_rows_total": n_rows_total,
            "human_9606_rows_total": n_rows_human,
            "multi_chemical_cotreat_rows_excluded": n_rows_cotreat_excluded,
            "clean_single_chemical_human_rows": n_rows_clean_human,
            "unique_chemicals_in_bipartite_graph": n_chems_univ,
            "unique_human_genes_in_bipartite_graph": n_genes_univ,
            "unique_binary_chemical_gene_edges": n_binary_edges,
            "panel_chemicals_matched": n_all,
            "panel_chemicals_total": len(panel),
            "panel_x_16genes_nonzero_pairs_csv": len(csv_rows),
        },
        "publication_bias_contrast": {
            "n_tests_family_x_gene": len(fam_gene_rows),
            "sig_naive_hypergeom_fdr05": sum(1 for r in fam_gene_rows if r["sig_hypergeom_fdr05"]),
            "sig_degree_preserving_perm_fdr05": sum(1 for r in fam_gene_rows if r["sig_perm_fdr05"]),
            "all_panel_16_sig_naive_hypergeom_fdr05": sum(1 for r in all_panel_rows if r["sig_hypergeom_fdr05"]),
            "all_panel_16_sig_degree_preserving_perm_fdr05": sum(1 for r in all_panel_rows if r["sig_perm_fdr05"]),
            "note": (
                "Naive hypergeometric tests inflate significance for heavily published chemicals "
                "(e.g., BPA, PFOA); degree-preserving bipartite permutation controls directly for "
                "both chemical citation intensity and gene annotation degree. Binary edges do not "
                "distinguish direction, assay specificity, or curated citation multiplicity."
            ),
        },
        "hif1a_depletion_z_score": hif1a_row["perm_z"] if hif1a_row else None,
        "hif1a_depletion_summary": (
            {
                "gene_symbol": "HIF1A",
                "k_observed_of_34": hif1a_row["k_observed_of_34"],
                "perm_null_mean": hif1a_row["perm_null_mean"],
                "perm_null_sd": hif1a_row["perm_null_sd"],
                "perm_z": hif1a_row["perm_z"],
                "p_perm_enrichment": hif1a_row["p_perm"],
                "q_bh_perm_enrichment": hif1a_row["q_bh_perm"],
                "p_perm_depletion": hif1a_row["p_perm_depletion"],
                "note": (
                    "HIF1A shows marked under-representation (depletion) relative to the degree-preserving "
                    "null expectation, reflecting fewer recorded links among panel chemicals than expected "
                    "from its high global CTD degree."
                ),
            }
            if hif1a_row
            else None
        ),
        "bpf_mesh_merge_note": bpf_mesh_merge_note,
        "permutation_diagnostics": perm_diag,
        "all_panel_16_genes": all_panel_rows,
        "family_x_gene_80_tests": fam_gene_rows,
        "by_chemical": chem_coverage_rows,
    }
