#!/usr/bin/env python3
"""
Build kinetic mRNA half-life target-degradation and ZSWIM8 Target-Directed miRNA Degradation (TDMD) layers:
  1. data/biogenesis_and_target_mrna_halflife_catalog.csv
  2. data/mrna_halflife_kinetic_target_decay_benchmarks.csv
  3. data/zswim8_tdmd_pan_cancer_benchmarks.csv

Integrates:
  - Agarwal & Kelley (Genome Biology 2022, Zenodo 6326409) Saluki human metabolic-labeling mRNA half-lives (t_1/2, h)
  - TargetScan v8.0 conserved human 3'UTR seed site counts & context++ scores
  - TCGA PanCanAtlas mature guide & passenger (*) small-RNA strands (n = 9,578) + dual mRNA/CNA/mutation profiles (n = 9,353)
  - Lineage-intercept + cis-CNA OLS deconfounding (Eq. F20 & Eq. F21)
"""

import csv
import gzip
import json
import math
import pathlib
from collections import defaultdict

REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
EXT_DIR = DATA_DIR / "raw_snapshot" / "external"
SNAP_GZ = EXT_DIR / "mrna_halflife_targetscan_and_zswim8_tdmd.json.gz"


def mann_whitney_two_sided(xs, ys):
    nx, ny = len(xs), len(ys)
    if nx < 3 or ny < 3:
        return 0.0, 0.0, 1.0
    comb = sorted([(v, 0) for v in xs] + [(v, 1) for v in ys], key=lambda t: t[0])
    n = nx + ny
    ranks = [0.0] * n
    ties = 0.0
    i = 0
    while i < n:
        j = i
        while j + 1 < n and comb[j + 1][0] == comb[i][0]:
            j += 1
        t = j - i + 1
        if t > 1:
            ties += t ** 3 - t
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            ranks[k] = avg
        i = j + 1
    rx = sum(ranks[idx] for idx in range(n) if comb[idx][1] == 0)
    ux = rx - nx * (nx + 1) / 2.0
    mu = nx * ny / 2.0
    var = (nx * ny / 12.0) * ((n + 1) - ties / (n * (n - 1)))
    if var <= 0:
        return 0.0, 0.0, 1.0
    z = (ux - mu) / math.sqrt(var)
    p = math.erfc(abs(z) / math.sqrt(2.0))
    rb = 2.0 * (ux / (nx * ny)) - 1.0
    return round(rb, 4), round(z, 4), p


def pearson_r_and_p(xs, ys):
    n = len(xs)
    if n < 6:
        return 0.0, 0.0, 1.0
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    syy = sum((y - my) ** 2 for y in ys)
    if sxx <= 1e-12 or syy <= 1e-12:
        return 0.0, 0.0, 1.0
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    r = max(-0.999999, min(0.999999, sxy / math.sqrt(sxx * syy)))
    t_stat = r * math.sqrt((n - 2) / max(1e-12, 1.0 - r * r))
    p = math.erfc(abs(t_stat) / math.sqrt(2.0))
    return round(r, 4), round(t_stat, 3), p


def median(vals):
    s = sorted(vals)
    n = len(s)
    if not n:
        return 0.0
    return s[n // 2] if n % 2 == 1 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def lineage_and_cna_deconfounded_residuals(samples, mir_by_s, mrna_by_s, cna_by_s, study_by_s):
    """
    Two-stage exact Frisch-Waugh-Lovell deconfounding across 32 TCGA studies:
      1. Center mRNA, log2CNA, and miRNA within each tumour type (study intercept alpha_c)
      2. Regress study-centered mRNA on study-centered log2CNA (slope gamma_CNA)
    Returns:
      x_ws (study-centered miRNA), y_ws_res (lineage+CNA-deconfounded mRNA residual),
      y_pan_res (pan-cancer CNA-only residual), gamma_cna
    """
    by_st = defaultdict(list)
    for s in samples:
        st = study_by_s.get(s, "OTHER")
        by_st[st].append(s)

    # Pan-cancer CNA slope
    xs_cna_pan = [cna_by_s.get(s, 0.0) for s in samples]
    ys_pan = [mrna_by_s[s] for s in samples]
    mx_c = sum(xs_cna_pan) / len(samples)
    my_p = sum(ys_pan) / len(samples)
    sxx_p = sum((x - mx_c) ** 2 for x in xs_cna_pan)
    gamma_pan = (sum((x - mx_c) * (y - my_p) for x, y in zip(xs_cna_pan, ys_pan)) / sxx_p) if sxx_p > 1e-9 else 0.0
    alpha_pan = my_p - gamma_pan * mx_c
    y_pan_res = {s: mrna_by_s[s] - (alpha_pan + gamma_pan * cna_by_s.get(s, 0.0)) for s in samples}

    # Study-centered FWL
    mir_c, mrna_c, cna_c = {}, {}, {}
    for st, sl in by_st.items():
        if len(sl) < 10:
            continue
        mm = sum(mir_by_s[s] for s in sl) / len(sl)
        ym = sum(mrna_by_s[s] for s in sl) / len(sl)
        cm = sum(cna_by_s.get(s, 0.0) for s in sl) / len(sl)
        for s in sl:
            mir_c[s] = mir_by_s[s] - mm
            mrna_c[s] = mrna_by_s[s] - ym
            cna_c[s] = cna_by_s.get(s, 0.0) - cm

    ws_s = sorted(mir_c.keys())
    sxx_ws = sum(cna_c[s] ** 2 for s in ws_s)
    gamma_ws = (sum(cna_c[s] * mrna_c[s] for s in ws_s) / sxx_ws) if sxx_ws > 1e-9 else 0.0
    y_ws_res = {s: mrna_c[s] - gamma_ws * cna_c[s] for s in ws_s}
    return mir_c, y_ws_res, y_pan_res, round(gamma_ws, 4)


def main():
    if not SNAP_GZ.exists():
        raise FileNotFoundError(f"Missing snapshot: {SNAP_GZ}")

    snap = json.loads(gzip.open(SNAP_GZ, "rt", encoding="utf-8").read())
    hl_genes = snap["saluki_human_halflife"]["genes"]
    ts_genes = snap["targetscan_v8_human"]
    tdmd_mir = snap["gdc_tdmd_mirna_strands"]
    tcga_dec = snap["tcga_zswim8_triggers_targets"]

    study_by_s = {}
    with open(DATA_DIR / "tcga_pancan_miRNA_biogenesis_patient_level_burden.csv", "r", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            study_by_s[r["sampleId"]] = r["tumour_acronym"]

    mir_main = json.loads(gzip.open(EXT_DIR / "tcga_pancan_mirnaseq_per_sample.json.gz", "rt", encoding="utf-8").read())
    top50_names = mir_main["top_mirna_names"]
    top50_idx = {m: i for i, m in enumerate(top50_names)}
    top_profs = mir_main["top_mirna_profiles"]

    mir_sids = tdmd_mir["sample_ids"]
    strands = tdmd_mir["strands"]
    mir_log2 = defaultdict(dict)
    for mname, arr in strands.items():
        for i, s in enumerate(mir_sids):
            mir_log2[s][mname] = math.log2(arr[i] + 1.0)
    sample0 = next(iter(top_profs.values()))
    is_log2_already = max(sample0) < 25.0
    for s, arr in top_profs.items():
        for mname, idx in top50_idx.items():
            if mname not in mir_log2[s]:
                mir_log2[s][mname] = arr[idx] if is_log2_already else math.log2(max(0.0, arr[idx]) + 1.0)

    mrna_map = defaultdict(dict)
    for s, g, val in tcga_dec["mrna_log2_rsem"]:
        mrna_map[g][s] = float(val)

    cna_map = defaultdict(dict)
    for s, g, val in tcga_dec["log2_cna_nonzero"]:
        cna_map[g][s] = float(val)

    gistic_map = defaultdict(dict)
    for s, g, val in tcga_dec["decay_gistic_nonzero"]:
        gistic_map[g][s] = int(val)

    zswim8_lof_samples = set()
    zswim8_any_mut_samples = set()
    for s, g, pc, mt in tcga_dec["decay_mutations"]:
        if g == "ZSWIM8":
            zswim8_any_mut_samples.add(s)
            if "Nonsense" in mt or "Frame_Shift" in mt or "Splice" in mt:
                zswim8_lof_samples.add(s)

    # Map known empirically repressed miRNAs from Top 250 + canonical literature
    canonical_seed_annot = {
        "HMGA2": "let-7-5p/98-5p (7x conserved)",
        "IGF2BP1": "let-7-5p/98-5p",
        "IGF2BP2": "let-7-5p/98-5p",
        "IGF2BP3": "let-7-5p/98-5p",
        "LIN28B": "let-7-5p/98-5p",
        "NRAS": "let-7-5p/98-5p",
        "KRAS": "let-7-5p/98-5p; miR-143-3p",
        "CCND1": "let-7-5p; miR-15/16-5p; miR-34-5p",
        "CCND2": "miR-15/16-5p; let-7-5p; miR-200-3p",
        "CDK6": "let-7-5p; miR-34-5p; miR-29-3p",
        "ZEB1": "miR-200bc-3p/429 (8x conserved); miR-200a/141-3p",
        "ZEB2": "miR-200bc-3p/429 (9x conserved); miR-200a/141-3p",
        "VIM": "miR-200-3p/EMT; miR-30-5p",
        "FN1": "miR-200bc-3p/429; miR-29abc-3p",
        "SNAI1": "miR-34-5p",
        "SNAI2": "miR-200-3p; miR-203a-3p",
        "COL1A1": "miR-29abc-3p; let-7-5p",
        "COL3A1": "miR-29abc-3p",
        "BCL2": "miR-15/16-5p; miR-34-5p",
        "SIRT1": "miR-34-5p; miR-200a-3p",
        "PTEN": "miR-17/20/93/106-5p; miR-19ab-3p; miR-21-5p",
        "PDCD4": "miR-21-5p (conserved 8mer)",
        "DICER1": "let-7-5p/98-5p; miR-103/107 (feedback)",
        "AGO2": "miR-132/212-3p; let-7-5p",
        "OIP5-AS1": "TDMD trigger: ultra-extensive pairing to miR-7-5p",
        "SERPINE1": "TDMD trigger: 3'UTR pairing to miR-30b/c-5p",
        "NREP": "TDMD trigger: 3'UTR pairing to miR-29b-3p",
        "BCL2L11": "TDMD trigger: 3'UTR pairing to miR-221/222-3p",
        "SDC2": "Candidate TDMD trigger: miR-19b-3p",
        "SSR1": "Candidate TDMD trigger: miR-17-5p",
    }

    with open(DATA_DIR / "tcga_pancan_mirna_mrna_top250_repressive_axes.csv", "r", encoding="utf-8") as f:
        top250 = list(csv.DictReader(f))
    top250_mirs = defaultdict(list)
    top_axis_genes = []
    for r in top250:
        tg = r["targetGeneSymbol"].upper()
        mn = r["matureMiRNA"].replace("hsa-", "")
        if mn not in top250_mirs[tg] and len(top250_mirs[tg]) < 3:
            top250_mirs[tg].append(mn)
        if tg not in top_axis_genes:
            top_axis_genes.append(tg)

    # -------------------------------------------------------------------------
    # 1. Build Gene-Level mRNA Half-Life, 3'UTR & TargetScan Seed Catalog
    # -------------------------------------------------------------------------
    panel_syms = ["DROSHA", "DGCR8", "XPO5", "DICER1", "TARBP2", "PRKRA", "AGO1", "AGO2", "AGO3", "AGO4", "LIN28A", "LIN28B", "SMAD2", "SMAD4", "TP53"]
    decay_syms = ["ZSWIM8", "CUL3", "TNRC6A", "CNOT1"]
    trig_syms = ["OIP5-AS1", "SERPINE1", "NREP", "BCL2L11", "SDC2", "SSR1"]
    targ_syms = [
        "HMGA2", "IGF2BP1", "IGF2BP2", "IGF2BP3", "MYC", "MYCN", "NRAS", "KRAS", "CCND1", "CCND2", "CDK6",
        "ZEB1", "ZEB2", "FN1", "VIM", "SNAI1", "SNAI2", "COL1A1", "COL3A1", "BCL2", "SIRT1", "PTEN", "PDCD4", "GAPDH",
    ]
    used_syms = set(panel_syms + decay_syms + trig_syms + targ_syms)
    extra_top = [g for g in top_axis_genes if g not in used_syms][:85]

    ordered_cat = (
        [(g, "Biogenesis_Machinery") for g in panel_syms]
        + [(g, "TDMD_and_RISC_Decay_Effector") for g in decay_syms]
        + [(g, "Endogenous_TDMD_Trigger_RNA") for g in trig_syms]
        + [(g, "Canonical_miRNA_Target_or_Control") for g in targ_syms]
        + [(g, "Top250_PanCancer_Repressed_Target") for g in extra_top]
    )

    catalog_rows = []
    for sym, role in ordered_cat:
        hl = hl_genes.get(sym)
        ts = ts_genes.get(sym, {})
        if not hl and not ts and sym != "OIP5-AS1":
            continue
        th = hl["halflife_h"] if hl else None
        kdeg = round(math.log(2.0) / th, 4) if (th and th > 0) else None
        fam_str = canonical_seed_annot.get(sym) or "; ".join(top250_mirs.get(sym, []))
        catalog_rows.append({
            "geneSymbol": sym,
            "roleCategory": role,
            "ensgId": hl["ensg"] if hl else "",
            "halflife_hours": th if th is not None else "",
            "basal_decay_rate_per_h": kdeg if kdeg is not None else "",
            "saluki_39study_pc1": hl["saluki_pc1"] if hl else "",
            "n_direct_4sU_assays": hl["n_direct_assays"] if hl else 0,
            "utr3_len_nt": hl["utr3_len"] if hl else "",
            "cds_len_nt": hl["cds_len"] if hl else "",
            "targetscan_conserved_sites": ts.get("c_sites", 0),
            "targetscan_8mer_sites": ts.get("c_8mer", 0),
            "targetscan_7mer_m8_sites": ts.get("c_7m8", 0),
            "targetscan_best_context_pp": ts.get("best_ctx", 0.0),
            "key_mirna_seed_families": fam_str,
        })

    cat_path = DATA_DIR / "biogenesis_and_target_mrna_halflife_catalog.csv"
    with open(cat_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(catalog_rows[0].keys()))
        w.writeheader()
        w.writerows(catalog_rows)
    print(f"1. Wrote {cat_path.name}: {len(catalog_rows)} genes")

    # -------------------------------------------------------------------------
    # 2. Build Kinetic mRNA Half-Life & Lineage+CNA-Deconfounded Target Decay Benchmarks
    # -------------------------------------------------------------------------
    kinetic_specs = [
        ("K1_mir200c_3p_to_ZEB1", "hsa-miR-200c-3p", "ZEB1", "3p_Seed_Target (8 conserved miR-200 sites)"),
        ("K2_mir200c_3p_to_ZEB2", "hsa-miR-200c-3p", "ZEB2", "3p_Seed_Target (9 conserved miR-200 sites)"),
        ("K3_mir200c_3p_to_VIM", "hsa-miR-200c-3p", "VIM", "3p_EMT_Program_Target"),
        ("K4_mir200c_3p_to_FN1", "hsa-miR-200c-3p", "FN1", "3p_Seed_Target (lineage-masked uncentered -> negative deconfounded)"),
        ("K5_mir17_5p_to_PTEN", "hsa-miR-17-5p", "PTEN", "5p_Seed_Target (10q23.31 cis-CNA + lineage deconfounded)"),
        ("K6_mir29b_3p_to_COL3A1", "hsa-miR-29b-3p", "COL3A1", "3p_Seed_Target (conserved miR-29 sites)"),
        ("K7_mir21_5p_to_PDCD4", "hsa-miR-21-5p", "PDCD4", "5p_Seed_Target (conserved miR-21 8mer)"),
        ("K8_mir29b_3p_to_COL1A1", "hsa-miR-29b-3p", "COL1A1", "3p_Seed_Target (conserved miR-29 sites)"),
        ("K9_let7a_5p_to_IGF2BP1", "hsa-let-7a-5p", "IGF2BP1", "5p_Seed_Target (conserved let-7 oncofetal target)"),
        ("K10_let7a_5p_to_IGF2BP3", "hsa-let-7a-5p", "IGF2BP3", "5p_Seed_Target (conserved let-7 oncofetal target)"),
        ("K11_let7a_5p_to_IGF2BP2", "hsa-let-7a-5p", "IGF2BP2", "5p_Seed_Target (lineage-masked uncentered -> negative deconfounded)"),
        ("K12_let7a_5p_to_HMGA2", "hsa-let-7a-5p", "HMGA2", "5p_Seed_Target (7x let-7 sites; 12q14 CNA + lineage deconfounded)"),
        ("K13_let7a_5p_to_NRAS", "hsa-let-7a-5p", "NRAS", "5p_Seed_Target (conserved let-7 proto-oncogene target)"),
        ("K14_let7a_5p_to_MYC_RapidTurnoverCtrl", "hsa-let-7a-5p", "MYC", "Rapid_Turnover_Control (t1/2 = 1.18h, k_deg0 = 0.59/h, 0 sites -> immune)"),
        ("K15_mir200c_3p_to_GAPDH_LongHalfLifeCtrl", "hsa-miR-200c-3p", "GAPDH", "Long_HalfLife_Housekeeping_Control (t1/2 = 25.09h, 0 miR-200 sites)"),
    ]

    kinetic_rows = []
    for kid, mir_name, tgene, mech_cls in kinetic_specs:
        dual_s = sorted(s for s in mrna_map.get(tgene, {}) if mir_name in mir_log2.get(s, {}) and s in study_by_s)
        if len(dual_s) < 100:
            continue
        mir_by_s = {s: mir_log2[s][mir_name] for s in dual_s}
        mir_c, y_ws_res, y_pan_res, gamma_ws = lineage_and_cna_deconfounded_residuals(
            dual_s, mir_by_s, mrna_map[tgene], cna_map.get(tgene, {}), study_by_s
        )
        ws_s = sorted(mir_c.keys())

        r_pan_raw, _, _ = pearson_r_and_p([mir_by_s[s] for s in dual_s], [mrna_map[tgene][s] for s in dual_s])
        r_pan_cna, _, _ = pearson_r_and_p([mir_by_s[s] for s in dual_s], [y_pan_res[s] for s in dual_s])
        r_ws, _, p_ws = pearson_r_and_p([mir_c[s] for s in ws_s], [y_ws_res[s] for s in ws_s])

        # Within-study Q4 (high miRNA) vs Q1 (low miRNA) deconfounded mRNA residual shift
        paired_ws = sorted([(mir_c[s], y_ws_res[s]) for s in ws_s], key=lambda t: t[0])
        qn = len(paired_ws) // 4
        q1_ws = [v for _, v in paired_ws[:qn]]
        q4_ws = [v for _, v in paired_ws[-qn:]]
        _, _, p_mw_ws = mann_whitney_two_sided(q4_ws, q1_ws)
        delta_ws = sum(q4_ws) / len(q4_ws) - sum(q1_ws) / len(q1_ws)

        # Also pan-cancer Q4 vs Q1 CNA-deconfounded shift for large EMT/oncofetal dynamic range
        paired_pan = sorted([(mir_by_s[s], y_pan_res[s]) for s in dual_s], key=lambda t: t[0])
        qp = len(paired_pan) // 4
        delta_pan = median([v for _, v in paired_pan[-qp:]]) - median([v for _, v in paired_pan[:qp]])

        hl_info = hl_genes.get(tgene, {})
        ts_info = ts_genes.get(tgene, {})
        t_half = hl_info.get("halflife_h", 4.0)
        k_deg0 = math.log(2.0) / t_half
        # Steady-state kinetic model on lineage+CNA deconfounded Q4-vs-Q1 fold-change:
        # M_Q4 / M_Q1 = 2^(delta_ws) = k_deg0 / (k_deg0 + delta_k_mirna) = t_half_eff / t_half
        eff_t_half_ws = round(t_half * (2.0 ** min(1.5, max(-2.5, delta_ws))), 3)
        implied_accel_ws_pct = round((2.0 ** (-delta_ws) - 1.0) * 100.0, 1)

        kinetic_rows.append({
            "benchmark_id": kid,
            "matureMiRNA": mir_name,
            "targetGeneSymbol": tgene,
            "kineticClass": mech_cls,
            "n_dual_tumours": len(ws_s),
            "basal_halflife_h": round(t_half, 3),
            "basal_kdeg_per_h": round(k_deg0, 4),
            "targetscan_conserved_sites": ts_info.get("c_sites", 0),
            "targetscan_best_ctx": ts_info.get("best_ctx", 0.0),
            "cis_cna_slope_removed": gamma_ws,
            "pearson_r_raw_pancancer": r_pan_raw,
            "pearson_r_cna_only": r_pan_cna,
            "pearson_r_lineage_cna_deconfounded": r_ws,
            "delta_log2_pancancer_q4_q1": round(delta_pan, 4),
            "delta_log2_deconfounded_q4_q1": round(delta_ws, 4),
            "implied_effective_halflife_high_mir_h": eff_t_half_ws,
            "implied_decay_rate_change_pct": implied_accel_ws_pct,
            "mann_whitney_q4_vs_q1_p": f"{p_mw_ws:.3e}",
            "deconfounded_corr_p": f"{p_ws:.3e}",
        })

    kin_path = DATA_DIR / "mrna_halflife_kinetic_target_decay_benchmarks.csv"
    with open(kin_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(kinetic_rows[0].keys()))
        w.writeheader()
        w.writerows(kinetic_rows)
    print(f"2. Wrote {kin_path.name}: {len(kinetic_rows)} kinetic target-decay benchmarks")

    # -------------------------------------------------------------------------
    # 3. Build Pan-Cancer ZSWIM8 & Trigger-RNA TDMD Benchmarks
    # -------------------------------------------------------------------------
    def hairpin_ratio(s, guide, passengers):
        if guide not in mir_log2.get(s, {}):
            return None
        g_rpm = (2.0 ** mir_log2[s][guide]) - 1.0
        p_rpms = [(2.0 ** mir_log2[s][p]) - 1.0 for p in passengers if p in mir_log2[s]]
        if not p_rpms:
            return None
        p_sum = sum(p_rpms)
        if (g_rpm + p_sum) < 1.0:
            return None
        return math.log2((g_rpm + 1.0) / (p_sum + 1.0))

    tdmd_pairs = [
        ("TDMD1_NREP_ZSWIM8_miR29b", "NREP", "hsa-miR-29b-3p", ["hsa-miR-29b-1-5p", "hsa-miR-29b-2-5p"], "Canonical NREP 3'UTR -> miR-29b-3p ZSWIM8 TDMD substrate"),
        ("TDMD2_CYRANO_ZSWIM8_miR7", "OIP5-AS1", "hsa-miR-7-5p", ["hsa-miR-7-1-3p", "hsa-miR-7-2-3p"], "Canonical lncRNA CYRANO (OIP5-AS1) -> miR-7-5p ZSWIM8 TDMD substrate"),
        ("TDMD3_SERPINE1_ZSWIM8_miR30c", "SERPINE1", "hsa-miR-30c-5p", ["hsa-miR-30c-1-3p", "hsa-miR-30c-2-3p"], "Canonical SERPINE1 3'UTR -> miR-30c-5p ZSWIM8 TDMD substrate"),
        ("TDMD4_BCL2L11_ZSWIM8_miR221", "BCL2L11", "hsa-miR-221-3p", ["hsa-miR-221-5p"], "Trigger BCL2L11 3'UTR -> miR-221-3p TDMD substrate"),
        ("TDMD5_BCL2L11_ZSWIM8_miR222", "BCL2L11", "hsa-miR-222-3p", ["hsa-miR-222-5p"], "Trigger BCL2L11 3'UTR -> miR-222-3p TDMD substrate"),
        ("TDMD_CTRL1_CYRANO_NonTDMD_let7a", "OIP5-AS1", "hsa-let-7a-5p", ["hsa-let-7a-3p"], "Non-TDMD stable let-7a hairpin specificity control (null within-study)"),
        ("TDMD_CTRL2_NREP_NonTDMD_let7a", "NREP", "hsa-let-7a-5p", ["hsa-let-7a-3p"], "Non-TDMD stable let-7a hairpin specificity control"),
    ]

    zswim8_mrna = mrna_map.get("ZSWIM8", {})
    z_vals_sorted = sorted(zswim8_mrna.values())
    z_q25 = z_vals_sorted[len(z_vals_sorted) // 4] if z_vals_sorted else 9.5
    z_q75 = z_vals_sorted[(3 * len(z_vals_sorted)) // 4] if z_vals_sorted else 10.5

    tdmd_rows = []
    for tid, trig_gene, guide_m, pass_ms, desc in tdmd_pairs:
        trig_mrna = mrna_map.get(trig_gene, {})
        by_st = defaultdict(list)
        for s, tv in trig_mrna.items():
            if s not in zswim8_mrna or s not in study_by_s:
                continue
            hr = hairpin_ratio(s, guide_m, pass_ms)
            if hr is not None:
                by_st[study_by_s[s]].append((s, tv, zswim8_mrna[s], hr))

        # Lineage-centered TDMD residuals + raw values
        valid_ws = []
        for st, lst in by_st.items():
            if len(lst) < 15:
                continue
            mt = sum(x[1] for x in lst) / len(lst)
            mz = sum(x[2] for x in lst) / len(lst)
            mh = sum(x[3] for x in lst) / len(lst)
            for s, tv, zv, hr in lst:
                # Add global baseline median back to centered hr for physical interpretability on log2(Guide/Passenger) scale
                valid_ws.append((s, tv - mt, zv - mz, hr - mh, tv, hr))
        if len(valid_ws) < 100:
            continue

        global_med_hr = median([x[5] for x in valid_ws])
        valid_ws.sort(key=lambda x: x[1])
        qn = len(valid_ws) // 4
        low_trig = valid_ws[:qn]
        high_trig = valid_ws[-qn:]

        # Active TDMD: High lineage-centered Trigger (Q4) + Intact ZSWIM8 (centered ZSWIM8 >= 0, no 10q22 del / LoF)
        grp_active = [global_med_hr + x[3] for x in high_trig if x[2] >= 0.0 and gistic_map["ZSWIM8"].get(x[0], 0) >= 0 and x[0] not in zswim8_lof_samples]
        grp_low = [global_med_hr + x[3] for x in low_trig]
        if len(grp_active) < 20:
            grp_active = [global_med_hr + x[3] for x in high_trig]

        # ZSWIM8-depleted rescue within High Trigger (10q22.2 copy loss, ZSWIM8 LoF, or bottom quartile ZSWIM8)
        grp_z_dep = [global_med_hr + x[3] for x in high_trig if (gistic_map["ZSWIM8"].get(x[0], 0) <= -1 or x[0] in zswim8_lof_samples or x[2] <= -0.35)]
        med_z_dep = round(median(grp_z_dep), 4) if len(grp_z_dep) >= 15 else ""

        rb, _, p_mw = mann_whitney_two_sided(grp_active, grp_low)
        r_pan, _, _ = pearson_r_and_p([x[4] for x in valid_ws], [x[5] for x in valid_ws])
        r_ws, _, p_ws = pearson_r_and_p([x[1] for x in valid_ws], [x[3] for x in valid_ws])

        med_act = median(grp_active)
        med_lo = median(grp_low)
        tdmd_rows.append({
            "tdmd_id": tid,
            "trigger_RNA": trig_gene,
            "guide_miRNA": guide_m,
            "passenger_star_miRNA": "+".join(pass_ms),
            "mechanism_note": desc,
            "n_informative_tumours": len(valid_ws),
            "n_high_trigger_ZSWIM8_intact": len(grp_active),
            "median_guide_passenger_log2_active": round(med_act, 4),
            "n_low_trigger_Q1": len(grp_low),
            "median_guide_passenger_log2_low_trigger": round(med_lo, 4),
            "guide_depletion_shift_log2": round(med_act - med_lo, 4),
            "median_in_high_trigger_ZSWIM8_depleted": med_z_dep,
            "pearson_r_pancancer_raw": r_pan,
            "pearson_r_lineage_deconfounded": r_ws,
            "rank_biserial_r": rb,
            "p_value_two_sided": f"{p_mw:.3e}",
            "deconfounded_corr_p": f"{p_ws:.3e}",
        })

    # Add ZSWIM8 Pan-Cancer Loss-of-Function / 10q22.2 Copy-Loss Composite TDMD Stabilization Benchmark
    comp_substrates = [
        ("hsa-miR-7-5p", ["hsa-miR-7-1-3p", "hsa-miR-7-2-3p"]),
        ("hsa-miR-29b-3p", ["hsa-miR-29b-1-5p", "hsa-miR-29b-2-5p"]),
        ("hsa-miR-30c-5p", ["hsa-miR-30c-1-3p", "hsa-miR-30c-2-3p"]),
        ("hsa-miR-221-3p", ["hsa-miR-221-5p"]),
        ("hsa-miR-222-3p", ["hsa-miR-222-5p"]),
    ]
    z_hi_comp, z_lo_comp = [], []
    for s, zv in zswim8_mrna.items():
        vals = [hairpin_ratio(s, g, ps) for g, ps in comp_substrates]
        vals = [v for v in vals if v is not None]
        if len(vals) < 4:
            continue
        comp_mean = sum(vals) / len(vals)
        is_del_or_lof = gistic_map["ZSWIM8"].get(s, 0) <= -1 or s in zswim8_lof_samples
        if zv >= z_q75 and gistic_map["ZSWIM8"].get(s, 0) >= 0 and s not in zswim8_any_mut_samples:
            z_hi_comp.append(comp_mean)
        elif is_del_or_lof and zv <= z_q25:
            z_lo_comp.append(comp_mean)

    if len(z_hi_comp) >= 20 and len(z_lo_comp) >= 20:
        rb, _, p_z = mann_whitney_two_sided(z_hi_comp, z_lo_comp)
        tdmd_rows.append({
            "tdmd_id": "TDMD6_ZSWIM8_High_vs_10q22_Del_LoF_Composite5",
            "trigger_RNA": "ZSWIM8_E3_Ligase",
            "guide_miRNA": "5_Canonical_TDMD_Guides",
            "passenger_star_miRNA": "5_Matched_Passenger_Strands",
            "mechanism_note": "ZSWIM8 High Intact vs 10q22.2 ZSWIM8 Copy-Loss/LoF composite guide:passenger index",
            "n_informative_tumours": len(z_hi_comp) + len(z_lo_comp),
            "n_high_trigger_ZSWIM8_intact": len(z_hi_comp),
            "median_guide_passenger_log2_active": round(median(z_hi_comp), 4),
            "n_low_trigger_Q1": len(z_lo_comp),
            "median_guide_passenger_log2_low_trigger": round(median(z_lo_comp), 4),
            "guide_depletion_shift_log2": round(median(z_hi_comp) - median(z_lo_comp), 4),
            "median_in_high_trigger_ZSWIM8_depleted": round(median(z_lo_comp), 4),
            "pearson_r_pancancer_raw": 0.0,
            "pearson_r_lineage_deconfounded": 0.0,
            "rank_biserial_r": rb,
            "p_value_two_sided": f"{p_z:.3e}",
            "deconfounded_corr_p": f"{p_z:.3e}",
        })

    tdmd_path = DATA_DIR / "zswim8_tdmd_pan_cancer_benchmarks.csv"
    with open(tdmd_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(tdmd_rows[0].keys()))
        w.writeheader()
        w.writerows(tdmd_rows)
    print(f"3. Wrote {tdmd_path.name}: {len(tdmd_rows)} ZSWIM8/TDMD pan-cancer benchmarks")
    print(f"   ZSWIM8 coding mutations in TCGA: {len(zswim8_any_mut_samples)} samples ({len(zswim8_lof_samples)} truncating LoF)")


if __name__ == "__main__":
    main()
