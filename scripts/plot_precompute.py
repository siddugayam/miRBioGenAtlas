#!/usr/bin/env python3
"""Precompute compact, exact empirical Kaplan-Meier, ClinVar ROC, HRD, and Pharmacogenomic plot arrays."""

import csv
import gzip
import json
import math
import pathlib
import random
from collections import defaultdict

REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
EXT_DIR = DATA_DIR / "raw_snapshot" / "external"


def _km_step_curve(pairs, max_month=120.0):
    clean = sorted(
        (float(t), int(e))
        for t, e in pairs
        if t is not None and t != "" and float(t) > 0 and str(e) in ("0", "1", 0, 1)
    )
    n_tot = len(clean)
    if n_tot < 4:
        return {"n": n_tot, "ev": 0, "med": None, "risk": [0] * 6, "pts": [[0.0, 1.0, 1.0, 1.0]]}
    ev_tot = sum(e for _, e in clean)
    risk_grid = [sum(1 for t, _ in clean if t >= m) for m in (0, 24, 48, 72, 96, 120)]

    s_val = 1.0
    gw_sum = 0.0
    pts = [[0.0, 1.0, 1.0, 1.0]]
    med_surv = None
    n_risk = n_tot
    i = 0
    while i < n_tot:
        t_cur = clean[i][0]
        d_i = 0
        c_i = 0
        while i < n_tot and clean[i][0] == t_cur:
            if clean[i][1] == 1:
                d_i += 1
            else:
                c_i += 1
            i += 1
        if d_i > 0 and n_risk > 0:
            s_val *= (1.0 - d_i / n_risk)
            if n_risk > d_i:
                gw_sum += d_i / (n_risk * (n_risk - d_i))
            se = s_val * math.sqrt(gw_sum)
            lo = max(0.0, round(s_val - 1.96 * se, 4))
            hi = min(1.0, round(s_val + 1.96 * se, 4))
            if med_surv is None and s_val <= 0.5:
                med_surv = round(t_cur, 1)
            if t_cur <= max_month:
                pts.append([round(t_cur, 2), round(s_val, 4), lo, hi])
        n_risk -= (d_i + c_i)

    if len(pts) > 56:
        step = max(1, len(pts) // 52)
        pts = [pts[0]] + [pts[k] for k in range(1, len(pts) - 1, step)] + [pts[-1]]
    last_obs = min(max_month, clean[-1][0])
    if pts[-1][0] < last_obs:
        pts.append([round(last_obs, 2), pts[-1][1], pts[-1][2], pts[-1][3]])

    return {"n": n_tot, "ev": ev_tot, "med": med_surv, "risk": risk_grid, "pts": pts}


def _roc_curve_points(labels_scores):
    """Compute empirical (FPR, TPR) curve downsampled to <= 55 knots."""
    pairs = sorted(labels_scores, key=lambda t: -t[1])
    n_pos = sum(1 for y, _ in pairs if y == 1)
    n_neg = sum(1 for y, _ in pairs if y == 0)
    if n_pos < 3 or n_neg < 3:
        return [[0.0, 0.0], [1.0, 1.0]]
    tp = 0
    fp = 0
    pts = [[0.0, 0.0]]
    i = 0
    m = len(pairs)
    while i < m:
        s_cur = pairs[i][1]
        while i < m and pairs[i][1] == s_cur:
            if pairs[i][0] == 1:
                tp += 1
            else:
                fp += 1
            i += 1
        pts.append([round(fp / n_neg, 4), round(tp / n_pos, 4)])
    if len(pts) > 55:
        step = max(1, len(pts) // 50)
        pts = [pts[0]] + [pts[k] for k in range(1, len(pts) - 1, step)] + [pts[-1]]
    if pts[-1] != [1.0, 1.0]:
        pts.append([1.0, 1.0])
    return pts


def _box_and_jitter(vals, max_pts=42, rng_seed=42):
    s = sorted(float(v) for v in vals)
    n = len(s)
    if not n:
        return {"n": 0, "q10": 0, "q25": 0, "med": 0, "q75": 0, "q90": 0, "pts": []}

    def q_at(p):
        idx = p * (n - 1)
        lo = int(math.floor(idx))
        hi = min(n - 1, lo + 1)
        return round(s[lo] + (idx - lo) * (s[hi] - s[lo]), 4)

    rng = random.Random(rng_seed)
    chosen = s if n <= max_pts else sorted(rng.sample(s, max_pts))
    return {
        "n": n,
        "q10": q_at(0.10),
        "q25": q_at(0.25),
        "med": q_at(0.50),
        "q75": q_at(0.75),
        "q90": q_at(0.90),
        "pts": [round(x, 4) for x in chosen],
    }


def build_interactive_plot_bundle():
    # 1. Load TCGA sample-level & patient-level data for Kaplan-Meier + HRD
    ago2_cna = {}
    ago134_loss = set()
    ago134_dip = set()
    ago134_by_s = defaultdict(list)
    lin28_z = {}
    smad4_inact = set()
    smad4_wt_dip = set()
    tp53_inact = set()
    tp53_wt_dip = set()

    with gzip.open(DATA_DIR / "tcga_pancan_miRNA_biogenesis_sample_level_alterations.csv.gz", "rt", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            s = r["sampleId"]
            g = r["geneSymbol"]
            cna = int(r["gistic2DiscreteCNA"]) if r["gistic2DiscreteCNA"] != "" else 0
            mut = int(r["nonsynMutationCount"]) if r["nonsynMutationCount"] != "" else 0
            mz = float(r["mrnaZscore"]) if r["mrnaZscore"] != "" else None
            if g == "AGO2":
                ago2_cna[s] = cna
            elif g in ("AGO1", "AGO3", "AGO4"):
                ago134_by_s[s].append(cna)
            elif g in ("LIN28A", "LIN28B") and mz is not None:
                lin28_z[s] = max(lin28_z.get(s, -99.0), mz)
            elif g == "SMAD4":
                if mut > 0 or cna == -2:
                    smad4_inact.add(s)
                elif mut == 0 and cna == 0:
                    smad4_wt_dip.add(s)
            elif g == "TP53":
                if mut > 0 or cna == -2:
                    tp53_inact.add(s)
                elif mut == 0 and cna == 0:
                    tp53_wt_dip.add(s)

    for s, cs in ago134_by_s.items():
        if len(cs) == 3:
            if all(c <= -1 for c in cs):
                ago134_loss.add(s)
            elif all(c == 0 for c in cs):
                ago134_dip.add(s)

    with open(DATA_DIR / "tcga_pancan_miRNA_biogenesis_patient_level_burden.csv", "r", encoding="utf-8") as f:
        pb = list(csv.DictReader(f))

    km_curves = {}
    tcga_km_defs = [
        ("S6_LIN28AB_Oncofetal_Reactivation_Stratified_OS", "osMonths", "osEvent",
         lambda r: lin28_z.get(r["sampleId"], -99) >= 2.0,
         lambda r: -90 < lin28_z.get(r["sampleId"], -99) <= 0.0,
         "LIN28A/B Reactivated (Z ≥ 2)", "LIN28A/B Silent (Z ≤ 0)"),
        ("S4_AGO2_FocalAmp_p2_Stratified_OS", "osMonths", "osEvent",
         lambda r: ago2_cna.get(r["sampleId"]) == 2,
         lambda r: ago2_cna.get(r["sampleId"]) == 0,
         "8q24.3 AGO2 Focal +2 Amp", "AGO2 Diploid (0)"),
        ("S5_AGO2_FocalAmp_p2_Stratified_PFI", "pfsMonths", "pfsEvent",
         lambda r: ago2_cna.get(r["sampleId"]) == 2,
         lambda r: ago2_cna.get(r["sampleId"]) == 0,
         "8q24.3 AGO2 Focal +2 Amp", "AGO2 Diploid (0)"),
        ("S7_1p34_AGO1_3_4_CoDeletion_Stratified_OS", "osMonths", "osEvent",
         lambda r: r["sampleId"] in ago134_loss,
         lambda r: r["sampleId"] in ago134_dip,
         "1p34.3 AGO1/3/4 Co-Deleted", "1p34.3 Diploid"),
        ("S1_Core10_StrictAlter_Stratified_OS", "osMonths", "osEvent",
         lambda r: r["core10_has_strict_alter"] == "1",
         lambda r: r["core10_has_strict_alter"] == "0",
         "Core-10 Strict Altered", "Core-10 Unaltered"),
        ("S2_Core10_StrictAlter_Stratified_PFI", "pfsMonths", "pfsEvent",
         lambda r: r["core10_has_strict_alter"] == "1",
         lambda r: r["core10_has_strict_alter"] == "0",
         "Core-10 Strict Altered", "Core-10 Unaltered"),
        ("S3_Core10_StrictAlter_Stratified_DSS", "dssMonths", "dssEvent",
         lambda r: r["core10_has_strict_alter"] == "1",
         lambda r: r["core10_has_strict_alter"] == "0",
         "Core-10 Strict Altered", "Core-10 Unaltered"),
        ("S8_SMAD4_HighConf_Inactivation_Stratified_OS", "osMonths", "osEvent",
         lambda r: r["sampleId"] in smad4_inact,
         lambda r: r["sampleId"] in smad4_wt_dip,
         "SMAD4 Mut / DeepDel", "SMAD4 WT Diploid"),
        ("S9_TP53_PositiveControl_Stratified_OS", "osMonths", "osEvent",
         lambda r: r["sampleId"] in tp53_inact,
         lambda r: r["sampleId"] in tp53_wt_dip,
         "TP53 Mut / DeepDel", "TP53 WT Diploid"),
    ]
    for tid, t_col, e_col, fn_a, fn_b, lbl_a, lbl_b in tcga_km_defs:
        pa = [(r[t_col], r[e_col]) for r in pb if fn_a(r)]
        pb_ctl = [(r[t_col], r[e_col]) for r in pb if fn_b(r)]
        km_curves[tid] = {
            "lblA": lbl_a,
            "lblB": lbl_b,
            "maxT": 120,
            "A": _km_step_curve(pa, 120.0),
            "B": _km_step_curve(pb_ctl, 120.0),
        }

    # MSK-IMPACT KM curves (S10-S12)
    msk_gz = EXT_DIR / "msk_impact_10945_replication.json.gz"
    sat_am = {}
    with gzip.open(DATA_DIR / "miRNA_biogenesis_saturation_mutagenesis_213940_atlas.csv.gz", "rt", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            sat_am[(r["geneSymbol"], r["variant"].replace("p.", ""))] = r

    if msk_gz.exists():
        with gzip.open(msk_gz, "rt", encoding="utf-8") as f:
            msk = json.load(f)
        msk_alt = defaultdict(set)
        for s, g, alt_v in msk.get("cna_nonzero", []):
            if int(alt_v) == -2:
                msk_alt[g].add(s)
        for m in msk.get("mutations", []):
            g = m["g"]
            mt = m.get("mt", "")
            pc = (m.get("p") or "").replace("p.", "")
            is_p = ("Nonsense" in mt or "Frame_Shift" in mt or "Splice" in mt)
            sr = sat_am.get((g, pc))
            if sr and sr.get("alphamissenseScore") and float(sr["alphamissenseScore"]) >= 0.564:
                is_p = True
            if is_p:
                msk_alt[g].add(m["s"])

        for tid, g, lbl_a, lbl_b in [
            ("S_MSK_IMPACT_DICER1_Pathogenic_Stratified_OS", "DICER1", "MSK DICER1 Pathogenic/DeepDel", "MSK DICER1 Unaltered"),
            ("S_MSK_IMPACT_SMAD4_Pathogenic_Stratified_OS", "SMAD4", "MSK SMAD4 Pathogenic/DeepDel", "MSK SMAD4 Unaltered"),
            ("S_MSK_IMPACT_TP53_Pathogenic_Stratified_OS", "TP53", "MSK TP53 Pathogenic/DeepDel", "MSK TP53 Unaltered"),
        ]:
            pa, pb_ctl = [], []
            for s, rec in msk["samples"].items():
                tm = rec[3]
                st_str = str(rec[4] or "")
                if tm is None or tm == "" or float(tm) <= 0 or (not st_str.startswith("0") and not st_str.startswith("1")):
                    continue
                ev = 1 if st_str.startswith("1") else 0
                (pa if s in msk_alt[g] else pb_ctl).append((float(tm), ev))
            km_curves[tid] = {
                "lblA": lbl_a,
                "lblB": lbl_b,
                "maxT": 72,
                "A": _km_step_curve(pa, 72.0),
                "B": _km_step_curve(pb_ctl, 72.0),
            }

    # 2. HRD distributions across AGO2 GISTIC2 states (-2, -1, 0, +1, +2)
    hrd_by_state = []
    state_labels = [(-2, "−2 Deep Del"), (-1, "−1 Arm Loss"), (0, "0 Diploid"), (1, "+1 Arm Gain"), (2, "+2 Focal Amp")]
    for g_val, lbl in state_labels:
        vals = [float(r["hrdScore"]) for r in pb if r["hrdScore"] != "" and ago2_cna.get(r["sampleId"]) == g_val]
        stat = _box_and_jitter(vals, max_pts=48, rng_seed=100 + g_val)
        stat["state"] = g_val
        stat["label"] = lbl
        hrd_by_state.append(stat)

    # 3. Empirical ClinVar ROC curves across all 4 subsets & 5 predictors
    with open(DATA_DIR / "clinvar_clinical_variants_15genes_annotated.csv", "r", encoding="utf-8") as f:
        cv_rows = list(csv.DictReader(f))

    core10_set = {"DROSHA", "DGCR8", "XPO5", "DICER1", "TARBP2", "PRKRA", "AGO1", "AGO2", "AGO3", "AGO4"}
    cv_matched = []
    seen_cv = set()
    for r in cv_rows:
        cat = r.get("significanceCategory", "")
        if cat not in ("Pathogenic_or_Likely_Pathogenic", "Benign_or_Likely_Benign"):
            continue
        g = r["geneSymbol"]
        pc = (r.get("proteinChange") or "").replace("p.", "")
        if (g, pc) in seen_cv or (g, pc) not in sat_am:
            continue
        sr = sat_am[(g, pc)]
        if not sr.get("alphamissenseScore") or sr.get("esm1v_650m_llr", "") == "":
            continue
        seen_cv.add((g, pc))
        y = 1 if cat == "Pathogenic_or_Likely_Pathogenic" else 0
        stars = int(r["reviewStars"]) if str(r.get("reviewStars", "")).isdigit() else 0
        am = float(sr["alphamissenseScore"])
        e1v = -float(sr["esm1v_650m_llr"])
        e2 = -float(sr["esm2_3b_llr"]) if sr.get("esm2_3b_llr") != "" else 0.0
        if1 = -float(sr["esm_if1_3d_llr"]) if sr.get("esm_if1_3d_llr") != "" else 0.0
        comp = 0.55 * am + 0.25 * min(1.0, max(0.0, e1v / 12.0)) + 0.20 * min(1.0, max(0.0, if1 / 6.0))
        cv_matched.append((g, stars, y, am, comp, e1v, e2, if1))

    roc_subsets = {
        "All15_Missense_AllStars": lambda x: True,
        "All15_Missense_HighConf_ge2Stars": lambda x: x[1] >= 2,
        "NonTP53_14Genes_Missense_AllStars": lambda x: x[0] != "TP53",
        "Core10_Biogenesis_Missense_AllStars": lambda x: x[0] in core10_set,
    }
    roc_curves = {}
    for sub_key, filt in roc_subsets.items():
        sub = [x for x in cv_matched if filt(x)]
        roc_curves[sub_key] = {
            "n_pos": sum(1 for x in sub if x[2] == 1),
            "n_neg": sum(1 for x in sub if x[2] == 0),
            "AlphaMissense": _roc_curve_points([(x[2], x[3]) for x in sub]),
            "Joint_Composite": _roc_curve_points([(x[2], x[4]) for x in sub]),
            "ESM1v_650M": _roc_curve_points([(x[2], x[5]) for x in sub]),
            "ESM2_3B": _roc_curve_points([(x[2], x[6]) for x in sub]),
            "ESM_IF1_3D": _roc_curve_points([(x[2], x[7]) for x in sub]),
        }

    # 4. Pharmacogenomic Cell-Line IC50 Box + Jitter Distributions for all 18 Benchmarks
    pgx_dist = {}
    pgx_gz = EXT_DIR / "pediatric_target_and_ccle_266drugs.json.gz"
    if pgx_gz.exists():
        with gzip.open(pgx_gz, "rt", encoding="utf-8") as f:
            pgx_snap = json.load(f)["ccle_pharmacogenomics"]
        drugs = pgx_snap["drugs"]
        ctype = pgx_snap["sample_cancer_type"]
        solid_s = {
            s for s, ct in ctype.items()
            if "leuk" not in ct.lower() and "lymph" not in ct.lower() and "myelom" not in ct.lower() and "b-cell" not in ct.lower() and "t-cell" not in ct.lower()
        }
        cna_m = defaultdict(dict)
        for s, g, alt_v in pgx_snap["cna_nonzero"]:
            cna_m[s][g] = int(alt_v)
        mrna_m = defaultdict(dict)
        for s, g, val in pgx_snap["mrna_z"]:
            mrna_m[s][g] = float(val)
        mut_m = defaultdict(list)
        for s, g, pc, mt in pgx_snap["mutations"]:
            mut_m[s].append((g, pc, mt))
        ic50_m = defaultdict(dict)
        for s, didx, ic, _ in pgx_snap["dose_response"]:
            ic50_m[drugs[didx]][s] = float(ic)

        all_p = set(cna_m.keys()) | set(mrna_m.keys())
        s_tp53_m = {s for s in all_p if any(g == "TP53" for g, _, _ in mut_m.get(s, []))}
        s_tp53_w = all_p - s_tp53_m
        s_lin_hi = {s for s in solid_s if max(mrna_m.get(s, {}).get("LIN28A", -9), mrna_m.get(s, {}).get("LIN28B", -9)) >= 1.5}
        s_lin_lo = {s for s in solid_s if s in mrna_m and max(mrna_m[s].get("LIN28A", 0), mrna_m[s].get("LIN28B", 0)) < 0.0}
        ago_l = sorted(
            (mrna_m[s]["AGO1"] + mrna_m[s]["AGO3"] + mrna_m[s]["AGO4"], s)
            for s in solid_s
            if all(g in mrna_m.get(s, {}) for g in ("AGO1", "AGO3", "AGO4"))
        )
        qn = len(ago_l) // 4
        s_1p_q1 = {s for _, s in ago_l[:qn]}
        s_1p_q4 = {s for _, s in ago_l[-qn:]}
        s_ago2_a = {s for s in all_p if cna_m.get(s, {}).get("AGO2") == 2}
        s_ago2_d = {s for s in all_p if s in mrna_m and cna_m.get(s, {}).get("AGO2", 0) == 0}
        s_c10_m, s_c10_w = set(), set()
        for s in all_p:
            drv = False
            for g, pc, mt in mut_m.get(s, []):
                if g not in core10_set:
                    continue
                if "Nonsense" in mt or "Frame_Shift" in mt or "Splice" in mt:
                    drv = True
                else:
                    sr = sat_am.get((g, pc))
                    if sr and sr.get("alphamissenseScore") and float(sr["alphamissenseScore"]) >= 0.564:
                        drv = True
            (s_c10_m if drv else s_c10_w).add(s)

        stratum_groups = {
            "PGX_CTRL": (s_tp53_m, s_tp53_w),
            "PGX_LIN28": (s_lin_hi, s_lin_lo),
            "PGX_1P34": (s_1p_q1, s_1p_q4),
            "PGX_CORE10": (s_c10_m, s_c10_w),
            "PGX_AGO2AMP": (s_ago2_a, s_ago2_d),
        }
        with open(DATA_DIR / "validation_gdsc_ccle_pharmacogenomic_benchmarks.csv", "r", encoding="utf-8") as f:
            for idx_b, r in enumerate(csv.DictReader(f)):
                bid = r["benchmark_id"]
                dname = r["compound"]
                pref = "_".join(bid.split("_")[:2])
                ga, gb = stratum_groups[pref]
                va = [ic50_m[dname][s] for s in ga if s in ic50_m[dname] and ic50_m[dname][s] > 0]
                vb = [ic50_m[dname][s] for s in gb if s in ic50_m[dname] and ic50_m[dname][s] > 0]
                pgx_dist[bid] = {
                    "drug": dname,
                    "stratum": r["biomarker_stratum"],
                    "target": r["molecular_target"],
                    "A": _box_and_jitter(va, max_pts=38, rng_seed=200 + idx_b),
                    "B": _box_and_jitter(vb, max_pts=44, rng_seed=300 + idx_b),
                }

    # 5. Empirical 9,578-tumour small-RNA 5p:3p reference distribution for standalone user scoring
    d53_vals = []
    l7_vals = []
    slicer_vals = []
    with open(DATA_DIR / "tcga_pancan_miRNA_biogenesis_mirnaseq_functional_readouts.csv", "r", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r.get("mirna_duplex_5p_3p_log2_ratio", "") != "":
                d53_vals.append(float(r["mirna_duplex_5p_3p_log2_ratio"]))
            if r.get("let7_family_mean_log2_rpm", "") != "":
                l7_vals.append(float(r["let7_family_mean_log2_rpm"]))
            if r.get("mir451a_minus_mir144_5p_log2", "") != "":
                slicer_vals.append(float(r["mir451a_minus_mir144_5p_log2"]))
    d53_vals.sort()
    l7_vals.sort()
    slicer_vals.sort()

    def _pct_grid(arr):
        if not arr:
            return [0.0] * 101
        m = len(arr) - 1
        return [round(arr[int(round(p / 100.0 * m))], 4) for p in range(101)]

    hist_lo, hist_hi, n_bins = -1.44, 1.08, 36
    bw = (hist_hi - hist_lo) / n_bins
    hist_counts = [0] * n_bins
    for v in d53_vals:
        bi = int((v - hist_lo) / bw)
        if 0 <= bi < n_bins:
            hist_counts[bi] += 1

    mir_ref = {
        "n_tcga": len(d53_vals),
        "wt_med": 0.4753,
        "iiib_med": -0.1116,
        "d53_pct": _pct_grid(d53_vals),
        "let7_pct": _pct_grid(l7_vals),
        "slicer_pct": _pct_grid(slicer_vals),
        "hist_lo": hist_lo,
        "hist_hi": hist_hi,
        "hist_bins": hist_counts,
    }

    return {
        "km": km_curves,
        "hrd_boxes": hrd_by_state,
        "roc": roc_curves,
        "pgx_dist": pgx_dist,
        "mir_ref": mir_ref,
    }


if __name__ == "__main__":
    out = build_interactive_plot_bundle()
    js_len = len(json.dumps(out, separators=(",", ":")))
    print(f"Precomputed interactive plot bundle: {js_len / 1024:.1f} KB | KM={len(out['km'])} | ROC={len(out['roc'])} | HRD={len(out['hrd_boxes'])} | PGX={len(out['pgx_dist'])}")
