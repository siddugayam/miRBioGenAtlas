#!/usr/bin/env python3
"""Build pediatric oncology (N = 3,511) and 266-compound CCLE/GDSC pharmacogenomic validation CSVs."""

import csv
import gzip
import json
import math
import pathlib
import statistics
import sys
from collections import Counter, defaultdict

REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
EXT_DIR = DATA_DIR / "raw_snapshot" / "external"

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from multimodal_extensions import mann_whitney_z_and_p

DRUG_MECHANISMS = {
    "Nutlin-3a-": ("MDM2–TP53 antagonist", "p53 pathway (positive control)"),
    "SB505124": ("TGFBR1 / ALK4/5/7 kinase inhibitor", "TGF-beta / SMAD signalling"),
    "SB52334": ("TGFBR1 / ALK5 kinase inhibitor", "TGF-beta / SMAD signalling"),
    "AZD8055": ("ATP-competitive mTORC1/mTORC2 inhibitor", "PI3K / AKT / mTOR signalling"),
    "Vorinostat": ("Pan-HDAC class I/II inhibitor (FDA-approved)", "Chromatin histone acetylation"),
    "CAY10603": ("Selective HDAC6 deacetylase inhibitor", "Chromatin / cytoskeleton acetylation"),
    "I-BET-762": ("BET bromodomain (BRD2/3/4) inhibitor (Molibresib)", "Bromodomain / super-enhancer transcription"),
    "NSC-207895": ("MDM4 (MDMX) inhibitor / p53 transcriptional activator", "p53 / apoptosis regulation"),
    "Cisplatin": ("Platinum DNA crosslinker (FDA-approved)", "DNA damage / replication stress"),
    "Refametinib-1": ("Allosteric MEK1/2 kinase inhibitor", "MAPK / ERK–AGO2 signalling"),
    "Refametinib-2": ("Allosteric MEK1/2 kinase inhibitor (GDSC2)", "MAPK / ERK–AGO2 signalling"),
    "Selumetinib-2": ("Allosteric MEK1/2 inhibitor (FDA-approved)", "MAPK / ERK–AGO2 signalling"),
    "Trametinib": ("Allosteric MEK1/2 inhibitor (FDA-approved)", "MAPK / ERK–AGO2 signalling"),
    "PD0325901": ("Allosteric MEK1/2 inhibitor (Mirdametinib)", "MAPK / ERK–AGO2 signalling"),
    "Afatinib-2": ("Irreversible EGFR / ERBB2/4 inhibitor (FDA-approved)", "RTK / ERBB signalling"),
    "Bleomycin": ("Radiomimetic DNA double-strand break agent", "DNA double-strand break / DDRNA repair"),
    "BI-2536": ("ATP-competitive PLK1 mitotic kinase inhibitor", "Mitotic spindle / cell cycle"),
    "GSK650394": ("SGK1/SGK2 serine/threonine kinase inhibitor", "AGC kinase growth signalling"),
    "Doxorubicin": ("Topoisomerase II poison / DNA intercalator", "DNA double-strand break / TOP2"),
    "Elesclomol": ("Mitochondrial oxidative stress / cuproptosis inducer", "Mitochondrial ROS / copper ionophore"),
    "Olaparib-2": ("PARP1/2 catalytic & trapping inhibitor (FDA-approved)", "Homologous recombination / BER"),
    "Talazoparib": ("Potent PARP1/2 trapping inhibitor (FDA-approved)", "Homologous recombination / BER"),
}


def write_csv(path: pathlib.Path, fieldnames: list, rows: list):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)


def clingen_tier_from_scores(gene: str, alt: str, am, in_pocket: bool, loeuf: float) -> str:
    if alt == "*":
        return "PVS1_LoF" if (loeuf < 0.40 or gene == "TP53") else "LoF_Mod"
    base = "Indeterminate"
    if am is not None:
        if am >= 0.86:
            base = "PP3_Strong"
        elif am >= 0.80:
            base = "PP3_Mod"
        elif am < 0.15:
            base = "BP4_Strong"
        elif am < 0.34:
            base = "BP4_Mod"
    if in_pocket and (am is None or am >= 0.34):
        return "PM1_Pocket" if base == "Indeterminate" else f"{base}+PM1"
    return base


def build_layers():
    snap_path = EXT_DIR / "pediatric_target_and_ccle_266drugs.json.gz"
    if not snap_path.exists():
        raise FileNotFoundError(f"Missing snapshot: {snap_path}")

    with gzip.open(snap_path, "rt", encoding="utf-8") as f:
        snap = json.load(f)

    loeuf_by_g = {}
    with open(DATA_DIR / "miRNA_biogenesis_gene_panel_metadata.csv", "r", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            loeuf_by_g[r["geneSymbol"]] = float(r["gnomad_LOEUF"]) if r.get("gnomad_LOEUF") else 0.99

    sat = {}
    with gzip.open(DATA_DIR / "miRNA_biogenesis_saturation_mutagenesis_213940_atlas.csv.gz", "rt", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            sat[(r["geneSymbol"], r["variant"].replace("p.", ""))] = r

    # 1. Pediatric Cohort Summary & 3D Variant Table
    core10 = {"DROSHA", "DGCR8", "XPO5", "DICER1", "TARBP2", "PRKRA", "AGO1", "AGO2", "AGO3", "AGO4"}
    ped_summary_rows = []
    ped_var_counter = Counter()
    ped_var_cohorts = defaultdict(Counter)
    ped_var_hist = defaultdict(Counter)
    ped_var_mtype = {}

    for sid, d in snap["pediatric_cohorts"].items():
        n_seq = int(d["n_sequenced"])
        n_cna = int(d["n_cna"])
        c10_samples = set()
        micro_samples = set()
        dicer_samples = set()
        pkt_samples = set()
        tp53_samples = set()

        for m in d["mutations"]:
            g = m["geneSymbol"]
            pc = (m.get("proteinChange") or m.get("mutationType") or "").replace("p.", "")
            s = m["sampleId"]
            hist = d["sample_cancer_type"].get(s, d["name"].split("(")[0].strip())
            if g == "TP53":
                tp53_samples.add(s)
            elif g in core10:
                c10_samples.add(s)
                if g in ("DROSHA", "DGCR8"):
                    micro_samples.add(s)
                if g == "DICER1":
                    dicer_samples.add(s)
            sr = sat.get((g, pc))
            in_pkt = False
            if sr:
                dists = [float(sr[k]) for k in ("distSubstrateA", "distMetalA", "distPartnerA") if sr.get(k, "") != ""]
                in_pkt = bool(dists and min(dists) <= 6.0)
            if in_pkt and g in core10:
                pkt_samples.add(s)
            if g != "TP53" or (in_pkt and pc in ("R175H", "R248Q", "R273C", "R273H", "R248W")):
                ped_var_counter[(g, pc)] += 1
                ped_var_cohorts[(g, pc)][sid] += 1
                ped_var_hist[(g, pc)][hist] += 1
                ped_var_mtype[(g, pc)] = m.get("mutationType", "")

        lin28b_gain = sum(1 for _, g, alt in d["cna_nonzero"] if g == "LIN28B" and int(alt) >= 1)
        ago2_amp = sum(1 for _, g, alt in d["cna_nonzero"] if g == "AGO2" and int(alt) == 2)

        ped_summary_rows.append({
            "studyId": sid,
            "cohortName": d["name"],
            "n_sequenced": n_seq,
            "n_cna_profiled": n_cna,
            "core10_mut_n": len(c10_samples),
            "core10_mut_pct": round(len(c10_samples) / n_seq * 100.0, 2) if n_seq else 0.0,
            "microprocessor_DROSHA_DGCR8_mut_n": len(micro_samples),
            "dicer1_mut_n": len(dicer_samples),
            "core10_3d_pocket_mut_n": len(pkt_samples),
            "tp53_mut_n": len(tp53_samples),
            "lin28b_6q_gain_n": lin28b_gain if n_cna else "",
            "lin28b_6q_gain_pct": round(lin28b_gain / n_cna * 100.0, 2) if n_cna else "",
            "ago2_8q_focal_amp_n": ago2_amp if n_cna else "",
        })

    ped_var_rows = []
    for (g, pc), cnt in sorted(ped_var_counter.items(), key=lambda kv: (kv[0][0] == "TP53", -kv[1], kv[0][0], kv[0][1])):
        sr = sat.get((g, pc))
        am = float(sr["alphamissenseScore"]) if sr and sr.get("alphamissenseScore") else None
        e2 = float(sr["esm2_3b_llr"]) if sr and sr.get("esm2_3b_llr") else None
        if1 = float(sr["esm_if1_3d_llr"]) if sr and sr.get("esm_if1_3d_llr") else None
        dna = float(sr["distSubstrateA"]) if sr and sr.get("distSubstrateA") else None
        dmet = float(sr["distMetalA"]) if sr and sr.get("distMetalA") else None
        pdb = sr["pdbComplexId"] if sr and sr.get("pdbComplexId") else ""
        in_pkt = (dna is not None and dna <= 6.0) or (dmet is not None and dmet <= 6.0)
        is_trunc = "*" in pc or "fs" in pc or "splice" in pc or "Nonsense" in ped_var_mtype.get((g, pc), "")
        alt_tok = "*" if is_trunc else (pc[-1] if len(pc) >= 3 and pc[-1].isalpha() else "")
        acmg_code = clingen_tier_from_scores(g, "*" if is_trunc else alt_tok, am, in_pkt, loeuf_by_g.get(g, 0.5))
        if is_trunc:
            mech = "Truncating_LoF"
        elif am is not None and am >= 0.564:
            mech = "Fold_Preserving_Catalytic_or_Interface" if (if1 is not None and if1 > -1.5) else "Thermodynamic_Fold_Destabilizing"
        else:
            mech = "Tolerated_Neutral"

        ped_var_rows.append({
            "geneSymbol": g,
            "proteinChange": pc,
            "pediatricCount_N3511": cnt,
            "clingenAcmg": acmg_code,
            "mechanismClass": mech,
            "pdbComplexId": pdb,
            "distRNA_A": round(dna, 2) if dna is not None else "",
            "distMetal_A": round(dmet, 2) if dmet is not None else "",
            "alphamissenseScore": round(am, 4) if am is not None else "",
            "esm2_3b_llr": round(e2, 2) if e2 is not None else "",
            "esm_if1_3d_dlogp": round(if1, 2) if if1 is not None else "",
            "cohorts": "; ".join(f"{k}({v})" for k, v in ped_var_cohorts[(g, pc)].most_common(3)),
            "topHistologies": "; ".join(f"{k}({v})" for k, v in ped_var_hist[(g, pc)].most_common(2)),
        })

    write_csv(DATA_DIR / "pediatric_oncogenomic_6cohorts_summary.csv", list(ped_summary_rows[0].keys()), ped_summary_rows)
    write_csv(DATA_DIR / "pediatric_microprocessor_and_dicer1_3d_variants.csv", list(ped_var_rows[0].keys()), ped_var_rows)

    # 2. CCLE / GDSC 266-Drug Pharmacogenomic Validation (with Tissue-Centered Residual Deconfounding)
    pgx = snap["ccle_pharmacogenomics"]
    drugs = pgx["drugs"]
    ctype = pgx["sample_cancer_type"]
    solid_s = {s for s, ct in ctype.items() if "leuk" not in ct.lower() and "lymph" not in ct.lower() and "myelom" not in ct.lower() and "b-cell" not in ct.lower() and "t-cell" not in ct.lower()}

    cna_map = defaultdict(dict)
    for s, g, alt in pgx["cna_nonzero"]:
        cna_map[s][g] = int(alt)
    mrna_map = defaultdict(dict)
    for s, g, val in pgx["mrna_z"]:
        mrna_map[s][g] = float(val)
    mut_map = defaultdict(list)
    for s, g, pc, mt in pgx["mutations"]:
        mut_map[s].append((g, pc, mt))

    ic50_map = defaultdict(dict)
    auc_map = defaultdict(dict)
    for s, didx, ic, au in pgx["dose_response"]:
        dname = drugs[didx]
        ic50_map[dname][s] = float(ic)
        if au is not None:
            auc_map[dname][s] = float(au)

    # Compute within-cancer-type median-centered log10(IC50) residuals
    resid_map = defaultdict(dict)
    for dname, dvals in ic50_map.items():
        by_ct = defaultdict(list)
        for s, v in dvals.items():
            if v > 0 and s in ctype:
                by_ct[ctype[s]].append(math.log10(v))
        ct_med = {ct: statistics.median(vs) for ct, vs in by_ct.items() if len(vs) >= 5}
        for s, v in dvals.items():
            ct = ctype.get(s)
            if v > 0 and ct in ct_med:
                resid_map[dname][s] = math.log10(v) - ct_med[ct]

    all_prof = set(cna_map.keys()) | set(mrna_map.keys())
    s_tp53_mut = {s for s in all_prof if any(g == "TP53" for g, _, _ in mut_map.get(s, []))}
    s_tp53_wt = all_prof - s_tp53_mut

    s_lin_hi = {s for s in solid_s if max(mrna_map.get(s, {}).get("LIN28A", -9), mrna_map.get(s, {}).get("LIN28B", -9)) >= 1.5}
    s_lin_lo = {s for s in solid_s if s in mrna_map and max(mrna_map[s].get("LIN28A", 0), mrna_map[s].get("LIN28B", 0)) < 0.0}

    ago134_list = sorted(
        (mrna_map[s]["AGO1"] + mrna_map[s]["AGO3"] + mrna_map[s]["AGO4"], s)
        for s in solid_s
        if all(g in mrna_map.get(s, {}) for g in ("AGO1", "AGO3", "AGO4"))
    )
    qn = len(ago134_list) // 4
    s_1p34_q1 = {s for _, s in ago134_list[:qn]}
    s_1p34_q4 = {s for _, s in ago134_list[-qn:]}

    s_ago2_amp = {s for s in all_prof if cna_map.get(s, {}).get("AGO2") == 2}
    s_ago2_dip = {s for s in all_prof if s in mrna_map and cna_map.get(s, {}).get("AGO2", 0) == 0}

    s_c10_mut, s_c10_wt = set(), set()
    for s in all_prof:
        drv = False
        for g, pc, mt in mut_map.get(s, []):
            if g not in core10:
                continue
            if "Nonsense" in mt or "Frame_Shift" in mt or "Splice" in mt:
                drv = True
            else:
                sr = sat.get((g, pc))
                if sr and sr.get("alphamissenseScore") and float(sr["alphamissenseScore"]) >= 0.564:
                    drv = True
        (s_c10_mut if drv else s_c10_wt).add(s)

    benchmarks_spec = [
        ("PGX_CTRL_TP53_Mut_vs_WT", "TP53 Mutant vs Wild-Type (Control)", "Nutlin-3a-", s_tp53_mut, s_tp53_wt),
        ("PGX_LIN28_SB505124", "LIN28A/B Reactivated (Z>=1.5) vs Silent", "SB505124", s_lin_hi, s_lin_lo),
        ("PGX_LIN28_SB52334", "LIN28A/B Reactivated (Z>=1.5) vs Silent", "SB52334", s_lin_hi, s_lin_lo),
        ("PGX_LIN28_Vorinostat", "LIN28A/B Reactivated (Z>=1.5) vs Silent", "Vorinostat", s_lin_hi, s_lin_lo),
        ("PGX_LIN28_AZD8055", "LIN28A/B Reactivated (Z>=1.5) vs Silent", "AZD8055", s_lin_hi, s_lin_lo),
        ("PGX_LIN28_IBET762", "LIN28A/B Reactivated (Z>=1.5) vs Silent", "I-BET-762", s_lin_hi, s_lin_lo),
        ("PGX_LIN28_Cisplatin", "LIN28A/B Reactivated (Z>=1.5) vs Silent", "Cisplatin", s_lin_hi, s_lin_lo),
        ("PGX_1P34_Trametinib", "1p34.3 AGO1/3/4 Depleted (Q1) vs High (Q4)", "Trametinib", s_1p34_q1, s_1p34_q4),
        ("PGX_1P34_Refametinib2", "1p34.3 AGO1/3/4 Depleted (Q1) vs High (Q4)", "Refametinib-2", s_1p34_q1, s_1p34_q4),
        ("PGX_1P34_Selumetinib2", "1p34.3 AGO1/3/4 Depleted (Q1) vs High (Q4)", "Selumetinib-2", s_1p34_q1, s_1p34_q4),
        ("PGX_1P34_Refametinib1", "1p34.3 AGO1/3/4 Depleted (Q1) vs High (Q4)", "Refametinib-1", s_1p34_q1, s_1p34_q4),
        ("PGX_1P34_PD0325901", "1p34.3 AGO1/3/4 Depleted (Q1) vs High (Q4)", "PD0325901", s_1p34_q1, s_1p34_q4),
        ("PGX_1P34_Afatinib2", "1p34.3 AGO1/3/4 Depleted (Q1) vs High (Q4)", "Afatinib-2", s_1p34_q1, s_1p34_q4),
        ("PGX_CORE10_Bleomycin", "Core-10 Pathogenic/LoF Mutant vs WT", "Bleomycin", s_c10_mut, s_c10_wt),
        ("PGX_CORE10_BI2536", "Core-10 Pathogenic/LoF Mutant vs WT", "BI-2536", s_c10_mut, s_c10_wt),
        ("PGX_CORE10_GSK650394", "Core-10 Pathogenic/LoF Mutant vs WT", "GSK650394", s_c10_mut, s_c10_wt),
        ("PGX_CORE10_Doxorubicin", "Core-10 Pathogenic/LoF Mutant vs WT", "Doxorubicin", s_c10_mut, s_c10_wt),
        ("PGX_AGO2AMP_Elesclomol", "8q24.3 AGO2 Focal +2 Amp vs Diploid", "Elesclomol", s_ago2_amp, s_ago2_dip),
    ]

    pgx_rows = []
    for bid, stratum_lbl, dname, ga, gb in benchmarks_spec:
        va = [ic50_map[dname][s] for s in ga if s in ic50_map[dname]]
        vb = [ic50_map[dname][s] for s in gb if s in ic50_map[dname]]
        rrb, _, pv = mann_whitney_z_and_p(va, vb)
        ma, mb = statistics.median(va), statistics.median(vb)
        aa = [auc_map[dname][s] for s in ga if s in auc_map[dname]]
        ab = [auc_map[dname][s] for s in gb if s in auc_map[dname]]
        dauc = (statistics.median(aa) - statistics.median(ab)) if aa and ab else 0.0

        ra = [resid_map[dname][s] for s in ga if s in resid_map[dname]]
        rb = [resid_map[dname][s] for s in gb if s in resid_map[dname]]
        _, _, pv_adj = mann_whitney_z_and_p(ra, rb)
        d_resid = (statistics.median(ra) - statistics.median(rb)) if ra and rb else 0.0

        tgt, pw = DRUG_MECHANISMS.get(dname, ("Targeted small molecule", "Signalling"))
        pgx_rows.append({
            "benchmark_id": bid,
            "biomarker_stratum": stratum_lbl,
            "compound": dname,
            "molecular_target": tgt,
            "pathway": pw,
            "n_altered": len(va),
            "median_ic50_uM_altered": round(ma, 3),
            "n_control": len(vb),
            "median_ic50_uM_control": round(mb, 3),
            "fold_ic50_ratio": round(ma / mb, 3) if mb else 1.0,
            "delta_auc": round(dauc, 3),
            "rank_biserial_r": rrb,
            "p_value_two_sided": f"{pv:.3e}",
            "lineage_adj_delta_log10_ic50": round(d_resid, 3),
            "lineage_adj_p_value": f"{pv_adj:.3e}",
        })

    write_csv(DATA_DIR / "validation_gdsc_ccle_pharmacogenomic_benchmarks.csv", list(pgx_rows[0].keys()), pgx_rows)
    print(f"Built pediatric ({len(ped_summary_rows)} cohorts, {len(ped_var_rows)} unique variants) & pharmacogenomic ({len(pgx_rows)} benchmarks) CSVs.")


if __name__ == "__main__":
    build_layers()
