#!/usr/bin/env python3
"""Standalone offline cohort deconfounder, 5p:3p small-RNA cleavage scorer, and hypergeometric ORA CLI."""

import argparse
import bisect
import csv
import json
import math
import pathlib
import re
import sys
from collections import defaultdict

REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
DOCS_DIR = REPO_ROOT / "docs"

CORE10 = {"DROSHA", "DGCR8", "XPO5", "DICER1", "TARBP2", "PRKRA", "AGO1", "AGO2", "AGO3", "AGO4"}
EXT12 = CORE10 | {"LIN28A", "LIN28B"}
PANEL14 = EXT12 | {"SMAD2", "SMAD4"}
AGO_CLUSTER = {"AGO1", "AGO3", "AGO4"}
SMAD_CLUSTER = {"SMAD2", "SMAD4"}
LET7_STEMS = {"hsa-let-7a", "hsa-let-7b", "hsa-let-7c", "hsa-let-7d", "hsa-let-7e", "hsa-let-7f", "hsa-let-7g", "hsa-let-7i"}
MIR200_SET = {"hsa-mir-200a-3p", "hsa-mir-200b-3p", "hsa-mir-200c-3p", "hsa-mir-141-3p", "hsa-mir-429"}
MIR34_SET = {"hsa-mir-34a-5p", "hsa-mir-34b-5p", "hsa-mir-34c-5p"}
MIR_ARM_RE = re.compile(r"^(hsa-(?:mir|let-7)[a-z0-9-]+)-(5p|3p)$", re.I)

EXTRA_CURATED_SETS = [
    ("miRBioGenAtlas_5p_miR34_p53_Targets", "Canonical p53-activated 5p miR-34 family cell-cycle & survival target mRNAs",
     ["BCL2", "CCND1", "CCNE2", "CDK4", "CDK6", "MET", "MYC", "NOTCH1", "SIRT1", "SNAI1", "E2F3"]),
    ("miRBioGenAtlas_5p_miR15_16_Apoptosis_Targets", "Canonical 5p miR-15a/16-1 anti-apoptotic & G1/S target mRNAs",
     ["BCL2", "CCND1", "CCND3", "CCNE1", "CDK6", "MCL1", "WNT3A", "BMI1", "YAP1"]),
    ("miRBioGenAtlas_miR17_92_OncomiR_Targets", "MYC-driven miR-17~92 cluster tumour-suppressor target mRNAs",
     ["PTEN", "BIM", "BCL2L11", "CDKN1A", "E2F1", "RB1", "TGFBR2", "THBS1"]),
    ("miRBioGenAtlas_miR21_Suppressor_Targets", "Canonical hsa-miR-21-5p tumour-suppressor target mRNAs",
     ["PDCD4", "PTEN", "SPRY2", "RECK", "TPM1", "TIMP3", "BTG2", "MASPIN"]),
    ("miRBioGenAtlas_8q24_AGO2_HRD_Context_Genes", "Homologous recombination & DNA double-strand break repair factors",
     ["BRCA1", "BRCA2", "PALB2", "RAD51", "RAD51C", "RAD51D", "ATM", "ATR", "CHEK1", "CHEK2", "PARP1"]),
    ("miRBioGenAtlas_ZSWIM8_TDMD_Machinery_and_Triggers", "ZSWIM8 Cullin-RING E3 ubiquitin ligase & endogenous TDMD trigger RNAs",
     ["ZSWIM8", "CUL3", "ELOB", "ELOC", "OIP5-AS1", "SERPINE1", "NREP", "BCL2L11", "SDC2", "SSR1"]),
]

TDMD_SUBSTRATE_RULES = [
    ("miR-7-5p (CYRANO/ZSWIM8)", "hsa-mir-7-5p", ["hsa-mir-7-1-3p", "hsa-mir-7-2-3p", "hsa-mir-7-3p"], -3.10),
    ("miR-29b-3p (NREP/ZSWIM8)", "hsa-mir-29b-3p", ["hsa-mir-29b-1-5p", "hsa-mir-29b-2-5p", "hsa-mir-29b-5p"], 3.50),
    ("miR-30c-5p (SERPINE1/ZSWIM8)", "hsa-mir-30c-5p", ["hsa-mir-30c-1-3p", "hsa-mir-30c-2-3p", "hsa-mir-30c-3p"], 3.20),
    ("miR-221-3p (BCL2L11/ZSWIM8)", "hsa-mir-221-3p", ["hsa-mir-221-5p"], 5.30),
    ("miR-222-3p (BCL2L11/ZSWIM8)", "hsa-mir-222-3p", ["hsa-mir-222-5p"], 2.60),
]


def _read_delimited(path: pathlib.Path):
    txt = path.read_text(encoding="utf-8").strip()
    if not txt:
        return []
    first = txt.splitlines()[0]
    delim = "\t" if "\t" in first else ","
    return list(csv.DictReader(txt.splitlines(), delimiter=delim))


def deconfound_cohort_rows(rows: list) -> dict:
    """Apply synteny-aware, arm-deconfounded (GISTIC2 ±2), hypermutator-stratified burden rules."""
    samples = defaultdict(lambda: {"genes": {}, "hyper": False})
    shallow_cna_calls = 0
    hypermut_mut_calls = 0

    for r in rows:
        sid = (r.get("sampleId") or r.get("Sample_ID") or r.get("sample") or "").strip()
        gene = (r.get("geneSymbol") or r.get("Gene") or r.get("Hugo_Symbol") or "").strip().upper()
        if not sid or not gene:
            continue
        cna_raw = r.get("gistic2") if r.get("gistic2") not in (None, "") else (r.get("CNA") or r.get("gistic2DiscreteCNA") or "0")
        mut_raw = r.get("nonsynMut") if r.get("nonsynMut") not in (None, "") else (r.get("Mutation") or r.get("nonsynMutationCount") or "0")
        tmb_raw = r.get("tmb") if r.get("tmb") not in (None, "") else (r.get("TMB") or r.get("isHypermutated") or "0")

        cna = int(float(cna_raw))
        mut = 1 if (str(mut_raw).strip() not in ("0", "", "WT", "wt", "None") and not str(mut_raw).lstrip("-").isdigit()) else int(float(mut_raw or 0))
        tmb_val = float(tmb_raw or 0.0)
        is_hyp = str(r.get("isHypermutated", "")).strip() == "1" or tmb_val >= 10.0

        if abs(cna) == 1 and gene in PANEL14:
            shallow_cna_calls += 1
        if mut > 0 and is_hyp and gene in PANEL14:
            hypermut_mut_calls += 1

        if is_hyp:
            samples[sid]["hyper"] = True
        prev_cna, prev_mut = samples[sid]["genes"].get(gene, (0, 0))
        samples[sid]["genes"][gene] = (cna if abs(cna) >= abs(prev_cna) else prev_cna, max(prev_mut, mut))

    n_tot = len(samples)
    if n_tot == 0:
        return {"n_samples": 0, "patients": []}

    c10_broad = c10_strict = c10_nhm = e12_strict = p14_strict = 0
    syntenic_saved = 0
    patient_out = []

    for sid in sorted(samples.keys()):
        gmap = samples[sid]["genes"]
        hyp = samples[sid]["hyper"]
        b_c10 = any((gmap.get(g, (0, 0))[1] > 0 or gmap.get(g, (0, 0))[0] != 0) for g in CORE10)
        s_c10 = any((gmap.get(g, (0, 0))[1] > 0 or abs(gmap.get(g, (0, 0))[0]) == 2) for g in CORE10)
        s_e12 = any((gmap.get(g, (0, 0))[1] > 0 or abs(gmap.get(g, (0, 0))[0]) == 2) for g in EXT12)
        s_p14 = any((gmap.get(g, (0, 0))[1] > 0 or abs(gmap.get(g, (0, 0))[0]) == 2) for g in PANEL14)
        s_nhm = (not hyp) and s_c10

        ago_hits = sum(1 for g in AGO_CLUSTER if abs(gmap.get(g, (0, 0))[0]) == 2 or gmap.get(g, (0, 0))[1] > 0)
        smad_hits = sum(1 for g in SMAD_CLUSTER if abs(gmap.get(g, (0, 0))[0]) == 2 or gmap.get(g, (0, 0))[1] > 0)
        if ago_hits > 1:
            syntenic_saved += (ago_hits - 1)
        if smad_hits > 1:
            syntenic_saved += (smad_hits - 1)

        c10_broad += int(b_c10)
        c10_strict += int(s_c10)
        c10_nhm += int(s_nhm)
        e12_strict += int(s_e12)
        p14_strict += int(s_p14)
        patient_out.append({
            "sampleId": sid,
            "isHypermutated": int(hyp),
            "core10_broad": int(b_c10),
            "core10_strict": int(s_c10),
            "extended12_strict": int(s_e12),
            "panel14_strict": int(s_p14),
            "core10_strict_nonhypermut": int(s_nhm),
        })

    n_nhm_denom = sum(1 for s in samples.values() if not s["hyper"])
    return {
        "n_samples": n_tot,
        "n_hypermutated": n_tot - n_nhm_denom,
        "core10_broad_pct": round(100.0 * c10_broad / n_tot, 2),
        "core10_strict_pct": round(100.0 * c10_strict / n_tot, 2),
        "core10_nonhypermut_strict_pct": round(100.0 * c10_nhm / max(1, n_nhm_denom), 2),
        "extended12_strict_pct": round(100.0 * e12_strict / n_tot, 2),
        "panel14_strict_pct": round(100.0 * p14_strict / n_tot, 2),
        "shallow_arm_cna_calls_filtered": shallow_cna_calls,
        "syntenic_duplicate_calls_collapsed": syntenic_saved,
        "hypermutator_mut_calls_flagged": hypermut_mut_calls,
        "patients": patient_out,
    }


def score_mirna_matrix_text(text: str) -> list:
    """Score a mature miRNA expression matrix (miRNA_ID × 1..N samples) against the 9,578-tumour TCGA reference."""
    lines = [ln.strip() for ln in text.strip().splitlines() if ln.strip() and not ln.strip().startswith("#")]
    if len(lines) < 2:
        return []
    delim = "\t" if "\t" in lines[0] else ","
    rdr = list(csv.reader(lines, delimiter=delim))
    hdr = [h.strip() for h in rdr[0]]
    sample_names = hdr[1:]
    if not sample_names:
        return []

    raw_by_sample = [{} for _ in sample_names]
    for row in rdr[1:]:
        if len(row) < 2:
            continue
        mir_id = row[0].strip().lower().replace("mir-", "mir-")
        for si in range(min(len(sample_names), len(row) - 1)):
            try:
                v = float(row[si + 1])
                if v >= 0:
                    raw_by_sample[si][mir_id] = raw_by_sample[si].get(mir_id, 0.0) + v
            except ValueError:
                continue

    ref_d53 = []
    ref_csv = DATA_DIR / "tcga_pancan_miRNA_biogenesis_mirnaseq_functional_readouts.csv"
    if ref_csv.exists():
        with open(ref_csv, "r", encoding="utf-8") as f:
            ref_d53 = sorted(float(r["mirna_duplex_5p_3p_log2_ratio"]) for r in csv.DictReader(f) if r.get("mirna_duplex_5p_3p_log2_ratio", "") != "")

    results = []
    for si, sname in enumerate(sample_names):
        prof = raw_by_sample[si]
        tot_reads = sum(prof.values())
        # Auto-normalize raw read counts to RPM if total > 1,200,000 and max > 20,000
        scale = (1e6 / tot_reads) if (tot_reads > 1.2e6 and max(prof.values(), default=0) > 2e4) else 1.0
        rpm = {k: v * scale for k, v in prof.items()}

        stems = defaultdict(dict)
        tot_5p = 0.0
        tot_3p = 0.0
        for mid, val in rpm.items():
            m = MIR_ARM_RE.match(mid)
            if m:
                stem = re.sub(r"-[1-9]$", "", m.group(1).lower())
                arm = m.group(2).lower()
                stems[stem][arm] = stems[stem].get(arm, 0.0) + val
                if arm == "5p":
                    tot_5p += val
                else:
                    tot_3p += val

        duplex_ratios = []
        for stem, arms in stems.items():
            v5 = arms.get("5p", 0.0)
            v3 = arms.get("3p", 0.0)
            if (v5 + v3) >= 1.0:
                duplex_ratios.append(math.log2((v5 + 1.0) / (v3 + 1.0)))

        d53 = sum(duplex_ratios) / len(duplex_ratios) if duplex_ratios else 0.0
        arm5_frac = tot_5p / (tot_5p + tot_3p) if (tot_5p + tot_3p) > 0 else 0.5
        let7_vals = [math.log2(rpm.get(st + "-5p", 0.0) + 1.0) for st in sorted(LET7_STEMS) if (st + "-5p") in rpm]
        m200_vals = [math.log2(rpm[m] + 1.0) for m in sorted(MIR200_SET) if m in rpm]
        m34_vals = [math.log2(rpm[m] + 1.0) for m in sorted(MIR34_SET) if m in rpm]
        slicer = None
        if "hsa-mir-451a" in rpm and "hsa-mir-144-5p" in rpm:
            slicer = math.log2(rpm["hsa-mir-451a"] + 1.0) - math.log2(rpm["hsa-mir-144-5p"] + 1.0)

        pct = round(100.0 * bisect.bisect_right(ref_d53, d53) / len(ref_d53), 2) if ref_d53 else None
        let7_mean = sum(let7_vals) / len(let7_vals) if let7_vals else None

        tdmd_flags = []
        tdmd_ratios = {}
        for label, g_id, p_ids, thresh in TDMD_SUBSTRATE_RULES:
            if g_id in rpm:
                p_present = [rpm[p] for p in p_ids if p in rpm]
                if p_present and (rpm[g_id] + sum(p_present)) >= 1.0:
                    hr = math.log2((rpm[g_id] + 1.0) / (sum(p_present) + 1.0))
                    tdmd_ratios[g_id] = round(hr, 3)
                    if hr <= thresh:
                        tdmd_flags.append(f"{label} [{hr:+.2f}]")

        if d53 <= 0.05:
            call = "DICER1_RNaseIIIb_5p_Cleavage_Defect"
        elif d53 <= 0.22:
            call = "Borderline_5p_Depletion"
        elif let7_mean is not None and let7_mean < 8.5 and d53 > 0.25:
            call = "Selective_Let7_Suppression_LIN28_Like"
        elif tdmd_flags and d53 > 0.22:
            call = "Post_Dicing_ZSWIM8_TDMD_Guide_Depletion"
        else:
            call = "Intact_Canonical_5p_3p_Dicing"

        results.append({
            "sampleId": sname,
            "n_duplexes_scored": len(duplex_ratios),
            "duplex_5p_3p_log2": round(d53, 4),
            "tcga_9578_percentile": pct,
            "arm_5p_linear_fraction": round(arm5_frac, 4),
            "let7_mean_log2_rpm": round(let7_mean, 3) if let7_mean is not None else None,
            "mir200_mean_log2_rpm": round(sum(m200_vals) / len(m200_vals), 3) if m200_vals else None,
            "mir34_mean_log2_rpm": round(sum(m34_vals) / len(m34_vals), 3) if m34_vals else None,
            "ago2_slicer_mir451a_minus_144": round(slicer, 3) if slicer is not None else None,
            "tdmd_hairpin_ratios_log2": tdmd_ratios,
            "tdmd_depleted_substrates": "; ".join(tdmd_flags) if tdmd_flags else "None",
            "enzymatic_interpretation": call,
        })
    return results


def _log_choose(n: int, k: int) -> float:
    if k < 0 or k > n:
        return float("-inf")
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def hypergeom_sf(k: int, M: int, K: int, n: int) -> float:
    """Exact upper-tail hypergeometric p-value P(X >= k) using log-gamma."""
    if k <= 0:
        return 1.0
    denom = _log_choose(M, n)
    hi = min(K, n)
    if k > hi:
        return 0.0
    terms = [_log_choose(K, i) + _log_choose(M - K, n - i) - denom for i in range(k, hi + 1)]
    mx = max(terms)
    return min(1.0, math.exp(mx) * sum(math.exp(t - mx) for t in terms))


def load_curated_gene_sets() -> list:
    sets = []
    gmt_path = DOCS_DIR / "api" / "v2" / "miRBioGenAtlas_gene_sets.gmt"
    if gmt_path.exists():
        for ln in gmt_path.read_text(encoding="utf-8").splitlines():
            parts = ln.strip().split("\t")
            if len(parts) >= 3:
                sets.append((parts[0], parts[1], [g.upper() for g in parts[2:] if g.strip()]))
    for sid, desc, gs in EXTRA_CURATED_SETS:
        sets.append((sid, desc, [g.upper() for g in gs]))
    return sets


def run_standalone_ora(query_genes: list, background_size: int = 20196) -> list:
    qset = {re.sub(r"[^A-Z0-9-]", "", g.upper()) for g in query_genes if g.strip()}
    qset.discard("")
    n = len(qset)
    if n == 0:
        return []
    gene_sets = load_curated_gene_sets()
    hl_lookup = {}
    hl_csv = DATA_DIR / "biogenesis_and_target_mrna_halflife_catalog.csv"
    if hl_csv.exists():
        with open(hl_csv, "r", encoding="utf-8") as f:
            for r in csv.DictReader(f):
                if r.get("halflife_hours", "") != "":
                    hl_lookup[r["geneSymbol"].upper()] = float(r["halflife_hours"])

    raw_hits = []
    for sid, desc, members in gene_sets:
        mset = set(members)
        ov = sorted(qset & mset)
        k = len(ov)
        K = len(mset)
        p = hypergeom_sf(k, background_size, K, n) if k > 0 else 1.0
        a = k
        b = max(0, K - k)
        c = max(0, n - k)
        d = max(1, background_size - K - n + k)
        odds = (a * d) / max(0.5, b * c) if a > 0 else 0.0
        ov_hls = sorted(hl_lookup[g] for g in ov if g in hl_lookup)
        med_hl = round(ov_hls[len(ov_hls) // 2], 2) if ov_hls else None
        raw_hits.append({
            "gene_set": sid,
            "description": desc,
            "overlap_k": k,
            "set_size_K": K,
            "odds_ratio": round(odds, 2),
            "p_value": p,
            "median_target_halflife_h": med_hl,
            "overlap_genes": ov,
        })
    raw_hits.sort(key=lambda x: (x["p_value"], -x["odds_ratio"]))
    m_tot = len(raw_hits)
    running_min = 1.0
    for idx in range(m_tot - 1, -1, -1):
        rank = idx + 1
        running_min = min(running_min, raw_hits[idx]["p_value"] * m_tot / rank)
        raw_hits[idx]["fdr_bh"] = running_min
    return raw_hits


def main():
    ap = argparse.ArgumentParser(description="miRBioGenAtlas standalone offline cohort, small-RNA & ORA profiler")
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_dec = sub.add_parser("deconfound", help="Deconfound a user CNA + mutation cohort TSV/CSV")
    p_dec.add_argument("--input", required=True, type=pathlib.Path)

    p_mir = sub.add_parser("mirna", help="Score mature miRNA-seq RPM/counts TSV/CSV for 5p:3p cleavage & TCGA percentiles")
    p_mir.add_argument("--input", required=True, type=pathlib.Path)

    p_ora = sub.add_parser("enrich", help="Run standalone exact hypergeometric miRNA-regulon enrichment")
    p_ora.add_argument("--genes", required=True, help="Comma- or whitespace-separated human gene symbols")

    args = ap.parse_args()
    if args.cmd == "deconfound":
        out = deconfound_cohort_rows(_read_delimited(args.input))
        print(json.dumps(out, indent=2))
    elif args.cmd == "mirna":
        out = score_mirna_matrix_text(args.input.read_text(encoding="utf-8"))
        print(json.dumps(out, indent=2))
    elif args.cmd == "enrich":
        genes = [g for g in re.split(r"[\s,;]+", args.genes.strip()) if g]
        out = run_standalone_ora(genes)[:10]
        print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
