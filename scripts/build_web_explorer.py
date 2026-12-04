#!/usr/bin/env python3
"""Compile CSV/CSV.GZ tables, 3D atomic coordinates, and KaTeX LaTeX equations into a clean minimal docs/index.html."""

import csv
import gzip
import json
import math
import pathlib
import sys
from collections import Counter, defaultdict

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from explainer_content import (
    DATASET_DESCRIPTIONS,
    FORMULA_CARDS,
    SECTION_GUIDES,
    SOURCE_CONSORTIA,
    TERM_GLOSSARY,
)
from plot_precompute import build_interactive_plot_bundle

REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
DOCS_DIR = REPO_ROOT / "docs"
SAT_DIR = DOCS_DIR / "sat"
STRUCT3D_DIR = DOCS_DIR / "struct3d"


def read_csv_rows(path: pathlib.Path):
    if not path.exists():
        return []
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def _sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _norm(a):
    length = math.sqrt(_dot(a, a)) or 1.0
    return (a[0] / length, a[1] / length, a[2] / length)


def _rotamer_sq_dist(sc_a, sc_b):
    map_b = {x[0]: x[1:] for x in sc_b}
    tot = 0.0
    n = 0
    for name, u, v, w in sc_a:
        if name in map_b:
            ub, vb, wb = map_b[name]
            tot += (u - ub) ** 2 + (v - vb) ** 2 + (w - wb) ** 2
            n += 1
    return tot / max(1, n)


def build_struct3d_chunks_and_rotamers():
    snap_gz = DATA_DIR / "raw_snapshot" / "external" / "afdb_v6_15genes_heavy_atoms.json.gz"
    if not snap_gz.exists():
        return {}

    STRUCT3D_DIR.mkdir(parents=True, exist_ok=True)
    with gzip.open(snap_gz, "rt", encoding="utf-8") as f:
        snap = json.load(f)

    candidates_by_aa = defaultdict(list)
    total_kb = 0.0

    for gene, gd in sorted(snap.get("genes", {}).items()):
        out_obj = {"u": gd["uniprot"], "s": gd["sequence"], "a": gd["atoms"]}
        js_str = (
            "window.STRUCT3D_CACHE=window.STRUCT3D_CACHE||{};window.STRUCT3D_CACHE["
            + json.dumps(gene)
            + "]="
            + json.dumps(out_obj, separators=(",", ":"))
            + ";\n"
        )
        out_f = STRUCT3D_DIR / f"{gene}.js"
        out_f.write_text(js_str, encoding="utf-8")
        total_kb += out_f.stat().st_size / 1024.0

        seq = gd["sequence"]
        res_atoms = defaultdict(dict)
        for seq_id, aname, x, y, z, plddt in gd["atoms"]:
            res_atoms[seq_id][aname] = (x, y, z, plddt)

        for pos, amap in res_atoms.items():
            aa = seq[pos - 1]
            if aa == "G" or not all(k in amap for k in ("N", "CA", "C", "CB")):
                continue
            if amap["CA"][3] < 88.0:
                continue
            r_n, r_ca, r_c = amap["N"][:3], amap["CA"][:3], amap["C"][:3]
            u = _norm(_sub(r_n, r_ca))
            w = _norm(_cross(u, _sub(r_c, r_ca)))
            v = _cross(w, u)
            sc = []
            for aname in sorted(amap.keys()):
                if aname in ("N", "CA", "C", "O", "OXT"):
                    continue
                d = _sub(amap[aname][:3], r_ca)
                sc.append([aname, round(_dot(d, u), 3), round(_dot(d, v), 3), round(_dot(d, w), 3)])
            candidates_by_aa[aa].append(sc)

    rotamers = {"G": [[]]}
    for aa, pool in sorted(candidates_by_aa.items()):
        k_keep = 1 if aa == "A" else min(8, len(pool))
        chosen = [pool[0]]
        while len(chosen) < k_keep:
            best_cand = max(pool, key=lambda c: min(_rotamer_sq_dist(c, prev) for prev in chosen))
            chosen.append(best_cand)
        rotamers[aa] = chosen

    print(f"   Exported 15 lazy-loaded 3D structure chunks in docs/struct3d/*.js ({total_kb:.1f} KB total)")
    return rotamers


def build_saturation_js_chunks(clinvar_rows):
    sat_gz = DATA_DIR / "miRNA_biogenesis_saturation_mutagenesis_213940_atlas.csv.gz"
    res_gz = DATA_DIR / "miRNA_biogenesis_residue_biophysical_11260_profile.csv.gz"
    if not (sat_gz.exists() and res_gz.exists()):
        return {}

    SAT_DIR.mkdir(parents=True, exist_ok=True)
    cv_pos_path = Counter()
    cv_var_sig = {}
    for r in clinvar_rows:
        g = r["geneSymbol"]
        pos = int(r["codonPos"]) if str(r.get("codonPos", "")).isdigit() else 0
        if r.get("significanceCategory") == "Pathogenic_or_Likely_Pathogenic" and pos > 0:
            cv_pos_path[(g, pos)] += 1
        cv_var_sig[(g, r["proteinChange"])] = r["clinicalSignificance"]

    tracks = defaultdict(list)
    with gzip.open(res_gz, "rt", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            g = r["geneSymbol"]
            pos = int(r["codonPos"])
            is_pkt = int(any(r.get(k, "") != "" and float(r[k]) <= 6.0 for k in ("distSubstrateA", "distMetalA", "distPartnerA")))
            tracks[g].append([
                pos,
                r["wtAA"],
                round(float(r["afdbPlddt"]), 1) if r["afdbPlddt"] != "" else None,
                is_pkt,
                round(float(r["mean_alphamissense"]), 3) if r["mean_alphamissense"] != "" else None,
                round(float(r["mean_esm2_3b_llr"]), 2) if r["mean_esm2_3b_llr"] != "" else None,
                round(float(r["mean_esm_if1_3d_llr"]), 2) if r["mean_esm_if1_3d_llr"] != "" else None,
                int(r["observedTcgaCodonMutCount"]),
                cv_pos_path.get((g, pos), 0),
                r["pdbComplexId"] or "",
            ])

    per_gene_codons = defaultdict(lambda: defaultdict(list))
    per_gene_meta = {}
    with gzip.open(sat_gz, "rt", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            g = r["geneSymbol"]
            pos = int(r["codonPos"])
            if (g, pos) not in per_gene_meta:
                per_gene_meta[(g, pos)] = [
                    r["wtAA"],
                    r["pdbComplexId"] or "",
                    round(float(r["distSubstrateA"]), 2) if r["distSubstrateA"] != "" else None,
                    round(float(r["distMetalA"]), 2) if r["distMetalA"] != "" else None,
                    round(float(r["distPartnerA"]), 2) if r["distPartnerA"] != "" else None,
                    round(float(r["afdbPlddt"]), 1) if r["afdbPlddt"] != "" else None,
                ]
            vname = r["variant"]
            per_gene_codons[g][pos].append([
                r["mutAA"],
                round(float(r["alphamissenseScore"]), 3) if r["alphamissenseScore"] != "" else None,
                round(float(r["esm2_3b_llr"]), 2) if r["esm2_3b_llr"] != "" else None,
                round(float(r["esm1v_650m_llr"]), 2) if r["esm1v_650m_llr"] != "" else None,
                round(float(r["esm_if1_3d_llr"]), 2) if r["esm_if1_3d_llr"] != "" else None,
                int(r["observedTcgaSomaticCount"]),
                cv_var_sig.get((g, vname), ""),
            ])

    total_kb = 0.0
    for g, cmap in sorted(per_gene_codons.items()):
        out_obj = {str(pos): {"m": per_gene_meta[(g, pos)], "s": cmap[pos]} for pos in sorted(cmap.keys())}
        js_payload = "window.SAT_CACHE=window.SAT_CACHE||{};window.SAT_CACHE[" + json.dumps(g) + "]=" + json.dumps(out_obj, separators=(",", ":")) + ";\n"
        out_f = SAT_DIR / f"{g}.js"
        out_f.write_text(js_payload, encoding="utf-8")
        total_kb += out_f.stat().st_size / 1024.0
    print(f"   Exported 15 lazy-loaded saturation mutagenesis chunks in docs/sat/*.js ({total_kb:.1f} KB total across 213,940 variants)")
    return dict(tracks)


def build_web_explorer():
    DOCS_DIR.mkdir(parents=True, exist_ok=True)

    panel = read_csv_rows(DATA_DIR / "miRNA_biogenesis_gene_panel_metadata.csv")
    long_df = read_csv_rows(DATA_DIR / "tcga_pancan_miRNA_biogenesis_alteration_freqs_long_FINAL.csv")
    muts = read_csv_rows(DATA_DIR / "tcga_pancan_miRNA_biogenesis_somatic_mutations_annotated.csv")
    mir_bench = read_csv_rows(DATA_DIR / "validation_mirnaseq_enzymatic_benchmarks.csv")
    mir_rows = read_csv_rows(DATA_DIR / "tcga_pancan_miRNA_biogenesis_mirnaseq_functional_readouts.csv")
    cptac = read_csv_rows(DATA_DIR / "cptac_pancan_miRNA_biogenesis_proteogenomic_validation.csv")
    depmap = read_csv_rows(DATA_DIR / "depmap_crispr_miRNA_biogenesis_essentiality.csv")
    collat = read_csv_rows(DATA_DIR / "validation_depmap_collateral_vulnerability.csv")
    top_axes = read_csv_rows(DATA_DIR / "tcga_pancan_mirna_mrna_top250_repressive_axes.csv")[:60]
    gtex_rows = read_csv_rows(DATA_DIR / "gtex_v10_normal_54tissues_miRNA_biogenesis_tpm.csv")
    clinvar_rows = read_csv_rows(DATA_DIR / "clinvar_clinical_variants_15genes_annotated.csv")
    clinvar_roc = read_csv_rows(DATA_DIR / "validation_clinvar_roc_auc_benchmarks.csv")
    msk_rep = read_csv_rows(DATA_DIR / "msk_impact_10945_clinical_cohort_replication.csv")
    msk_dicer = read_csv_rows(DATA_DIR / "msk_impact_dicer1_cancer_type_enrichment.csv")[:20]
    surv_bench = read_csv_rows(DATA_DIR / "validation_clinical_survival_benchmarks.csv")
    imm_bench = read_csv_rows(DATA_DIR / "validation_panimmune_and_hrd_benchmarks.csv")
    study_summary = read_csv_rows(DATA_DIR / "tcga_pancan_atlas_sample_set_summary.csv")
    excluded_cands = read_csv_rows(DATA_DIR / "miRNA_biogenesis_excluded_candidates_rationale.csv")
    top_tumours = read_csv_rows(DATA_DIR / "miRNA_biogenesis_top_tumours_excluding_TP53.csv")
    ped_cohorts = read_csv_rows(DATA_DIR / "pediatric_oncogenomic_6cohorts_summary.csv")
    ped_vars = read_csv_rows(DATA_DIR / "pediatric_microprocessor_and_dicer1_3d_variants.csv")
    pgx_bench = read_csv_rows(DATA_DIR / "validation_gdsc_ccle_pharmacogenomic_benchmarks.csv")
    hl_catalog = read_csv_rows(DATA_DIR / "biogenesis_and_target_mrna_halflife_catalog.csv")
    kinetic_bench = read_csv_rows(DATA_DIR / "mrna_halflife_kinetic_target_decay_benchmarks.csv")
    tdmd_bench = read_csv_rows(DATA_DIR / "zswim8_tdmd_pan_cancer_benchmarks.csv")

    derived_catalogue = []
    for fpath in sorted(DATA_DIR.iterdir(), key=lambda p: p.name):
        if not fpath.is_file() or not (fpath.name.endswith(".csv") or fpath.name.endswith(".csv.gz")):
            continue
        opener = gzip.open if fpath.name.endswith(".gz") else open
        with opener(fpath, "rt", encoding="utf-8") as fh:
            rdr = csv.reader(fh)
            hdr = next(rdr, [])
            n_rows = sum(1 for _ in rdr)
        sz_bytes = fpath.stat().st_size
        sz_str = f"{sz_bytes / (1024 * 1024):.2f} MB" if sz_bytes >= 512 * 1024 else f"{max(1.0, sz_bytes / 1024.0):.1f} KB"
        pk, desc = DATASET_DESCRIPTIONS.get(fpath.name, ("Key columns", "Derived table in data/."))
        derived_catalogue.append({
            "file": fpath.name,
            "rows": n_rows,
            "cols": len(hdr),
            "size": sz_str,
            "pk": pk,
            "desc": desc,
        })

    residue_tracks = build_saturation_js_chunks(clinvar_rows)
    rotamer_lib = build_struct3d_chunks_and_rotamers()

    cds_json_path = DATA_DIR / "canonical_cds_genomic_15genes.json"
    cds_genomic = json.loads(cds_json_path.read_text(encoding="utf-8")).get("genes", {}) if cds_json_path.exists() else {}

    id_lookup = {}
    clinvar_by_gene = defaultdict(list)
    for r in clinvar_rows:
        g = r["geneSymbol"]
        pc = r["proteinChange"]
        if r.get("rsid"):
            id_lookup[r["rsid"].lower()] = f"{g}:{pc}"
        if r.get("clinvarVariationId"):
            id_lookup[f"vcv{int(r['clinvarVariationId']):09d}"] = f"{g}:{pc}"
            id_lookup[f"cv:{r['clinvarVariationId']}"] = f"{g}:{pc}"
        if r.get("significanceCategory") == "Pathogenic_or_Likely_Pathogenic":
            clinvar_by_gene[g].append({
                "clinvarVariationId": r["clinvarVariationId"],
                "proteinChange": pc,
                "codonPos": int(r["codonPos"]) if str(r.get("codonPos", "")).isdigit() else None,
                "clinicalSignificance": r["clinicalSignificance"],
                "reviewStars": int(r["reviewStars"]) if str(r.get("reviewStars", "")).isdigit() else 0,
                "rsid": r.get("rsid", ""),
                "grch38Vcf": r.get("grch38Vcf", ""),
                "phenotypes": r.get("phenotypes", ""),
            })

    compact_long = [
        {
            "t": r["tumour_acronym"],
            "g": r["geneSymbol"],
            "N": int(r["N"]),
            "any": round(float(r["any_alter_freq"]), 4),
            "hc": round(float(r["high_conf_alter_freq"]), 4),
            "fcna": round(float(r["focal_cna_freq"]), 4),
            "acna": round(float(r["any_cna_freq"]), 4),
            "mut": round(float(r["mut_freq"]), 4),
            "nhm": round(float(r["nonhypermut_mut_freq"]), 4),
            "amp_n": int(r["amp_n"]),
            "dd_n": int(r["deep_del_n"]),
            "mut_n": int(r["mut_n"]),
        }
        for r in long_df
    ]

    var_agg = {}
    var_cancers = defaultdict(Counter)
    for m in muts:
        key = (m["geneSymbol"], m["proteinChange"] or m["mutationType"])
        var_cancers[key][m["tumour_acronym"]] += 1
        if key not in var_agg:
            var_agg[key] = {
                "g": m["geneSymbol"],
                "p": m["proteinChange"] or m["mutationType"],
                "pos": int(m["proteinPosStart"]) if str(m["proteinPosStart"]).isdigit() else 0,
                "mtype": m["mutationType"],
                "tier": m["functionalVariantTierV2"],
                "pdb": m["pdbComplexId"],
                "dna": float(m["distToSubstrateA"]) if m["distToSubstrateA"] != "" else None,
                "dmet": float(m["distToCatalyticMetalA"]) if m["distToCatalyticMetalA"] != "" else None,
                "plddt": float(m["afdbResiduePlddt"]) if m["afdbResiduePlddt"] != "" else None,
                "am": float(m["alphamissenseScore"]) if m["alphamissenseScore"] != "" else None,
                "amc": m["alphamissenseClass"],
                "esm": float(m["esm2_3b_llr"]) if m.get("esm2_3b_llr", "") not in ("", None) else None,
                "esm1v": float(m["esm1v_650m_llr"]) if m.get("esm1v_650m_llr", "") not in ("", None) else None,
                "if1": float(m["esm_if1_3d_dlogp"]) if m.get("esm_if1_3d_dlogp", "") not in ("", None) else None,
                "mech": m.get("biophysicalMechanismClass", "") or "",
                "cv": m.get("clinvarClinicalSignificance", "") or "",
                "n": 0,
            }
        var_agg[key]["n"] += 1

    compact_vars = []
    for key, rec in var_agg.items():
        rec["cohorts"] = ", ".join(f"{ac}({cnt})" for ac, cnt in var_cancers[key].most_common(4))
        compact_vars.append(rec)
    compact_vars.sort(key=lambda x: (-x["n"], x["g"], x["pos"]))

    dicer_pts = []
    for r in mir_rows:
        if r["mirna_duplex_5p_3p_log2_ratio"] != "" and r["dicer1FunctionalClass"] != "DICER1_WildType":
            dicer_pts.append({
                "s": r["sampleId"],
                "t": r["tumour_acronym"],
                "c": r["dicer1FunctionalClass"],
                "d53": round(float(r["mirna_duplex_5p_3p_log2_ratio"]), 4),
                "f5": round(float(r["mirna_5p_arm_fraction"]), 4) if r["mirna_5p_arm_fraction"] != "" else None,
                "l7z": round(float(r["let7_target_oncofetal_mrna_z"]), 4) if r.get("let7_target_oncofetal_mrna_z", "") not in ("", None) else None,
            })

    gtex_tissues = sorted({r["tissueSiteDetailId"] for r in gtex_rows})
    t_idx = {t: i for i, t in enumerate(gtex_tissues)}
    gtex_by_gene = {p["geneSymbol"]: [0.0] * len(gtex_tissues) for p in panel}
    for r in gtex_rows:
        if r["geneSymbol"] in gtex_by_gene:
            gtex_by_gene[r["geneSymbol"]][t_idx[r["tissueSiteDetailId"]]] = round(float(r["medianTPM"]), 2)

    bundle = {
        "meta": {
            "version": "2.0.2",
            "doi": "10.5281/zenodo.24455067",
            "tcga_n": 10195,
            "msk_n": 10945,
            "pediatric_n": 3511,
            "combined_tumours_n": 24651,
            "mirna_n": len(mir_rows),
            "dual_mrna_mirna_n": 9353,
            "sat_mut_n": 213940,
            "clinvar_n": 16569,
            "cptac_n": 1002,
            "depmap_n": 1208,
            "gdsc_drugs_n": 266,
            "gdsc_curves_n": 224202,
            "saluki_halflife_genes_n": 21324,
            "targetscan_v8_genes_n": 13036,
        },
        "panel": panel,
        "long": compact_long,
        "variants": compact_vars,
        "tracks": residue_tracks,
        "rotamers": rotamer_lib,
        "mir_bench": mir_bench,
        "dicer_pts": dicer_pts,
        "top_axes": top_axes,
        "hl_catalog": hl_catalog,
        "kinetic_bench": kinetic_bench,
        "tdmd_bench": tdmd_bench,
        "cptac": cptac,
        "depmap": depmap,
        "collateral": collat,
        "clinvar_roc": clinvar_roc,
        "msk_rep": msk_rep,
        "msk_dicer": msk_dicer,
        "ped_cohorts": ped_cohorts,
        "ped_vars": ped_vars,
        "pgx_bench": pgx_bench,
        "gtex_tissues": gtex_tissues,
        "gtex_tpm": gtex_by_gene,
        "surv_bench": surv_bench,
        "imm_bench": imm_bench,
        "study_summary": study_summary,
        "excluded_cands": excluded_cands,
        "top_tumours": top_tumours,
        "datasets": derived_catalogue,
        "consortia": SOURCE_CONSORTIA,
        "formulas": FORMULA_CARDS,
        "guides": SECTION_GUIDES,
        "glossary": TERM_GLOSSARY,
        "cds_genomic": cds_genomic,
        "id_lookup": id_lookup,
        "plots": build_interactive_plot_bundle(),
    }

    # Build static REST-style JSON API v2 under docs/api/v2/
    api_dir = DOCS_DIR / "api" / "v2"
    api_genes_dir = api_dir / "genes"
    api_genes_dir.mkdir(parents=True, exist_ok=True)

    # Build Enrichr / GSEA compatible .GMT gene-set library (Ma'ayan Lab standard format)
    gmt_lines = [
        "miRBioGenAtlas_Core10_Machinery\tDedicated canonical miRNA biogenesis & RISC enzymes (v2.0.2)\t"
        + "\t".join(["DROSHA", "DGCR8", "XPO5", "DICER1", "TARBP2", "PRKRA", "AGO1", "AGO2", "AGO3", "AGO4"]),
        "miRBioGenAtlas_Extended12_Biogenesis_LIN28\tCore-10 machinery plus oncofetal let-7 inhibitors LIN28A/B\t"
        + "\t".join(["DROSHA", "DGCR8", "XPO5", "DICER1", "TARBP2", "PRKRA", "AGO1", "AGO2", "AGO3", "AGO4", "LIN28A", "LIN28B"]),
        "miRBioGenAtlas_Panel14_Biogenesis_SMAD\tExtended-12 plus TGF-beta Microprocessor cofactors SMAD2/4\t"
        + "\t".join(["DROSHA", "DGCR8", "XPO5", "DICER1", "TARBP2", "PRKRA", "AGO1", "AGO2", "AGO3", "AGO4", "LIN28A", "LIN28B", "SMAD2", "SMAD4"]),
        "miRBioGenAtlas_1p34_3_Syntenic_AGO_Cluster\tTandemly clustered Argonaute paralogues on 1p34.3\tAGO1\tAGO3\tAGO4",
        "miRBioGenAtlas_5p_Let7_Oncofetal_Targets\tCanonical 5p-cleaved let-7 oncofetal target mRNAs derepressed in DICER1 RNase IIIb & LIN28 tumours\t"
        + "\t".join(["HMGA2", "IGF2BP1", "IGF2BP2", "IGF2BP3", "LIN28B", "MYCN", "NRAS", "CCND2", "CDC25A", "CDK6"]),
        "miRBioGenAtlas_3p_miR200_EMT_Targets\tCanonical 3p-cleaved miR-200 family EMT target mRNAs spared in DICER1 RNase IIIb mutants\t"
        + "\t".join(["ZEB1", "ZEB2", "FN1", "VIM", "SNAI2", "TWIST1"]),
    ]
    mir_targets = defaultdict(list)
    for ax in top_axes:
        tg = ax["targetGeneSymbol"]
        if tg not in mir_targets[ax["matureMiRNA"]]:
            mir_targets[ax["matureMiRNA"]].append(tg)
    for mir_name, tgs in sorted(mir_targets.items(), key=lambda kv: (-len(kv[1]), kv[0])):
        if len(tgs) >= 4:
            safe_id = mir_name.replace("-", "_") + "_Top_Repressed_TCGA_Targets"
            gmt_lines.append(f"{safe_id}\tTop inversely coupled mRNA targets of {mir_name} across 9,353 TCGA tumours\t" + "\t".join(tgs))
    gmt_lines.extend([
        "miRBioGenAtlas_5p_miR34_p53_Targets\tCanonical p53-activated 5p miR-34 family cell-cycle & survival target mRNAs\t"
        + "\t".join(["BCL2", "CCND1", "CCNE2", "CDK4", "CDK6", "MET", "MYC", "NOTCH1", "SIRT1", "SNAI1", "E2F3"]),
        "miRBioGenAtlas_5p_miR15_16_Apoptosis_Targets\tCanonical 5p miR-15a/16-1 anti-apoptotic & G1/S target mRNAs\t"
        + "\t".join(["BCL2", "CCND1", "CCND3", "CCNE1", "CDK6", "MCL1", "WNT3A", "BMI1", "YAP1"]),
        "miRBioGenAtlas_miR17_92_OncomiR_Targets\tMYC-driven miR-17~92 cluster tumour-suppressor target mRNAs\t"
        + "\t".join(["PTEN", "BCL2L11", "CDKN1A", "E2F1", "RB1", "TGFBR2", "THBS1"]),
        "miRBioGenAtlas_miR21_Suppressor_Targets\tCanonical hsa-miR-21-5p tumour-suppressor target mRNAs\t"
        + "\t".join(["PDCD4", "PTEN", "SPRY2", "RECK", "TPM1", "TIMP3", "BTG2"]),
        "miRBioGenAtlas_8q24_AGO2_HRD_Context_Genes\tHomologous recombination & DNA double-strand break repair factors\t"
        + "\t".join(["BRCA1", "BRCA2", "PALB2", "RAD51", "RAD51C", "RAD51D", "ATM", "ATR", "CHEK1", "CHEK2", "PARP1"]),
        "miRBioGenAtlas_ZSWIM8_TDMD_Machinery_and_Triggers\tZSWIM8 Cullin-RING E3 ubiquitin ligase & endogenous TDMD trigger RNAs\t"
        + "\t".join(["ZSWIM8", "CUL3", "ELOB", "ELOC", "OIP5-AS1", "SERPINE1", "NREP", "BCL2L11", "SDC2", "SSR1"]),
    ])
    (api_dir / "miRBioGenAtlas_gene_sets.gmt").write_text("\n".join(gmt_lines) + "\n", encoding="utf-8")
    bundle["ora_sets"] = [
        {"id": ln.split("\t")[0], "desc": ln.split("\t")[1], "genes": ln.split("\t")[2:]}
        for ln in gmt_lines
    ]

    (DOCS_DIR / "manifest.webmanifest").write_text(json.dumps({
        "name": "miRBioGenAtlas (v2.0.2) — Standalone miRNA Biogenesis Workbench",
        "short_name": "miRBioGenAtlas",
        "start_url": "./index.html",
        "display": "standalone",
        "background_color": "#ffffff",
        "theme_color": "#00709b",
        "description": "Client-side 3D mutant rotamer viewer, .VCF ClinGen ACMG triage, cohort CNA deconfounder, 5p:3p small-RNA scorer, local hypergeometric ORA, and pharmacogenomics reference.",
        "icons": [{
            "src": "data:image/svg+xml,%3Csvg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 64 64'%3E%3Crect width='64' height='64' rx='14' fill='%23111315'/%3E%3Ccircle cx='23' cy='32' r='10' fill='%23009f4d'/%3E%3Ccircle cx='41' cy='32' r='10' fill='%2300709b'/%3E%3C/svg%3E",
            "sizes": "64x64",
            "type": "image/svg+xml",
        }],
    }, indent=2), encoding="utf-8")

    (api_dir / "pediatric_and_drugs.json").write_text(json.dumps({
        "version": "2.0.2",
        "pediatric_sequenced_n": 3511,
        "pediatric_cohorts": ped_cohorts,
        "pediatric_3d_variants": ped_vars,
        "pharmacogenomics_compounds_screened": 266,
        "pharmacogenomics_dose_response_curves": 224202,
        "pharmacogenomic_benchmarks": pgx_bench,
    }, indent=2), encoding="utf-8")

    (api_dir / "kinetic_decay_and_tdmd.json").write_text(json.dumps({
        "version": "2.0.2",
        "saluki_calibrated_human_genes_n": 21324,
        "targetscan_v8_conserved_targets_n": 13036,
        "zswim8_tcga_coding_mut_samples_n": 216,
        "zswim8_tcga_truncating_lof_samples_n": 33,
        "mrna_halflife_kinetic_benchmarks": kinetic_bench,
        "zswim8_tdmd_pan_cancer_benchmarks": tdmd_bench,
        "biogenesis_and_target_halflife_catalog": hl_catalog,
    }, indent=2), encoding="utf-8")

    (api_dir / "index.json").write_text(json.dumps({
        "resource": "miRBioGenAtlas",
        "version": "2.0.2",
        "doi": "10.5281/zenodo.24455067",
        "license_data": "CC-BY-4.0",
        "license_code": "MIT",
        "assemblies_supported": ["GRCh38", "GRCh37"],
        "counts": bundle["meta"],
        "endpoints": {
            "manifest": "api/v2/index.json",
            "panel": "api/v2/panel.json",
            "pancancer": "api/v2/pancancer.json",
            "pediatric_and_drugs": "api/v2/pediatric_and_drugs.json",
            "kinetic_decay_and_tdmd": "api/v2/kinetic_decay_and_tdmd.json",
            "gene_sets_gmt": "api/v2/miRBioGenAtlas_gene_sets.gmt",
            "gene_template": "api/v2/genes/{GENE}.json",
            "genes": [p["geneSymbol"] for p in panel],
        },
    }, indent=2), encoding="utf-8")

    (api_dir / "panel.json").write_text(json.dumps({
        "version": "2.0.2",
        "n_genes": len(panel),
        "genes": panel,
    }, indent=2), encoding="utf-8")

    (api_dir / "pancancer.json").write_text(json.dumps({
        "version": "2.0.2",
        "n_studies": len(study_summary),
        "n_gene_study_pairs": len(compact_long),
        "pathway_burden_ranking_excluding_TP53": top_tumours,
        "study_denominators": study_summary,
        "alteration_frequencies": compact_long,
    }, indent=2), encoding="utf-8")

    vars_by_gene = defaultdict(list)
    for v in compact_vars:
        vars_by_gene[v["g"]].append(v)

    for p in panel:
        g = p["geneSymbol"]
        g_cds = cds_genomic.get(g, {})
        gene_api_obj = {
            "geneSymbol": g,
            "version": "2.0.2",
            "metadata": p,
            "genomic_coordinates": {
                "ensembl_gene_id": g_cds.get("ensg", p["ensemblGeneId"]),
                "ensembl_canonical_transcript": g_cds.get("enst", ""),
                "refseq_canonical": g_cds.get("refseq", p["canonicalRefSeq"]),
                "chromosome": g_cds.get("chr", ""),
                "strand": g_cds.get("strand", 1),
                "cds_exons_grch38": g_cds.get("cds_exons_grch38", []),
                "cds_exons_grch37": g_cds.get("cds_exons_grch37", []),
            },
            "tcga_somatic_variants": vars_by_gene.get(g, []),
            "clinvar_pathogenic_or_likely_pathogenic": clinvar_by_gene.get(g, []),
            "residue_track_columns": ["codonPos", "wtAA", "afdbPlddt", "is3dPocket_le6A", "mean_alphamissense", "mean_esm2_3b_llr", "mean_esm_if1_3d_llr", "observedTcgaCodonMutCount", "clinvarPathogenicCount", "pdbComplexId"],
            "residue_track": residue_tracks.get(g, []),
        }
        (api_genes_dir / f"{g}.json").write_text(json.dumps(gene_api_obj, separators=(",", ":")), encoding="utf-8")
    print("   Exported 18 static REST JSON API endpoints in docs/api/v2/")

    data_json = json.dumps(bundle, separators=(",", ":"))

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>miRBioGenAtlas — Web Server for 3D Variant Biophysics, Cleavage Asymmetry &amp; TDMD Across Human miRNA Biogenesis</title>
<meta name="description" content="Open-access web server for 3D structural variant interpretation, GRCh38/GRCh37 VCF triage, 5p:3p cleavage asymmetry, ZSWIM8 TDMD, and mRNA half-life decay across the human microRNA biogenesis machinery.">
<meta property="og:title" content="miRBioGenAtlas (v2.0.2) — Human miRNA Biogenesis 3D Variant, Cleavage &amp; TDMD Web Server">
<meta property="og:description" content="Interactive 3D mutant rotamer server, 2D DMS matrix, GRCh38/GRCh37 VCF triage, 5p:3p &amp; ZSWIM8 TDMD small-RNA scorer, mRNA half-life ORA, and REST Web Services.">
<meta property="og:type" content="website">
<meta property="og:url" content="https://siddugayam.github.io/miRBioGenAtlas/">
<meta name="twitter:card" content="summary_large_image">
<link rel="canonical" href="https://siddugayam.github.io/miRBioGenAtlas/">
<link rel="manifest" href="manifest.webmanifest">
<link rel="icon" type="image/svg+xml" href="data:image/svg+xml,%3Csvg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 32 32'%3E%3Crect width='32' height='32' rx='8' fill='%23111315'/%3E%3Ccircle cx='11.5' cy='16' r='5' fill='%23009f4d'/%3E%3Ccircle cx='20.5' cy='16' r='5' fill='%2300709b'/%3E%3C/svg%3E">
<script type="application/ld+json">
{{
  "@context": "https://schema.org",
  "@type": "Dataset",
  "name": "miRBioGenAtlas: Pan-cancer alteration and 3D saturation mutagenesis atlas of the human miRNA biogenesis machinery",
  "version": "2.0.2",
  "identifier": "https://doi.org/10.5281/zenodo.24455067",
  "url": "https://siddugayam.github.io/miRBioGenAtlas/",
  "sameAs": "https://github.com/siddugayam/miRBioGenAtlas",
  "description": "Multi-consortium structural, genomic, and functional small-RNA reference covering 15 human miRNA biogenesis and regulatory proteins across 21,140 sequenced tumours (TCGA PanCancer Atlas and MSK-IMPACT), 213,940 single-amino-acid substitutions, 16 experimental PDB complexes, and 9,578 mature miRNA-seq transcriptomes.",
  "license": "https://creativecommons.org/licenses/by/4.0/",
  "isAccessibleForFree": true,
  "keywords": ["microRNA biogenesis", "DICER1", "DROSHA", "AGO2", "saturation mutagenesis", "AlphaMissense", "ESM-IF1", "TCGA PanCancer Atlas", "5p:3p strand ratio"],
  "creator": [
    {{"@type": "Person", "name": "Gayam Prasanna Kumar Reddy", "identifier": "https://orcid.org/0000-0001-5032-364X"}},
    {{"@type": "Person", "name": "Venkat Abhiram Earny", "identifier": "https://orcid.org/0009-0008-6926-553X"}},
    {{"@type": "Person", "name": "Jesil Mathew Aranjani", "identifier": "https://orcid.org/0000-0002-7666-3252"}},
    {{"@type": "Person", "name": "Fayaz Shaik Mahammad", "identifier": "https://orcid.org/0000-0002-1212-7952"}}
  ],
  "distribution": [
    {{"@type": "DataDownload", "encodingFormat": "application/zip", "contentUrl": "https://doi.org/10.5281/zenodo.24455067"}},
    {{"@type": "DataDownload", "encodingFormat": "application/json", "contentUrl": "https://siddugayam.github.io/miRBioGenAtlas/api/v2/index.json"}}
  ]
}}
</script>
<link rel="stylesheet" href="vendor/katex/katex.min.css">
<script src="vendor/katex/katex.min.js"></script>
<script src="vendor/3Dmol-min.js"></script>
<style>
  :root {{
    --bg: #ffffff;
    --canvas: #f8f9fa;
    --surface: #ffffff;
    --subtle: #f3f4f6;
    --ink: #202124;
    --ink-2: #5f6368;
    --ink-3: #80868b;
    --line: #dadce0;
    --line-soft: #ebeef2;
    --accent: #00709b;
    --accent-soft: rgba(0, 112, 155, 0.08);
    --crimson: #c5221f;
    --amber: #b06000;
    --emerald: #137333;
    --sans: -apple-system, BlinkMacSystemFont, "SF Pro Text", "Inter", "Segoe UI", Roboto, Helvetica, Arial, sans-serif;
    --mono: "SF Mono", "JetBrains Mono", ui-monospace, Menlo, Consolas, monospace;
  }}
  * {{ box-sizing: border-box; }}
  html {{ -webkit-font-smoothing: antialiased; -moz-osx-font-smoothing: grayscale; }}
  body {{
    margin: 0;
    font-family: var(--sans);
    background: var(--bg);
    color: var(--ink);
    font-size: 14px;
    line-height: 1.52;
  }}
  .wrap {{ max-width: 1520px; margin: 0 auto; padding: 0 28px; }}

  /* Minimal Google / Apple Top Navigation Bar */
  .topbar {{
    position: sticky;
    top: 0;
    z-index: 40;
    background: rgba(255, 255, 255, 0.92);
    backdrop-filter: saturate(180%) blur(16px);
    -webkit-backdrop-filter: saturate(180%) blur(16px);
    border-bottom: 1px solid var(--line-soft);
    height: 60px;
  }}
  .topbar-inner {{
    height: 100%;
    display: flex;
    align-items: center;
    justify-content: space-between;
    gap: 16px;
  }}
  .brand {{
    display: flex;
    align-items: center;
    gap: 9px;
    font-size: 16.5px;
    font-weight: 600;
    letter-spacing: -0.02em;
    color: var(--ink);
    cursor: pointer;
    white-space: nowrap;
  }}
  .brand-dot {{
    width: 9px;
    height: 9px;
    border-radius: 50%;
    background: #009f4d;
    box-shadow: 11px 0 0 var(--accent);
    margin-right: 11px;
  }}
  .ver-pill {{
    font-family: var(--mono);
    font-size: 11px;
    font-weight: 500;
    color: var(--ink-2);
    background: var(--subtle);
    padding: 1px 7px;
    border-radius: 999px;
  }}
  .nav-tabs {{
    display: flex;
    align-items: center;
    gap: 5px;
    overflow-x: auto;
    scrollbar-width: none;
  }}
  .nav-tabs::-webkit-scrollbar {{ display: none; }}
  .nav-tab {{
    border: none;
    background: transparent;
    padding: 8px 14px;
    border-radius: 999px;
    font-family: var(--sans);
    font-size: 13.5px;
    font-weight: 500;
    color: var(--ink-2);
    cursor: pointer;
    white-space: nowrap;
    transition: background 0.15s ease, color 0.15s ease;
  }}
  .nav-tab:hover {{ background: var(--subtle); color: var(--ink); }}
  .nav-tab.active {{
    background: var(--accent-soft);
    color: var(--accent);
    font-weight: 600;
  }}
  .top-links {{
    display: flex;
    align-items: center;
    gap: 14px;
    font-size: 12.5px;
    white-space: nowrap;
  }}
  .top-links a {{
    color: var(--ink-2);
    text-decoration: none;
  }}
  .top-links a:hover {{ color: var(--accent); }}

  /* Google-Simple Centered Search Hero */
  .search-hero {{
    padding: 30px 0 22px;
    text-align: center;
    border-bottom: 1px solid var(--line-soft);
    background: var(--bg);
  }}
  .search-shell {{
    position: relative;
    max-width: 720px;
    margin: 0 auto;
  }}
  .search-box {{
    display: flex;
    align-items: center;
    height: 50px;
    padding: 0 16px 0 18px;
    background: #ffffff;
    border: 1px solid var(--line);
    border-radius: 999px;
    box-shadow: 0 1px 6px rgba(32, 33, 36, 0.08);
    transition: box-shadow 0.18s ease, border-color 0.18s ease;
  }}
  .search-box:focus-within {{
    border-color: rgba(0, 112, 155, 0.55);
    box-shadow: 0 2px 14px rgba(0, 112, 155, 0.15);
  }}
  .search-icon {{
    width: 18px;
    height: 18px;
    color: var(--ink-3);
    margin-right: 11px;
    flex-shrink: 0;
  }}
  .search-box input {{
    flex: 1;
    border: none;
    outline: none;
    font-size: 15px;
    font-family: var(--sans);
    color: var(--ink);
    background: transparent;
  }}
  .search-kbd {{
    font-family: var(--mono);
    font-size: 11px;
    color: var(--ink-3);
    border: 1px solid var(--line);
    border-radius: 5px;
    padding: 1px 6px;
    margin-left: 8px;
  }}
  .suggest-menu {{
    position: absolute;
    top: 56px;
    left: 0;
    right: 0;
    background: #ffffff;
    border: 1px solid var(--line);
    border-radius: 14px;
    box-shadow: 0 10px 28px rgba(32, 33, 36, 0.14);
    text-align: left;
    padding: 6px;
    z-index: 50;
    display: none;
  }}
  .suggest-menu.open {{ display: block; }}
  .sug-row {{
    display: flex;
    justify-content: space-between;
    align-items: center;
    padding: 9px 13px;
    border-radius: 8px;
    cursor: pointer;
    font-size: 13.5px;
  }}
  .sug-row:hover {{ background: var(--canvas); }}
  .sug-cat {{
    font-family: var(--mono);
    font-size: 10.5px;
    color: var(--ink-3);
  }}
  .quick-Row {{
    display: flex;
    justify-content: center;
    align-items: center;
    flex-wrap: wrap;
    gap: 8px;
    margin-top: 13px;
  }}
  .chip {{
    border: 1px solid var(--line-soft);
    background: var(--canvas);
    color: var(--ink-2);
    font-size: 12.5px;
    padding: 5px 12px;
    border-radius: 999px;
    cursor: pointer;
    transition: all 0.14s ease;
  }}
  .chip:hover {{
    border-color: var(--accent);
    color: var(--accent);
    background: #ffffff;
  }}
  .stat-ribbon {{
    margin-top: 13px;
    display: flex;
    justify-content: center;
    flex-wrap: wrap;
    gap: 20px;
    font-size: 12.5px;
    color: var(--ink-3);
  }}
  .stat-ribbon span[data-term] {{
    border-bottom: 1px dotted var(--line);
    padding-bottom: 1px;
  }}
  .stat-ribbon strong {{ color: var(--ink-2); font-weight: 600; }}

  /* Main Workspace & Clean Surface Cards */
  main.workspace {{
    background: var(--canvas);
    min-height: calc(100vh - 210px);
    padding: 26px 0 52px;
  }}
  .panel {{ display: none; }}
  .panel.active {{ display: block; }}
  .subpanel {{ display: none; }}
  .subpanel.active {{ display: block; }}

  .view-bar {{
    display: flex;
    justify-content: space-between;
    align-items: center;
    flex-wrap: wrap;
    gap: 12px;
    margin-bottom: 16px;
  }}
  /* Apple-style Segmented Control */
  .seg-group {{
    display: inline-flex;
    flex-wrap: wrap;
    gap: 2px;
    background: #e9ecef;
    padding: 3.5px;
    border-radius: 10px;
  }}
  .seg-btn {{
    border: none;
    background: transparent;
    padding: 7px 15px;
    border-radius: 7px;
    font-family: var(--sans);
    font-size: 13px;
    font-weight: 500;
    color: var(--ink-2);
    cursor: pointer;
    transition: all 0.14s ease;
  }}
  .seg-btn:hover {{ color: var(--ink); }}
  .seg-btn.active {{
    background: #ffffff;
    color: var(--ink);
    font-weight: 600;
    box-shadow: 0 1px 3px rgba(0,0,0,0.08);
  }}
  .guide-btn {{
    display: inline-flex;
    align-items: center;
    gap: 6px;
    height: 34px;
    padding: 0 13px;
    border-radius: 999px;
    border: 1px solid var(--line);
    background: #ffffff;
    color: var(--ink-2);
    font-size: 12.5px;
    font-weight: 500;
    cursor: pointer;
    transition: all 0.14s ease;
  }}
  .guide-btn:hover {{ border-color: var(--accent); color: var(--accent); }}

  .card {{
    background: var(--surface);
    border: 1px solid var(--line-soft);
    border-radius: 15px;
    padding: 22px 24px;
    box-shadow: 0 1px 3px rgba(32, 33, 36, 0.03);
  }}
  .card-head {{
    display: flex;
    justify-content: space-between;
    align-items: center;
    flex-wrap: wrap;
    gap: 10px;
    margin-bottom: 15px;
  }}
  .card-head h2 {{
    margin: 0;
    font-size: 16.5px;
    font-weight: 600;
    letter-spacing: -0.015em;
  }}
  .meta-note {{ font-size: 12.5px; color: var(--ink-3); }}

  /* Minimal Controls */
  .controls {{
    display: flex;
    flex-wrap: wrap;
    gap: 10px;
    align-items: center;
    margin-bottom: 14px;
  }}
  select, input[type="text"].ctrl-input {{
    height: 36px;
    padding: 0 12px;
    border: 1px solid var(--line);
    border-radius: 8px;
    font-size: 13px;
    font-family: var(--sans);
    color: var(--ink);
    background: #ffffff;
  }}
  select:focus, input[type="text"].ctrl-input:focus, textarea.batch-area:focus {{
    outline: none;
    border-color: var(--accent);
  }}
  textarea.batch-area {{
    width: 100%;
    min-height: 92px;
    padding: 10px 12px;
    border: 1px solid var(--line);
    border-radius: 10px;
    font-size: 13px;
    font-family: var(--mono);
    color: var(--ink);
    background: #ffffff;
    resize: vertical;
    line-height: 1.5;
  }}
  .btn-action {{
    height: 36px;
    background: var(--ink);
    color: #ffffff;
    border: none;
    padding: 0 15px;
    border-radius: 8px;
    font-size: 13px;
    font-weight: 500;
    cursor: pointer;
  }}
  .btn-action:hover {{ opacity: 0.88; }}
  .btn-subtle {{
    height: 30px;
    background: #ffffff;
    color: var(--ink-2);
    border: 1px solid var(--line);
    padding: 0 11px;
    border-radius: 7px;
    font-size: 12px;
    cursor: pointer;
    transition: background 0.12s ease, color 0.12s ease, border-color 0.12s ease;
  }}
  .btn-subtle:hover {{ color: var(--ink); background: var(--canvas); border-color: #bdc1c6; }}
  .step-group {{
    display: inline-flex;
    align-items: center;
    border: 1px solid var(--line);
    border-radius: 8px;
    overflow: hidden;
    background: #ffffff;
  }}
  .step-btn {{
    height: 34px;
    width: 30px;
    border: none;
    background: #ffffff;
    color: var(--ink-2);
    font-size: 16px;
    line-height: 1;
    cursor: pointer;
    padding: 0;
  }}
  .step-btn:hover {{ background: var(--canvas); color: var(--accent); }}
  .step-group input.ctrl-input {{
    border: none;
    border-left: 1px solid var(--line-soft);
    border-right: 1px solid var(--line-soft);
    border-radius: 0;
    height: 34px;
  }}

  /* Lollipop & Enlarged 3D Workbench */
  .svg-track {{
    width: 100%;
    overflow-x: auto;
    border: 1px solid var(--line-soft);
    border-radius: 11px;
    background: #fbfcfd;
    padding: 8px 12px 4px;
    margin-bottom: 18px;
  }}
  .workbench {{
    display: grid;
    grid-template-columns: 1.52fr 1fr;
    gap: 22px;
    align-items: stretch;
  }}
  .workbench.theatre {{
    grid-template-columns: 1fr;
  }}
  @media (max-width: 1100px) {{
    .workbench {{ grid-template-columns: 1fr; }}
  }}
  .vp-shell {{
    border-radius: 13px;
    overflow: hidden;
    background: #111315;
    border: 1px solid #26292e;
    box-shadow: 0 4px 16px rgba(17, 19, 21, 0.10);
  }}
  .vp-bar {{
    background: #1a1d21;
    padding: 9px 12px;
    display: flex;
    flex-wrap: wrap;
    gap: 7px;
    justify-content: space-between;
    align-items: center;
  }}
  .vp-bar select {{
    height: 30px;
    background: #272b31;
    color: #f1f3f4;
    border: 1px solid #3c4043;
    font-size: 12px;
    border-radius: 6px;
    padding: 0 9px;
  }}
  .vp-btn {{
    height: 30px;
    background: #272b31;
    color: #e8eaed;
    border: 1px solid #3c4043;
    border-radius: 6px;
    padding: 0 10px;
    font-size: 12px;
    cursor: pointer;
    transition: background 0.12s ease;
  }}
  .vp-btn:hover {{ background: #353a42; }}
  .vp-btn.active-vp {{ background: var(--accent); border-color: var(--accent); color: #ffffff; }}
  .mol3d-stage {{
    position: relative;
    width: 100%;
    height: 600px;
    background: #111315;
    transition: height 0.18s ease;
  }}
  .workbench.theatre .mol3d-stage {{
    height: 760px;
  }}
  @media (max-width: 720px) {{
    .mol3d-stage {{ height: 440px; }}
  }}
  .mol3d-hud {{
    position: absolute;
    top: 12px;
    left: 14px;
    color: #e8eaed;
    font-family: var(--mono);
    font-size: 11.5px;
    background: rgba(26, 29, 33, 0.80);
    padding: 5px 10px;
    border-radius: 7px;
    pointer-events: none;
    z-index: 5;
  }}
  .mol3d-legend {{
    position: absolute;
    bottom: 12px;
    left: 14px;
    right: 14px;
    background: rgba(20, 22, 26, 0.84);
    color: #dadce0;
    padding: 7px 12px;
    border-radius: 7px;
    font-size: 11.5px;
    display: flex;
    flex-wrap: wrap;
    gap: 15px;
    z-index: 5;
  }}
  .swatch {{ display: inline-block; width: 8.5px; height: 8.5px; border-radius: 50%; margin-right: 5px; }}

  /* Clean Visual Residue Scorecard */
  .scorecard {{
    border: 1px solid var(--line-soft);
    border-radius: 13px;
    padding: 20px 22px;
    background: #ffffff;
    display: flex;
    flex-direction: column;
    justify-content: space-between;
    gap: 14px;
  }}
  .aa-strip {{
    display: grid;
    grid-template-columns: repeat(19, minmax(22px, 1fr));
    gap: 3.5px;
    margin: 12px 0 16px;
  }}
  .aa-cell {{
    background: var(--canvas);
    border: 1px solid var(--line);
    border-top-width: 3px;
    border-radius: 5px;
    height: 32px;
    font-family: var(--mono);
    font-size: 12px;
    font-weight: 600;
    color: var(--ink);
    cursor: pointer;
    padding: 0;
  }}
  .aa-cell:hover {{ background: #e8eaed; }}
  .aa-cell.active {{ background: var(--ink); color: #ffffff; border-color: var(--ink); }}

  .metric-tiles {{
    display: grid;
    grid-template-columns: repeat(3, 1fr);
    gap: 10px;
    margin-bottom: 12px;
  }}
  @media (max-width: 560px) {{
    .metric-tiles {{ grid-template-columns: repeat(2, 1fr); }}
  }}
  .m-tile {{
    background: var(--canvas);
    border: 1px solid var(--line-soft);
    border-radius: 10px;
    padding: 11px 13px;
  }}
  .m-lbl {{
    font-size: 11.5px;
    color: var(--ink-3);
    display: block;
    margin-bottom: 3px;
  }}
  .m-val {{
    font-size: 17px;
    font-weight: 600;
    color: var(--ink);
    font-variant-numeric: tabular-nums;
  }}
  .m-sub {{
    font-size: 11.5px;
    color: var(--ink-2);
    margin-top: 2px;
  }}
  .summary-pill {{
    padding: 12px 14px;
    border-radius: 10px;
    background: var(--canvas);
    font-size: 13px;
    color: var(--ink-2);
    line-height: 1.5;
  }}

  /* Clean Minimal Tables with Universal One-Click Sorting */
  .table-wrap {{
    overflow-x: auto;
    max-height: 620px;
    overflow-y: auto;
    border: 1px solid var(--line-soft);
    border-radius: 11px;
  }}
  table {{
    width: 100%;
    border-collapse: collapse;
    font-size: 13px;
    font-variant-numeric: tabular-nums;
  }}
  th, td {{
    padding: 10px 13px;
    border-bottom: 1px solid var(--line-soft);
    text-align: left;
    white-space: nowrap;
  }}
  th {{
    background: #fafafa;
    position: sticky;
    top: 0;
    z-index: 2;
    font-size: 11.5px;
    font-weight: 600;
    color: var(--ink-2);
    border-bottom: 1px solid var(--line);
  }}
  th.sortable {{
    cursor: pointer;
    user-select: none;
    transition: background 0.12s ease, color 0.12s ease;
  }}
  th.sortable:hover {{
    background: #f1f3f5;
    color: var(--ink);
  }}
  th.sortable::after {{
    content: " ↕";
    font-size: 10px;
    color: #bdc1c6;
    font-weight: 400;
  }}
  th.sortable.sort-asc {{ color: var(--accent); }}
  th.sortable.sort-asc::after {{ content: " ▲"; color: var(--accent); font-size: 9.5px; }}
  th.sortable.sort-desc {{ color: var(--accent); }}
  th.sortable.sort-desc::after {{ content: " ▼"; color: var(--accent); font-size: 9.5px; }}
  tbody tr:hover td {{ background: #f8fafd; }}
  tbody tr.row-flash td {{ background: rgba(0, 112, 155, 0.11); transition: background 0.6s ease; }}
  code {{ font-family: var(--mono); font-size: 12.5px; }}

  .tag {{
    display: inline-flex;
    align-items: center;
    gap: 5px;
    font-size: 11.5px;
    font-weight: 500;
    padding: 2px 8px;
    border-radius: 999px;
    background: var(--subtle);
    color: var(--ink);
  }}
  .dot {{ width: 6px; height: 6px; border-radius: 50%; display: inline-block; }}
  .dot-crimson {{ background: var(--crimson); }}
  .dot-amber {{ background: var(--amber); }}
  .dot-petrol {{ background: var(--accent); }}
  .dot-emerald {{ background: var(--emerald); }}
  .dot-slate {{ background: var(--ink-3); }}

  .hm-cell {{
    text-align: center;
    font-family: var(--mono);
    font-size: 11.5px;
    padding: 7px 5px;
    cursor: pointer;
    transition: outline 0.08s ease;
  }}
  .hm-cell:hover {{
    outline: 2px solid var(--ink);
    outline-offset: -2px;
    position: relative;
    z-index: 1;
  }}
  .hm-ramp {{
    width: 110px;
    height: 9px;
    border-radius: 999px;
    border: 1px solid var(--line);
    background: linear-gradient(90deg, #ffffff 0%, #7fb8cd 50%, #00587c 100%);
    display: inline-block;
  }}

  /* Dotted Interactive Terms & Light Floating KaTeX Popover */
  [data-term] {{
    border-bottom: 1px dotted rgba(95, 99, 104, 0.55);
    cursor: help;
  }}
  th.sortable[data-term] {{
    cursor: pointer;
  }}
  [data-term]:hover {{
    color: var(--accent);
    border-bottom-color: var(--accent);
  }}
  .popover {{
    position: fixed;
    z-index: 9999;
    width: 416px;
    max-width: calc(100vw - 24px);
    background: #ffffff;
    color: var(--ink);
    border: 1px solid var(--line);
    border-radius: 14px;
    padding: 14px 16px;
    box-shadow: 0 12px 32px rgba(32, 33, 36, 0.16);
    display: none;
  }}
  .popover.visible {{ display: block; }}
  .pop-cat {{
    font-family: var(--mono);
    font-size: 10px;
    text-transform: uppercase;
    letter-spacing: 0.05em;
    color: var(--accent);
  }}
  .pop-title {{ font-size: 14px; font-weight: 600; margin: 2px 0 6px; }}
  .pop-desc {{ font-size: 12.5px; color: var(--ink-2); margin-bottom: 10px; }}
  .pop-math {{
    background: var(--canvas);
    border: 1px solid var(--line-soft);
    border-radius: 8px;
    padding: 8px 10px;
    margin-bottom: 8px;
    overflow-x: auto;
    text-align: center;
    font-size: 13px;
  }}
  .pop-thresh {{ font-size: 11.5px; color: var(--ink-3); }}
  .pop-cite {{
    margin-top: 7px;
    padding-top: 7px;
    border-top: 1px solid var(--line-soft);
    font-size: 11px;
    color: var(--ink-3);
    display: flex;
    flex-wrap: wrap;
    justify-content: space-between;
    align-items: center;
    gap: 6px;
  }}
  .pop-cite a {{
    color: var(--accent);
    text-decoration: none;
    font-weight: 500;
  }}
  .pop-cite a:hover {{ text-decoration: underline; }}

  /* Slide-Over Contextual Guide Drawer */
  .drawer-backdrop {{
    position: fixed;
    inset: 0;
    background: rgba(32, 33, 36, 0.25);
    z-index: 90;
    display: none;
  }}
  .drawer-backdrop.open {{ display: block; }}
  .drawer {{
    position: fixed;
    top: 0;
    right: 0;
    bottom: 0;
    width: 450px;
    max-width: 92vw;
    background: #ffffff;
    border-left: 1px solid var(--line);
    box-shadow: -8px 0 28px rgba(32, 33, 36, 0.12);
    z-index: 95;
    padding: 24px;
    overflow-y: auto;
    transform: translateX(100%);
    transition: transform 0.2s ease;
  }}
  .drawer.open {{ transform: translateX(0); }}

  /* Spacious LaTeX Equation Gallery Cards */
  .eq-grid {{
    display: grid;
    grid-template-columns: repeat(2, 1fr);
    gap: 16px;
  }}
  @media (max-width: 1024px) {{
    .eq-grid {{ grid-template-columns: 1fr; }}
  }}
  .eq-card {{
    background: #ffffff;
    border: 1px solid var(--line-soft);
    border-radius: 12px;
    padding: 18px 20px;
    display: flex;
    flex-direction: column;
    justify-content: space-between;
    gap: 12px;
  }}
  .eq-math-box {{
    background: var(--canvas);
    border-radius: 9px;
    padding: 14px 12px;
    overflow-x: auto;
    text-align: center;
    min-height: 60px;
    display: flex;
    align-items: center;
    justify-content: center;
  }}
  .eq-vars {{
    margin-top: 9px;
    padding: 8px 11px;
    background: #fafbfc;
    border: 1px solid var(--line-soft);
    border-radius: 8px;
    display: flex;
    flex-direction: column;
    gap: 5px;
  }}
  .eq-vars-hdr {{
    font-family: var(--mono);
    font-size: 10px;
    font-weight: 600;
    text-transform: uppercase;
    letter-spacing: 0.04em;
    color: var(--ink-3);
    margin-bottom: 1px;
  }}
  .eq-var-row {{
    display: flex;
    flex-wrap: wrap;
    align-items: baseline;
    gap: 4px 9px;
    font-size: 11.5px;
    line-height: 1.42;
  }}
  .eq-var-sym {{
    display: inline-block;
    background: #ffffff;
    border: 1px solid var(--line-soft);
    border-radius: 5px;
    padding: 1px 7px;
    font-size: 11.5px;
    color: var(--ink);
    flex-shrink: 0;
  }}
  .eq-var-desc {{
    color: var(--ink-2);
    flex: 1;
    min-width: 170px;
  }}
  .eq-cite {{
    margin-top: 4px;
    padding-top: 9px;
    border-top: 1px solid var(--line-soft);
    font-size: 11.5px;
    color: var(--ink-3);
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    gap: 5px 8px;
    line-height: 1.45;
  }}
  .eq-cite a {{
    color: var(--accent);
    text-decoration: none;
    font-weight: 500;
  }}
  .eq-cite a:hover {{ text-decoration: underline; }}
  .pathway-steps {{
    display: grid;
    grid-template-columns: repeat(5, 1fr);
    gap: 12px;
    margin-bottom: 18px;
  }}
  @media (max-width: 980px) {{
    .pathway-steps {{ grid-template-columns: repeat(2, 1fr); }}
  }}
  .p-card {{
    background: var(--canvas);
    border: 1px solid var(--line-soft);
    border-radius: 10px;
    padding: 14px;
  }}

  footer {{
    border-top: 1px solid var(--line-soft);
    background: #ffffff;
    padding: 20px 0;
    color: var(--ink-3);
    font-size: 12.5px;
  }}

  /* Clean Home-Page About, Authors & Citation Section */
  .about-section {{
    background: #ffffff;
    border-top: 1px solid var(--line-soft);
    padding: 40px 0 36px;
  }}
  .about-grid {{
    display: grid;
    grid-template-columns: 1.25fr 1fr;
    gap: 24px;
    margin-bottom: 24px;
  }}
  @media (max-width: 960px) {{
    .about-grid {{ grid-template-columns: 1fr; }}
  }}
  .pillars-row {{
    display: grid;
    grid-template-columns: repeat(3, 1fr);
    gap: 10px;
    margin-top: 14px;
  }}
  @media (max-width: 680px) {{
    .pillars-row {{ grid-template-columns: 1fr; }}
  }}
  .pillar-tile {{
    background: var(--canvas);
    border: 1px solid var(--line-soft);
    border-radius: 10px;
    padding: 11px 13px;
  }}
  .authors-grid {{
    display: grid;
    grid-template-columns: repeat(4, 1fr);
    gap: 12px;
    margin-bottom: 20px;
  }}
  @media (max-width: 1024px) {{
    .authors-grid {{ grid-template-columns: repeat(2, 1fr); }}
  }}
  @media (max-width: 560px) {{
    .authors-grid {{ grid-template-columns: 1fr; }}
  }}
  .author-card {{
    border: 1px solid var(--line-soft);
    border-radius: 11px;
    padding: 13px 15px;
    background: var(--canvas);
    display: flex;
    flex-direction: column;
    justify-content: space-between;
    gap: 8px;
  }}
  .orcid-link {{
    display: inline-flex;
    align-items: center;
    gap: 5px;
    font-family: var(--mono);
    font-size: 11px;
    color: var(--emerald);
    text-decoration: none;
  }}
  .orcid-link:hover {{ text-decoration: underline; }}
  .cite-box {{
    background: var(--canvas);
    border: 1px solid var(--line-soft);
    border-radius: 11px;
    padding: 14px 16px;
    font-size: 12.5px;
    color: var(--ink-2);
  }}

  /* Dedicated Sub-Header Public Datasets Row, Visual Legends & Table Guides */
  .public-bar {{
    background: #f8fafc;
    border-bottom: 1px solid var(--line-soft);
    padding: 7px 0;
    font-size: 11.5px;
  }}
  .public-bar-inner {{
    display: flex;
    align-items: center;
    justify-content: space-between;
    flex-wrap: wrap;
    gap: 7px 12px;
  }}
  .pub-left {{
    display: inline-flex;
    align-items: center;
    gap: 7px;
    color: var(--ink-2);
    font-weight: 600;
    white-space: nowrap;
  }}
  .pub-gene-sel {{
    height: 25px !important;
    padding: 0 8px !important;
    font-size: 11.5px !important;
    font-weight: 600;
    border-radius: 999px !important;
    background: #ffffff;
    color: var(--accent) !important;
    border: 1px solid rgba(0, 112, 155, 0.30) !important;
    cursor: pointer;
  }}
  .pub-links {{
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    gap: 5px;
  }}
  .xref-pill {{
    display: inline-flex;
    align-items: center;
    gap: 4px;
    padding: 2px 9px;
    border-radius: 999px;
    border: 1px solid var(--line-soft);
    background: #ffffff;
    color: var(--ink-2);
    text-decoration: none;
    font-size: 11px;
    transition: all 0.12s ease;
    white-space: nowrap;
  }}
  .xref-pill:hover {{
    border-color: var(--accent);
    color: var(--accent);
    background: var(--accent-soft);
  }}
  .loeuf-pill {{
    display: inline-flex;
    align-items: center;
    gap: 5px;
    padding: 2px 9px;
    border-radius: 999px;
    font-family: var(--mono);
    font-size: 11px;
    font-weight: 600;
  }}
  .plot-legend {{
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    gap: 8px 15px;
    padding: 7px 11px;
    margin-top: 4px;
    background: #f4f6f9;
    border-top: 1px solid var(--line-soft);
    border-radius: 7px;
    font-size: 11.5px;
    color: var(--ink-2);
  }}
  .table-guide {{
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    justify-content: space-between;
    gap: 6px 14px;
    padding: 8px 12px;
    margin-bottom: 11px;
    background: var(--canvas);
    border: 1px solid var(--line-soft);
    border-left: 3px solid var(--accent);
    border-radius: 8px;
    font-size: 12px;
    color: var(--ink-2);
    line-height: 1.45;
  }}
  .leg-item {{
    display: inline-flex;
    align-items: center;
    gap: 5px;
    white-space: nowrap;
  }}
  .leg-line {{
    display: inline-block;
    width: 14px;
    height: 2.5px;
    border-radius: 1px;
  }}
  .leg-box {{
    display: inline-block;
    width: 10px;
    height: 10px;
    border-radius: 2.5px;
  }}
  /* Universal Dynamic SVG Plot Engine: Instant Hover HUD, Zoom/Pan Toolbar, Sliders & Lightbox */
  .svg-track {{
    position: relative;
  }}
  .svg-track svg {{
    display: block;
    user-select: none;
    transition: box-shadow 0.15s ease;
  }}
  .svg-track.is-zoomed svg {{
    cursor: grab;
  }}
  .svg-track.is-panning svg {{
    cursor: grabbing;
  }}
  .svg-hover-active {{
    filter: drop-shadow(0 2px 7px rgba(0, 112, 155, 0.50));
    stroke-width: 2.3px !important;
    fill-opacity: 1 !important;
  }}
  .plot-hud-bar {{
    position: absolute;
    top: 7px;
    right: 9px;
    display: inline-flex;
    align-items: center;
    gap: 3px;
    padding: 3px 5px;
    border-radius: 8px;
    background: rgba(255, 255, 255, 0.90);
    border: 1px solid rgba(203, 213, 225, 0.85);
    box-shadow: 0 2px 8px rgba(15, 23, 42, 0.07);
    opacity: 0.42;
    transition: opacity 0.15s ease;
    z-index: 6;
  }}
  .svg-track:hover .plot-hud-bar, .plot-hud-bar:focus-within {{
    opacity: 1;
  }}
  .plot-hud-btn {{
    height: 22px;
    padding: 0 6px;
    border: 1px solid transparent;
    border-radius: 5px;
    background: transparent;
    color: var(--ink-2);
    font-family: var(--mono);
    font-size: 10.5px;
    font-weight: 600;
    cursor: pointer;
    line-height: 1;
    transition: all 0.12s ease;
  }}
  .plot-hud-btn:hover {{
    background: var(--accent-soft);
    color: var(--accent);
    border-color: rgba(0, 112, 155, 0.25);
  }}
  .dyn-ctrl-strip {{
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    gap: 8px 14px;
    padding: 7px 12px;
    margin-bottom: 9px;
    background: #f8fafd;
    border: 1px solid rgba(0, 112, 155, 0.16);
    border-radius: 8px;
    font-size: 11.5px;
    color: var(--ink-2);
  }}
  .dyn-ctrl-strip label {{
    display: inline-flex;
    align-items: center;
    gap: 6px;
    font-weight: 500;
    white-space: nowrap;
  }}
  .dyn-range {{
    width: 108px;
    accent-color: var(--accent);
    cursor: pointer;
  }}
  .dyn-val-pill {{
    display: inline-block;
    min-width: 40px;
    text-align: center;
    padding: 1px 7px;
    border-radius: 999px;
    background: #ffffff;
    border: 1px solid var(--line);
    font-family: var(--mono);
    font-size: 11px;
    font-weight: 700;
    color: var(--accent);
  }}
  #dyn-plot-tip {{
    position: fixed;
    z-index: 9999;
    pointer-events: none;
    background: rgba(15, 20, 28, 0.96);
    color: #f8fafc;
    border: 1px solid rgba(148, 163, 184, 0.30);
    border-radius: 9px;
    padding: 8px 11px;
    max-width: 360px;
    box-shadow: 0 12px 28px rgba(0, 0, 0, 0.34);
    font-size: 11.5px;
    line-height: 1.48;
    display: none;
  }}
  #dyn-plot-tip .dt-head {{
    font-weight: 700;
    color: #7dd3fc;
    margin-bottom: 3px;
    font-size: 12px;
  }}
  #dyn-plot-tip .dt-row {{
    color: #e2e8f0;
    font-family: var(--mono);
    font-size: 10.8px;
  }}
  .lightbox-backdrop {{
    position: fixed;
    inset: 0;
    z-index: 9990;
    background: rgba(15, 23, 42, 0.68);
    backdrop-filter: blur(3px);
    display: none;
    align-items: center;
    justify-content: center;
    padding: 22px;
  }}
  .lightbox-backdrop.open {{
    display: flex;
  }}
  .lightbox-card {{
    width: min(1360px, 96vw);
    max-height: 92vh;
    overflow: auto;
    background: #ffffff;
    border-radius: 14px;
    padding: 18px 20px;
    box-shadow: 0 24px 64px rgba(0, 0, 0, 0.38);
  }}
  .contact-hud {{
    position: absolute;
    top: 12px;
    right: 14px;
    width: 214px;
    background: rgba(20, 22, 26, 0.92);
    border: 1px solid #3c4043;
    border-radius: 10px;
    padding: 9px 10px;
    z-index: 8;
    display: none;
    box-shadow: 0 8px 24px rgba(0,0,0,0.38);
  }}
  .contact-hud.open {{ display: block; }}
  .score-bottom {{
    display: grid;
    grid-template-columns: 1fr auto;
    gap: 12px;
    align-items: center;
  }}
  @media (max-width: 620px) {{
    .score-bottom {{ grid-template-columns: 1fr; }}
  }}
  .radar-box {{
    width: 132px;
    min-height: 128px;
    padding: 4px 4px 5px;
    border: 1px solid var(--line-soft);
    border-radius: 10px;
    background: var(--canvas);
    display: flex;
    flex-direction: column;
    align-items: center;
    justify-content: center;
    flex-shrink: 0;
  }}

  /* ClinGen ACMG Badges, Two-Hit Syndrome Banner & Ma'ayan Lab Harmonizome / Enrichr Styles */
  .acmg-pill {{
    display: inline-flex;
    align-items: center;
    gap: 5px;
    padding: 2px 8px;
    border-radius: 6px;
    font-family: var(--mono);
    font-size: 11px;
    font-weight: 600;
    white-space: nowrap;
  }}
  .acmg-pvs1 {{ background: #fef2f2; color: #991b1b; border: 1px solid #fecaca; }}
  .acmg-strong {{ background: #fff1f2; color: #be123c; border: 1px solid #fecdd3; }}
  .acmg-mod {{ background: #fffbeb; color: #b45309; border: 1px solid #fde68a; }}
  .acmg-ind {{ background: #f3f4f6; color: #4b5563; border: 1px solid #e5e7eb; }}
  .acmg-bmod {{ background: #ecfeff; color: #0e7490; border: 1px solid #a5f3fc; }}
  .acmg-bstrong {{ background: #ecfdf5; color: #047857; border: 1px solid #a7f3d0; }}
  .acmg-bar {{
    display: flex;
    justify-content: space-between;
    align-items: center;
    flex-wrap: wrap;
    gap: 6px 12px;
    margin-top: 6px;
    padding: 6px 10px;
    background: #fcfcfd;
    border: 1px solid var(--line-soft);
    border-radius: 8px;
    font-size: 11.5px;
    color: var(--ink-2);
  }}
  .syndrome-banner {{
    margin-bottom: 12px;
    padding: 11px 14px;
    border-radius: 10px;
    border: 1px solid #fecdd3;
    border-left: 4px solid var(--crimson);
    background: #fffafa;
    font-size: 12.5px;
    color: var(--ink);
    line-height: 1.5;
  }}
  .syndrome-banner.info-tone {{
    border-color: #bae6fd;
    border-left-color: var(--accent);
    background: #f8fcff;
  }}
  .enrichr-toolbar {{
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    justify-content: space-between;
    gap: 8px 12px;
    padding: 9px 12px;
    margin-bottom: 12px;
    background: #f8fafd;
    border: 1px solid rgba(0, 112, 155, 0.20);
    border-radius: 9px;
    font-size: 12px;
  }}
  .btn-enrichr {{
    height: 29px;
    padding: 0 11px;
    border-radius: 7px;
    border: 1px solid rgba(197, 34, 31, 0.28);
    background: #ffffff;
    color: #b91c1c;
    font-family: var(--sans);
    font-size: 11.5px;
    font-weight: 600;
    cursor: pointer;
    display: inline-flex;
    align-items: center;
    gap: 5px;
    transition: all 0.12s ease;
    text-decoration: none;
  }}
  .btn-enrichr:hover {{
    background: #fef2f2;
    border-color: #b91c1c;
  }}
  .enrichr-bars {{
    display: flex;
    flex-direction: column;
    gap: 5px;
    margin-bottom: 14px;
  }}
  .enrichr-row {{
    position: relative;
    height: 27px;
    background: #f3f5f8;
    border-radius: 6px;
    overflow: hidden;
    display: flex;
    align-items: center;
    justify-content: space-between;
    padding: 0 10px;
    font-size: 12px;
    cursor: pointer;
    border: 1px solid transparent;
  }}
  .enrichr-row:hover {{ border-color: var(--accent); }}
  .enrichr-fill {{
    position: absolute;
    left: 0;
    top: 0;
    bottom: 0;
    border-radius: 5px;
    z-index: 0;
    transition: width 0.2s ease;
  }}
  .enrichr-lbl, .enrichr-val {{
    position: relative;
    z-index: 1;
    font-variant-numeric: tabular-nums;
  }}
  .hz-grid {{
    display: grid;
    grid-template-columns: 1.35fr 1fr;
    gap: 16px;
    margin-top: 14px;
    margin-bottom: 18px;
  }}
  @media (max-width: 980px) {{
    .hz-grid {{ grid-template-columns: 1fr; }}
  }}
  .hz-card {{
    border: 1px solid var(--line-soft);
    border-radius: 10px;
    padding: 12px 14px;
    background: var(--canvas);
  }}
  .hz-attr-row {{
    display: grid;
    grid-template-columns: 138px 1fr 68px;
    align-items: center;
    gap: 8px;
    padding: 5px 0;
    border-bottom: 1px dashed var(--line-soft);
    font-size: 12px;
  }}
  .hz-attr-row:last-child {{ border-bottom: none; }}

  /* 1-Page Printable Variant Report Mode */
  #print-report-banner, #print-3d-img {{ display: none; }}
  @media print {{
    body {{ background: #ffffff; font-size: 11.5px; }}
    .topbar, .public-bar, .search-hero, .view-bar, #exp-dms, #exp-tcga, #exp-batch, .table-guide, .plot-legend, .contact-hud, .about-section, footer, .vp-bar, .guide-btn, .no-print, #lollipop-svg-wrap, .popover, .drawer, .drawer-backdrop {{
      display: none !important;
    }}
    main.workspace {{ background: #ffffff; padding: 0; min-height: auto; }}
    .wrap {{ max-width: 100%; padding: 0; }}
    #print-report-banner {{
      display: flex !important;
      justify-content: space-between;
      align-items: baseline;
      border-bottom: 2px solid #202124;
      padding-bottom: 8px;
      margin-bottom: 12px;
    }}
    .card {{ border: none; padding: 0; box-shadow: none; }}
    #struct3d-card > .card-head {{ display: none !important; }}
    .workbench {{ grid-template-columns: 1fr 1fr !important; gap: 14px; }}
    .mol3d-stage {{ display: none !important; }}
    #print-3d-img {{
      display: block !important;
      width: 100%;
      max-height: 310px;
      object-fit: contain;
      background: #111315;
    }}
    .aa-strip {{ display: none !important; }}
    #exp-codon {{ display: block !important; margin-top: 14px; }}
    #exp-codon .table-wrap {{ max-height: none !important; overflow: visible !important; }}
  }}
</style>
</head>
<body>

<!-- Minimal Top Header -->
<header class="topbar">
  <div class="wrap topbar-inner">
    <div class="brand" onclick="switchTab('tab-variants', document.getElementById('btn-tab-variants'))">
      <span class="brand-dot"></span>
      <span>miRBioGenAtlas</span>
      <span class="ver-pill">v2.0.2</span>
    </div>

    <nav class="nav-tabs" aria-label="Sections">
      <button class="nav-tab active" id="btn-tab-variants" onclick="switchTab('tab-variants', this)">Explorer</button>
      <button class="nav-tab" id="btn-tab-heatmap" onclick="switchTab('tab-heatmap', this)">Pan-Cancer</button>
      <button class="nav-tab" id="btn-tab-mirna" onclick="switchTab('tab-mirna', this)">Small-RNA</button>
      <button class="nav-tab" id="btn-tab-clinical" onclick="switchTab('tab-clinical', this)">Clinical &amp; Biology</button>
      <button class="nav-tab" id="btn-tab-docs" onclick="switchTab('tab-docs', this)">Formulas &amp; Data</button>
      <button class="nav-tab" onclick="document.getElementById('about-atlas').scrollIntoView({{behavior:'smooth'}})">About &amp; Cite</button>
    </nav>

    <div class="top-links">
      <a href="manual.html" target="_blank" rel="noopener" title="Open ArchWiki-style User Manual">Manual</a>
      <a href="https://doi.org/10.5281/zenodo.24455067" target="_blank" rel="noopener">DOI</a>
      <a href="https://github.com/siddugayam/miRBioGenAtlas" target="_blank" rel="noopener">GitHub</a>
    </div>
  </div>
</header>

<!-- Dedicated Sub-Header Row: Access from Public Datasets -->
<div class="public-bar no-print" role="region" aria-label="Access from Public Datasets">
  <div class="wrap public-bar-inner">
    <div class="pub-left">
      <span>Access from Public Datasets:</span>
      <select id="pubbar-gene" class="pub-gene-sel" aria-label="Select gene for external public datasets" onchange="syncGeneFromPublicBar(this.value)"></select>
    </div>
    <div class="pub-links" id="public-datasets-links"></div>
  </div>
</div>

<!-- Google-Simple Omni-Search Hero -->
<section class="search-hero">
  <div class="wrap">
    <div class="search-shell">
      <div class="search-box">
        <svg class="search-icon" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2">
          <circle cx="11" cy="11" r="7"></circle>
          <line x1="20" y1="20" x2="16.35" y2="16.35"></line>
        </svg>
        <input type="text" id="global-search" autocomplete="off" placeholder="Search gene, AA/cDNA/GRCh38 VCF, rsID, or formula (e.g. DICER1 E1705K, chr14:95094139:C>T, c.5113G>A)..." oninput="updateSearchSuggestions(this.value)" onfocus="showRecentOrSuggestions(this.value)" onkeydown="handleSearchKey(event)">
        <span class="search-kbd">&#8984;K</span>
      </div>
      <div id="suggest-menu" class="suggest-menu"></div>
    </div>

    <div class="quick-Row">
      <button class="chip" onclick="loadPresetMutation('DICER1','E1705K')">DICER1 E1705K</button>
      <button class="chip" onclick="loadPresetMutation('AGO2','G604R')" title="Mendelian Lessel-Kreienkamp neurodevelopmental variant (ClinVar 2* Pathogenic)">AGO2 G604R (Mendelian)</button>
      <button class="chip" onclick="runGlobalSearch('chr14:95094139:C>T')" title="Resolve GRCh38 VCF coordinate directly to 3D protein">chr14:95094139:C&gt;T</button>
      <button class="chip" onclick="loadPresetMutation('DROSHA','E1147K')">DROSHA E1147K</button>
      <button class="chip" onclick="openDmsLandscape()">2D DMS Heatmap</button>
      <button class="chip" onclick="openBatchTriage()">.VCF + ACMG Triage</button>
      <button class="chip" onclick="openApiDocs()">Web Services &amp; .GMT</button>
      <button class="chip" onclick="openFormulaTab()">LaTeX Equations &rarr;</button>
    </div>

    <div class="stat-ribbon">
      <span data-term="kpi_proteins"><strong>15</strong> human miRNA proteins</span>
      <span data-term="kpi_sat"><strong>213,940</strong> 3D variants</span>
      <span data-term="kpi_pdb"><strong>16</strong> PDB complexes</span>
      <span data-term="kpi_auc"><strong>0.978</strong> ClinVar AUC</span>
      <span><strong>21,324</strong> 4sU mRNA half-lives</span>
      <span data-term="kpi_tumours"><strong>24,651</strong> cohort profiles</span>
    </div>

    <div class="stat-ribbon" style="margin-top:6px;font-size:11.5px;gap:14px;">
      <span><strong>Open Licence:</strong> <a href="https://github.com/siddugayam/miRBioGenAtlas/blob/main/LICENSE" target="_blank" rel="noopener" style="color:var(--accent);text-decoration:none;font-weight:600;">MIT (Code)</a> &middot; <a href="https://creativecommons.org/licenses/by/4.0/" target="_blank" rel="noopener" style="color:var(--accent);text-decoration:none;font-weight:600;">CC BY 4.0 (Data)</a></span>
      <span>No Login &middot; Zero Tracking Cookies</span>
      <span><a href="examples/mirbiogen_webservice_client.py" download style="color:var(--accent);text-decoration:none;font-weight:600;">&#8681; Python Web-Service Template (<code>.py</code>)</a></span>
      <span><a href="examples/sample_variants_grch38.vcf" download style="color:var(--accent);text-decoration:none;font-weight:600;">&#8681; Sample <code>.VCF</code></a> &middot; <a href="examples/sample_smallrna_rpm.tsv" download style="color:var(--accent);text-decoration:none;font-weight:600;">Sample <code>miRNA.tsv</code></a></span>
      <span><a href="manual.html" target="_blank" rel="noopener" style="color:var(--emerald);text-decoration:none;font-weight:600;">Help &amp; Tutorial Manual &rarr;</a></span>
    </div>
  </div>
</section>

<main class="workspace">
  <div class="wrap">

    <!-- TAB 1: 3D VARIANT & SATURATION EXPLORER -->
    <section id="tab-variants" class="panel active">
      <div id="print-report-banner">
        <div>
          <strong style="font-size:15px;">miRBioGenAtlas (v2.0.2) — 3D Structural &amp; Biophysical Variant Report</strong>
          <div style="font-size:11px;color:#5f6368;">DOI: 10.5281/zenodo.24455067 &middot; https://siddugayam.github.io/miRBioGenAtlas/</div>
        </div>
        <span id="print-report-date" style="font-family:var(--mono);font-size:11px;color:#5f6368;"></span>
      </div>

      <div class="card" id="struct3d-card">
        <div class="card-head">
          <div style="display:flex;align-items:center;gap:10px;flex-wrap:wrap;">
            <select id="lol-gene" onchange="renderLollipopAndLoadSat()" style="font-weight:600;"></select>
            <div class="step-group" title="Step along residues with ‹ / › or Left / Right arrow keys">
              <button class="step-btn" onclick="stepCodon(-1)" aria-label="Previous residue">&lsaquo;</button>
              <input type="text" class="ctrl-input" id="sat-query" placeholder="Codon or variant (E1705K)" oninput="inspectSaturationCodon()" style="width:150px;font-family:var(--mono);font-weight:500;">
              <button class="step-btn" onclick="stepCodon(1)" aria-label="Next residue">&rsaquo;</button>
            </div>
            <span class="meta-note" id="sat-status"></span>
            <span id="gene-bio-badges" style="display:inline-flex;gap:6px;align-items:center;flex-wrap:wrap;"></span>
          </div>
          <div style="display:flex;gap:7px;align-items:center;">
            <button class="btn-subtle" onclick="downloadLollipopSVG()" title="Export publication-ready vector SVG of domain &amp; lollipop track">Track SVG</button>
            <button class="guide-btn" onclick="openGuideDrawer('explorer')">&#9432; How this works</button>
          </div>
        </div>

        <div id="lollipop-svg-wrap" class="svg-track"></div>

        <div class="workbench" id="explorer-workbench">
          <div>
            <div class="vp-shell">
              <div class="vp-bar">
                <div style="display:flex;gap:6px;flex-wrap:wrap;">
                  <select id="mol3d-mode" onchange="refresh3DScene()" aria-label="3D Mode">
                    <option value="overlay">Overlay: WT + Mutant</option>
                    <option value="mutant">Mutant Only</option>
                    <option value="wt">Wild-Type Only</option>
                    <option value="rcsb">Experimental PDB</option>
                  </select>
                  <select id="mol3d-color" onchange="refresh3DScene()" aria-label="Coloring">
                    <option value="plddt">Color: pLDDT</option>
                    <option value="domain">Color: Domains</option>
                    <option value="am">Color: AlphaMissense</option>
                    <option value="pocket">Color: Active Pocket</option>
                  </select>
                </div>
                <div style="display:flex;gap:5px;flex-wrap:wrap;">
                  <button class="vp-btn" onclick="zoomToMutatedResidue()">8&Aring; Focus</button>
                  <button class="vp-btn" onclick="resetFullProtein3D()">Full</button>
                  <button class="vp-btn" id="btn-nbrs" onclick="toggleNeighbors3D()">Shell: On</button>
                  <button class="vp-btn" id="btn-surf" onclick="toggleSurface3D()" title="Render translucent 8.5Å pocket Van der Waals surface">Surface</button>
                  <button class="vp-btn" id="btn-2dmap" onclick="toggleContactMap2D()" title="AlphaFold 2D Cα domain packing &amp; contact matrix">2D Map</button>
                  <button class="vp-btn" id="btn-spin" onclick="toggleSpin3D()">Spin</button>
                  <button class="vp-btn" onclick="download3DSnapshotPNG()" title="Save 3D PNG image">PNG</button>
                  <button class="vp-btn" onclick="downloadMutatedPDB()" title="Download atomic PDB coordinates">PDB</button>
                  <button class="vp-btn" id="btn-expand3d" onclick="toggleTheatre3D()" title="Expand 3D viewer to full width">Expand</button>
                </div>
              </div>
              <img id="print-3d-img" alt="3D Structural Snapshot">
              <div class="mol3d-stage">
                <div class="mol3d-hud" id="mol3d-hud">DICER1</div>
                <div class="contact-hud" id="contact-hud">
                  <div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:5px;color:#e8eaed;font-size:11px;font-family:var(--mono);">
                    <span>2D C&alpha; Packing (&le;24&Aring;)</span>
                    <button onclick="toggleContactMap2D()" style="border:none;background:none;color:#9aa0a6;cursor:pointer;font-size:14px;line-height:1;">&times;</button>
                  </div>
                  <canvas id="contact-canvas" width="192" height="192" style="width:192px;height:192px;border-radius:6px;cursor:crosshair;display:block;background:#111315;" onclick="handleContactMapClick(event)" title="Click anywhere on 2D matrix to jump to that residue in 3D"></canvas>
                  <div style="display:flex;align-items:center;justify-content:space-between;gap:5px;margin-top:5px;font-size:9.5px;color:#cbd5e1;font-family:var(--mono);">
                    <span>0&Aring;</span>
                    <span style="flex:1;height:5px;border-radius:999px;background:linear-gradient(90deg,#12bfa9 0%,#135664 55%,#16191e 100%);border:1px solid #3c4043;"></span>
                    <span>24&Aring;</span>
                  </div>
                  <div style="display:flex;justify-content:space-between;margin-top:3px;font-size:9.5px;color:#9aa0a6;font-family:var(--mono);">
                    <span>1 aa</span><span style="color:#ff4d6d;">&#10010; Active aa</span><span id="contact-max-lbl">L aa</span>
                  </div>
                </div>
                <div id="mol3d-canvas" style="width:100%;height:100%;position:relative;"></div>
                <div class="mol3d-legend" id="mol3d-legend">
                  <span><i class="swatch" style="background:#0095c8;"></i>WT</span>
                  <span data-term="rotamer_clash"><i class="swatch" style="background:#e11d48;"></i>Mutant rotamer</span>
                  <span data-term="burial_8a"><i class="swatch" style="background:#94a3b8;"></i>8&Aring; shell</span>
                  <span data-term="dist_na"><i class="swatch" style="background:#f59e0b;"></i>Contact</span>
                  <span data-term="rotamer_clash"><i class="swatch" style="background:#ff3b30;"></i>Clash (&lt;2.4&Aring;)</span>
                </div>
              </div>
            </div>
          </div>

          <div class="scorecard" id="prop-delta-panel"></div>
        </div>
      </div>

      <!-- Segmented Sub-View Below 3D Workbench -->
      <div class="view-bar" style="margin-top:20px;">
        <div class="seg-group">
          <button class="seg-btn active" id="seg-exp-codon" onclick="switchSub('exp-sub', 'exp-codon', this)">Codon 19-AA Scan</button>
          <button class="seg-btn" id="seg-exp-dms" onclick="switchSub('exp-sub', 'exp-dms', this); renderDmsHeatmap();">2D DMS Landscape</button>
          <button class="seg-btn" id="seg-exp-tcga" onclick="switchSub('exp-sub', 'exp-tcga', this)">Observed Tumour Variants (6,292)</button>
          <button class="seg-btn" id="seg-exp-batch" onclick="switchSub('exp-sub', 'exp-batch', this)">.VCF Variant Triage</button>
        </div>
      </div>

      <div id="exp-codon" class="subpanel exp-sub active">
        <div class="card" id="sat-codon-detail"></div>
      </div>

      <div id="exp-dms" class="subpanel exp-sub">
        <div class="card">
          <div class="card-head">
            <div>
              <h2>2D Deep Mutational Scanning (DMS) Saturation Heatmap</h2>
              <div class="meta-note" style="margin-top:2px;">20 amino acids &times; sliding sequence window &middot; Click any cell to model its 3D side-chain rotamer above</div>
            </div>
            <div style="display:flex;gap:8px;align-items:center;flex-wrap:wrap;">
              <select id="dms-metric" onchange="renderDmsHeatmap()">
                <option value="am">Metric: AlphaMissense Pathogenicity</option>
                <option value="if1">Metric: ESM-IF1 3D Fold &Delta;logP</option>
                <option value="e2">Metric: ESM-2 Evolutionary &Delta;&ell;</option>
              </select>
              <select id="dms-span" onchange="renderDmsHeatmap()">
                <option value="25">Window: &plusmn;25 aa (51 codons)</option>
                <option value="40">Window: &plusmn;40 aa (81 codons)</option>
              </select>
              <select id="dms-domain-sel" onchange="jumpDmsToDomain(this.value)">
                <option value="">Jump to domain...</option>
              </select>
              <div class="step-group">
                <button class="step-btn" onclick="stepDmsWindow(-25)" title="Shift window N-terminal">&lsaquo;</button>
                <button class="step-btn" onclick="stepDmsWindow(25)" title="Shift window C-terminal">&rsaquo;</button>
              </div>
            </div>
          </div>
          <div id="dms-legend-bar" class="table-guide"></div>
          <div id="dms-svg-wrap" class="svg-track" style="margin-bottom:0;"></div>
        </div>
      </div>

      <div id="exp-tcga" class="subpanel exp-sub">
        <div class="card">
          <div class="card-head">
            <h2>Observed TCGA Somatic Coding Variants</h2>
            <span class="meta-note" id="var-count"></span>
          </div>
          <div class="controls">
            <select id="var-gene" onchange="renderVariants()"><option value="ALL">All 15 genes</option></select>
            <select id="var-tier" onchange="renderVariants()">
              <option value="ALL">All structural tiers</option>
              <option value="3D_Catalytic_or_Substrate_Pocket_Driver">3D pocket (&le;6 &Aring;)</option>
              <option value="Pathogenic_Fold_or_Interface_Missense">Pathogenic fold / interface</option>
              <option value="Truncating_LoF">Truncating LoF</option>
              <option value="Ambiguous_Missense_VUS">Ambiguous VUS</option>
              <option value="Likely_Benign_Passenger_Missense">Likely benign</option>
            </select>
            <select id="var-mech" onchange="renderVariants()">
              <option value="ALL">All 3D mechanisms</option>
              <option value="Fold_Preserving_Catalytic_or_Interface">Active / interface</option>
              <option value="Thermodynamic_Fold_Destabilizing">Fold-destabilising</option>
              <option value="Tolerated_Neutral">Neutral</option>
            </select>
            <input type="text" class="ctrl-input" id="var-q" placeholder="Filter variant, study, ClinVar..." oninput="renderVariants()">
            <button class="btn-subtle" style="height:34px;" onclick="downloadContainerPNG('tcga-plm-if1-plot','miRBioGenAtlas_TCGA_PLM_vs_IF1.png')">Plot PNG</button>
            <button class="btn-subtle" style="height:34px;" onclick="downloadContainerSVG('tcga-plm-if1-plot','miRBioGenAtlas_TCGA_PLM_vs_IF1.svg')">Plot SVG</button>
            <button class="btn-action" onclick="exportFilteredVariantsCSV()">Export CSV</button>
          </div>
          <div class="dyn-ctrl-strip">
            <strong style="color:var(--ink);">Live Plot Controls:</strong>
            <label>X-Axis:
              <select id="tcga-x-axis" onchange="renderTcgaScatterPlot()">
                <option value="esm">ESM-2 (3B) &Delta;&ell;</option>
                <option value="esm1v">ESM-1v (650M) &Delta;&ell;</option>
                <option value="am">AlphaMissense (0&ndash;1)</option>
                <option value="dpocket">3D Pocket Distance (&Aring;)</option>
              </select>
            </label>
            <label>ESM-IF1 Fold Cutoff:
              <input type="range" class="dyn-range" id="tcga-if1-cut" min="-4.5" max="0.5" step="0.1" value="-1.5" oninput="renderTcgaScatterPlot()">
              <span class="dyn-val-pill" id="tcga-if1-val">-1.5</span>
            </label>
            <label id="tcga-evo-wrap">Seq Constraint Cutoff:
              <input type="range" class="dyn-range" id="tcga-evo-cut" min="-10.0" max="-1.0" step="0.2" value="-5.0" oninput="renderTcgaScatterPlot()">
              <span class="dyn-val-pill" id="tcga-evo-val">-5.0</span>
            </label>
            <label>Color:
              <select id="tcga-col-mode" onchange="renderTcgaScatterPlot()">
                <option value="live_mech">Live 3D Mechanism</option>
                <option value="clinvar">ClinVar Assertion</option>
                <option value="gene">Gene Family</option>
              </select>
            </label>
          </div>
          <div id="tcga-plm-if1-plot" class="svg-track" style="margin-bottom:14px;"></div>
          <div class="table-guide">
            <span><strong>Reading Guide:</strong> <code>RNA / Metal (&Aring;)</code> = heavy-atom distance in Cryo-EM/X-ray PDB (<strong>&le;6.0 &Aring;</strong> = active pocket) &middot; <code>AlphaMissense &ge; 0.564</code> pathogenic &middot; <code>ESM-IF1 &gt; &minus;1.5</code> fold intact vs <code>&le; &minus;1.5</code> unfolding.</span>
            <span class="meta-note">Click <strong>View</strong> to load in 3D &middot; Click <code>&#8597;</code> headers to sort &middot; Hover dotted headers for LaTeX</span>
          </div>
          <div class="table-wrap">
            <table id="var-table">
              <thead>
                <tr>
                  <th>3D</th><th>Gene</th><th>Variant</th>
                  <th data-term="kpi_tumours">TCGA</th>
                  <th data-term="kpi_auc">ClinVar</th>
                  <th data-term="struct_tier">Tier</th>
                  <th data-term="mech_regime">Mechanism</th>
                  <th data-term="kpi_pdb">PDB</th>
                  <th data-term="dist_na">RNA (&Aring;)</th>
                  <th data-term="dist_metal">Metal (&Aring;)</th>
                  <th data-term="alphamissense">AlphaMissense</th>
                  <th data-term="esm2_llr">ESM-2</th>
                  <th data-term="esm1v_llr">ESM-1v</th>
                  <th data-term="esm_if1">ESM-IF1</th>
                  <th>Cohorts</th>
                </tr>
              </thead>
              <tbody></tbody>
            </table>
          </div>
        </div>
      </div>

      <div id="exp-batch" class="subpanel exp-sub">
        <div class="card" ondragover="event.preventDefault()" ondrop="handleBatchFileDrop(event)">
          <div class="card-head">
            <div>
              <h2>.VCF Clinical &amp; Somatic Variant Triage + ClinGen ACMG Calibration (GRCh38 / GRCh37)</h2>
              <div class="meta-note" style="margin-top:2px;">Upload or drop an uncompressed <code>.vcf</code> file, or paste VCF/HGVS calls below &middot; Calibrates ClinGen SVI <code>PP3/BP4/PM1/PVS1</code> points &amp; screens for two-hit <em>DICER1</em> syndrome locally in browser</div>
            </div>
            <span class="meta-note" id="batch-summary"></span>
          </div>
          <textarea id="batch-input" class="batch-area" placeholder="#CHROM	POS	ID	REF	ALT&#10;chr14	95132572	.	G	A&#10;chr14	95094139	.	C	T&#10;chr14	95108998	.	T	C"></textarea>
          <div class="controls" style="margin-top:10px;">
            <button class="btn-action" onclick="runBatchTriage()">Score .VCF Variants</button>
            <label class="btn-subtle" style="height:34px;display:inline-flex;align-items:center;cursor:pointer;font-weight:600;color:var(--accent);border-color:rgba(0,112,155,0.35);">
              Upload .VCF
              <input type="file" id="vcf-file-input" accept=".vcf" style="display:none;" onchange="handleBatchFileSelect(this.files)">
            </label>
            <button class="btn-subtle" style="height:34px;" onclick="loadBatchExample('mendelian')" title="Disease-agnostic sample: Mendelian AGO2 G604R + two-hit DICER1 + DROSHA E1147K + benign control">Sample: Mendelian &amp; 2-Hit .VCF</button>
            <button class="btn-subtle" style="height:34px;" onclick="loadBatchExample('twohit')" title="Germline DICER1 Q84* + somatic RNase IIIb E1705K + benign passenger K868R">Two-Hit DICER1 .VCF</button>
            <a class="btn-subtle" href="examples/sample_variants_grch38.vcf" download style="height:34px;display:inline-flex;align-items:center;text-decoration:none;" title="Download raw sample VCFv4.2 file to inspect formatting">&#8681; Sample .VCF</a>
            <button class="btn-subtle" style="height:34px;" onclick="copyCalculatorPermalink('vcf', this)" title="Copy bookmarkable URL to reproduce these interactive .VCF results">Bookmark Result Link</button>
            <button class="btn-subtle" style="height:34px;font-weight:600;color:var(--emerald);border-color:rgba(19,115,51,0.35);" onclick="runLocalOraFromVcfGenes()" title="Run built-in standalone hypergeometric ORA offline without external servers">Local ORA (.VCF)</button>
            <button class="btn-enrichr" style="height:34px;" onclick="sendBatchGenesToEnrichr()" title="Send altered genes from this .VCF directly to Ma'ayan Lab Enrichr">Enrichr (.VCF Genes) &#8599;</button>
            <button class="btn-subtle" style="height:34px;" onclick="downloadAnalysisNotebook('batch')" title="Export executable Jupyter Notebook (.ipynb) reproducing this .VCF triage">Export .ipynb</button>
            <button class="btn-subtle" style="height:34px;" onclick="exportBatchTriageCSV()">Export CSV</button>
            <button class="btn-subtle" style="height:34px;" onclick="clearBatchTriage()">Clear</button>
          </div>
          <div id="vcf-syndrome-banner" style="display:none;"></div>
          <div class="table-guide">
            <span><strong>.VCF &amp; ClinGen ACMG Key:</strong> Auto-detects <strong>GRCh38</strong> &amp; <strong>GRCh37/hg19</strong> MANE Select CDS exons &middot; Empirical ClinGen SVI calibration (612 ClinVar controls, Eq. <code>F17</code>): <code>PP3_Strong</code> (&ge;0.86, LR+ 21.8, +4 pts), <code>PP3_Mod</code> (0.80&ndash;0.86, LR+ 4.8, +2 pts), <code>BP4_Mod</code> (0.15&ndash;0.34, &minus;2 pts), <code>BP4_Strong</code> (&lt;0.15, &minus;4 pts), <code>+PM1</code> (&le;6.0 &Aring; PDB pocket), <code>PVS1_LoF</code> (+8 pts).</span>
            <span class="meta-note">File upload accepts <code>.vcf</code> strictly</span>
          </div>
          <div class="table-wrap">
            <table id="batch-table">
              <thead>
                <tr>
                  <th>3D</th><th>Input / Genomic</th><th>Gene</th><th>Protein &amp; cDNA</th>
                  <th data-term="clingen_acmg">ClinGen ACMG</th>
                  <th data-term="mech_regime">3D Mechanism</th>
                  <th data-term="alphamissense">AlphaMissense</th>
                  <th data-term="esm_if1">ESM-IF1 3D &Delta;logP</th>
                  <th data-term="esm2_llr">ESM-2</th>
                  <th data-term="grantham">Grantham D</th>
                  <th data-term="dist_na">Pocket (&Aring;)</th>
                  <th>TCGA</th><th>ClinVar</th>
                </tr>
              </thead>
              <tbody></tbody>
            </table>
          </div>
        </div>
      </div>
    </section>

    <!-- TAB 2: PAN-CANCER LANDSCAPE -->
    <section id="tab-heatmap" class="panel">
      <div class="view-bar">
        <div class="seg-group">
          <button class="seg-btn active" onclick="switchSub('pc-sub', 'pc-matrix', this)">15 &times; 32 Gene Matrix</button>
          <button class="seg-btn" onclick="switchSub('pc-sub', 'pc-ranking', this)">32-Study Pathway Burden</button>
          <button class="seg-btn" onclick="switchSub('pc-sub', 'pc-codes', this)">Study Denominators (N = 10,195)</button>
          <button class="seg-btn" id="seg-pc-custom" onclick="switchSub('pc-sub', 'pc-custom', this)">Deconfound Your Cohort</button>
        </div>
        <button class="guide-btn" onclick="openGuideDrawer('pancancer')">&#9432; How this works</button>
      </div>

      <div id="pc-matrix" class="subpanel pc-sub active">
        <div class="card">
          <div class="card-head">
            <div>
              <h2>Pan-Cancer Alteration Matrix (15 Genes &times; 32 TCGA Studies)</h2>
              <div class="meta-note" style="margin-top:2px;">Matched exome + CNA cohorts (N = 10,195 tumours) &middot; Hover any cell for exact counts or click to inspect variants</div>
            </div>
            <div style="display:flex;align-items:center;gap:12px;flex-wrap:wrap;">
              <div id="hm-legend" style="display:flex;align-items:center;gap:7px;font-size:11.5px;color:var(--ink-2);font-family:var(--mono);"></div>
              <select id="hm-metric" onchange="renderHeatmap()">
                <option value="hc">Strict: Mutation or Focal GISTIC2 &plusmn;2</option>
                <option value="fcna">Focal High-Level CNA Only (&plusmn;2)</option>
                <option value="mut">Somatic Coding Mutation (All)</option>
                <option value="nhm">Somatic Mutation (Non-Hypermutated)</option>
                <option value="any">Broad: Mutation or Any GISTIC2 &ne; 0</option>
              </select>
              <button class="btn-action" onclick="exportLongCSV()">Export CSV</button>
            </div>
          </div>
          <div id="hm-explainer" class="table-guide"></div>
          <div id="hm-container" class="table-wrap" style="max-height:none;"></div>
        </div>
      </div>

      <div id="pc-ranking" class="subpanel pc-sub">
        <div class="card">
          <div class="card-head">
            <div>
              <h2>Synteny-Aware Patient Pathway Burden (Excluding TP53)</h2>
              <div class="meta-note" style="margin-top:2px;">Collapses tandem 1p34.3 (AGO1/3/4) &amp; 18q21.1 (SMAD2/4) clusters &middot; Contrasts broad GISTIC2 &ne; 0 inflation against strict focal &plusmn;2</div>
            </div>
            <div style="display:flex;gap:8px;align-items:center;">
              <button class="btn-subtle" onclick="downloadContainerPNG('pc-burden-plot','miRBioGenAtlas_32Study_Pathway_Burden.png')">Export PNG</button>
              <button class="btn-subtle" onclick="downloadContainerSVG('pc-burden-plot','miRBioGenAtlas_32Study_Pathway_Burden.svg')">Export SVG</button>
            </div>
          </div>
          <div class="dyn-ctrl-strip">
            <strong style="color:var(--ink);">Live Ranking &amp; Layers:</strong>
            <label>Sort By:
              <select id="pc-sort-by" onchange="renderPathwayBurdenPlot()">
                <option value="c10">Core-10 Strict %</option>
                <option value="e12">Extended-12 (+LIN28) %</option>
                <option value="p14">Panel-14 (+SMAD2/4) %</option>
                <option value="brd">Core-10 Broad (GISTIC2&ne;0) %</option>
                <option value="infl">Arm-Aneuploidy Inflation Removed</option>
                <option value="n">Matched Sample Size (N)</option>
              </select>
            </label>
            <label><input type="checkbox" id="pc-sh-c10" checked onchange="renderPathwayBurdenPlot()"> Core-10</label>
            <label><input type="checkbox" id="pc-sh-e12" checked onchange="renderPathwayBurdenPlot()"> Ext-12</label>
            <label><input type="checkbox" id="pc-sh-p14" checked onchange="renderPathwayBurdenPlot()"> Panel-14</label>
            <label><input type="checkbox" id="pc-sh-brd" checked onchange="renderPathwayBurdenPlot()"> Broad CNA</label>
            <label><input type="checkbox" id="pc-hide-lown" onchange="renderPathwayBurdenPlot()"> Exclude N &lt; 100</label>
          </div>
          <div id="pc-burden-plot" class="svg-track" style="margin-bottom:14px;"></div>
          <div class="table-guide">
            <span><strong>Reading Guide:</strong> <strong>Core-10</strong> = dedicated maturation/RISC enzymes &middot; <strong>Extended-12</strong> = +<code>LIN28A/B</code> &middot; <strong>Panel-14</strong> = +<code>SMAD2/4</code> (<code>TP53</code> excluded so ubiquitous p53 loss does not mask miRNA-pathway specificity). Co-deleted <code>1p34.3</code> or <code>18q21.1</code> genes count once per patient.</span>
            <span class="meta-note"><code>*</code> = Low-N study (N &lt; 100) &middot; Click <code>&#8597;</code> to sort</span>
          </div>
          <div class="table-wrap">
            <table id="cohort-burden-table">
              <thead>
                <tr>
                  <th>Rank</th><th>Study</th><th>Matched N</th>
                  <th data-term="tier_core10">Core-10 Strict % (n)</th>
                  <th data-term="tier_ext12">Extended-12 %</th>
                  <th data-term="tier_panel14">Panel-14 %</th>
                  <th data-term="broad_any">Core-10 Broad %</th>
                  <th data-term="synteny">1p34.3 Co-CNA %</th>
                </tr>
              </thead>
              <tbody></tbody>
            </table>
          </div>
        </div>
      </div>

      <div id="pc-codes" class="subpanel pc-sub">
        <div class="card">
          <div class="card-head">
            <h2>TCGA 32-Study Acronym Decoder &amp; Sample Counts</h2>
            <span class="meta-note">Exact S_seq &cap; S_CNA denominators</span>
          </div>
          <div class="table-guide">
            <span><strong>Reading Guide:</strong> <strong>Matched N</strong> = exact intersection of exome-sequenced (<code>Exome</code>) and SNP6 copy-number profiled (<code>CNA</code>) primary tumours audited against Hoadley et al. (<em>Cell</em> 2018) &middot; <strong>Hypermut</strong> = POLE/MSI tumours (&gt;10 mut/Mb or &ge;500 coding mutations).</span>
            <span class="meta-note"><code>*</code> = Study N &lt; 100 &middot; Click <code>&#8597;</code> to sort</span>
          </div>
          <div class="table-wrap">
            <table id="study-decoder-table">
              <thead>
                <tr>
                  <th>Code</th><th>Cancer Type</th><th>Matched N</th><th>Exome</th><th>CNA</th><th>mRNA</th><th>miRNA</th>
                  <th data-term="hypermutator">Hypermut</th><th data-term="hypermutator">Non-Hypermut</th>
                </tr>
              </thead>
              <tbody></tbody>
            </table>
          </div>
        </div>
      </div>

      <div id="pc-custom" class="subpanel pc-sub">
        <div class="card">
          <div class="card-head">
            <div>
              <h2>Standalone Cohort Copy-Number &amp; Hypermutator Deconfounder (Eq. F1&ndash;F3)</h2>
              <div class="meta-note" style="margin-top:2px;">Run synteny-aware (1p34.3 / 18q21.1), focal GISTIC2 (&plusmn;2 vs &plusmn;1 arm aneuploidy) &amp; hypermutator filtering on your own TSV/CSV cohort locally in browser</div>
            </div>
            <span class="meta-note" id="user-cohort-summary"></span>
          </div>
          <textarea id="user-cohort-input" class="batch-area" style="min-height:115px;" placeholder="Sample_ID&#9;Gene&#9;GISTIC2_CNA&#9;Nonsyn_Mut&#9;TMB&#10;TUMOUR_01&#9;AGO2&#9;1&#9;0&#9;2.4&#10;TUMOUR_02&#9;AGO1&#9;-2&#9;0&#9;3.1"></textarea>
          <div class="controls" style="margin-top:10px;">
            <button class="btn-action" onclick="runUserCohortDeconfounder()">Deconfound Cohort</button>
            <label class="btn-subtle" style="height:34px;display:inline-flex;align-items:center;cursor:pointer;font-weight:600;color:var(--accent);border-color:rgba(0,112,155,0.35);">
              Upload Cohort (.tsv / .csv)
              <input type="file" accept=".tsv,.csv,.txt" style="display:none;" onchange="handleCohortFileSelect(this.files)">
            </label>
            <button class="btn-subtle" style="height:34px;" onclick="loadCustomCohortDemo()">Demo: Unfiltered 24-Sample Cohort</button>
            <a class="btn-subtle" href="examples/sample_cohort_cna_mut.tsv" download style="height:34px;display:inline-flex;align-items:center;text-decoration:none;" title="Download sample TSV cohort file to confirm required columns">&#8681; Sample .TSV</a>
            <button class="btn-subtle" style="height:34px;" onclick="copyCalculatorPermalink('deconfound', this)" title="Copy bookmarkable URL to this interactive deconfounded output">Bookmark Result Link</button>
            <button class="btn-subtle" style="height:34px;" onclick="downloadContainerSVG('user-cohort-svg','miRBioGenAtlas_Cohort_Deconfounding.svg')">Export SVG</button>
            <button class="btn-subtle" style="height:34px;" onclick="exportUserCohortCSV()">Export Clean CSV</button>
          </div>
          <div id="user-cohort-svg" class="svg-track" style="margin-bottom:12px;"></div>
          <div class="table-guide">
            <span><strong>Standalone Method Engine:</strong> Filters shallow whole-arm <code>GISTIC2 &plusmn;1</code> aneuploidy, collapses co-deleted <code>1p34.3 (AGO1/3/4)</code> and <code>18q21.1 (SMAD2/4)</code> clusters to 1 event per patient, and flags <code>TMB &ge; 10 mut/Mb</code> hypermutator passengers without transmitting data off your machine.</span>
          </div>
          <div class="table-wrap" style="max-height:320px;">
            <table id="user-cohort-table">
              <thead>
                <tr>
                  <th>Sample ID</th><th data-term="hypermutator">Hypermutator</th><th data-term="broad_any">Core-10 Broad</th>
                  <th data-term="tier_core10">Core-10 Strict</th><th data-term="tier_ext12">Extended-12 Strict</th>
                  <th data-term="tier_panel14">Panel-14 Strict</th><th>Deconfounded Non-Hypermut</th><th>Filtered Artifacts</th>
                </tr>
              </thead>
              <tbody></tbody>
            </table>
          </div>
        </div>
      </div>
    </section>

    <!-- TAB 3: SMALL-RNA & TARGETS -->
    <section id="tab-mirna" class="panel">
      <div class="view-bar">
        <div class="seg-group">
          <button class="seg-btn active" onclick="switchSub('mir-sub', 'mir-bench', this)">Enzymatic Benchmarks</button>
          <button class="seg-btn" onclick="switchSub('mir-sub', 'mir-dicer', this)">DICER1 5p:3p Tumours</button>
          <button class="seg-btn" onclick="switchSub('mir-sub', 'mir-pairs', this)">Top miRNA &times; mRNA Pairs</button>
          <button class="seg-btn" id="seg-mir-tdmd" onclick="switchSub('mir-sub', 'mir-tdmd', this); renderKineticDecayPlot(); renderTdmdZswim8Plot();">Kinetic Decay &amp; TDMD</button>
          <button class="seg-btn" id="seg-mir-custom" onclick="switchSub('mir-sub', 'mir-custom', this)">Score Your miRNA-seq &amp; Local ORA</button>
        </div>
        <button class="guide-btn" onclick="openGuideDrawer('mirna')">&#9432; How this works</button>
      </div>

      <div id="mir-bench" class="subpanel mir-sub active">
        <div class="card">
          <div class="card-head">
            <div>
              <h2>Mature miRNA-seq &amp; RISC Target Benchmarks</h2>
              <div class="meta-note" style="margin-top:2px;">9,578 miRNA-seq &middot; 192 canonical duplexes &middot; Paired Group-B control vs Group-A altered median shifts</div>
            </div>
            <button class="btn-subtle" onclick="downloadContainerSVG('mir-bench-plot','miRBioGenAtlas_SmallRNA_Benchmarks.svg')">Export SVG</button>
          </div>
          <div id="mir-bench-plot" class="svg-track" style="margin-bottom:14px;"></div>
          <div class="table-guide">
            <span><strong>Reading Guide:</strong> <strong>Shift</strong> = <code>Median(Group A) &minus; Median(Group B)</code> evaluated by tie-corrected two-sided Wilcoxon&ndash;Mann&ndash;Whitney test &middot; Negative <code>Duplex 5p:3p</code> shift = selective 5p cleavage loss; positive <code>Target Z</code> shift = target mRNA derepression; <code>hsa-miR-451a</code> = DICER1-independent AGO2-Slicer control.</span>
            <span class="meta-note">Hover dotted headers for LaTeX equations &amp; citations</span>
          </div>
          <div class="table-wrap">
            <table id="mir-bench-table">
              <thead>
                <tr>
                  <th>Benchmark</th><th data-term="duplex_5p3p">Metric</th><th>Group A (n)</th><th>Median A</th><th>Group B (n)</th><th>Median B</th>
                  <th data-term="rank_shift_p">Shift</th><th data-term="rank_shift_p">Two-Sided p</th>
                </tr>
              </thead>
              <tbody></tbody>
            </table>
          </div>
        </div>
      </div>

      <div id="mir-dicer" class="subpanel mir-sub">
        <div class="card">
          <div class="card-head">
            <div>
              <h2>DICER1-Altered Tumours: Endogenous 5p:3p Strand Collapse &amp; let-7 Derepression</h2>
              <div class="meta-note" style="margin-top:2px;">RNase IIIb cleaves 5p strands while RNase IIIa cleaves 3p strands &middot; Within-hairpin 5p:3p ratios cancel transcriptional noise</div>
            </div>
            <div style="display:flex;gap:8px;align-items:center;">
              <button class="btn-subtle" id="dicer-reset-btn" style="display:none;" onclick="resetDicerSelection()">Show All Tumours</button>
              <button class="btn-action" onclick="exportDicerMirnaCSV()">Export CSV</button>
            </div>
          </div>
          <div id="dicer-svg-plot" class="svg-track" style="margin-bottom:14px;"></div>
          <div class="table-guide">
            <span><strong>Table Key:</strong> <code>Duplex log2 &lt; 0</code> = inversion from normal 5p dominance (+0.475 WT median) to 3p dominance &middot; <code>5p Fraction</code> = global proportion of 5p reads (0&ndash;1) &middot; <code>let-7 Target Z &gt; 0</code> = loss of <em>let-7</em> mRNA silencing in that tumour.</span>
            <span class="meta-note">Click any circle or class label above to filter/jump</span>
          </div>
          <div class="table-wrap">
            <table id="dicer-mir-table">
              <thead>
                <tr>
                  <th>Sample</th><th>Study</th><th data-term="struct_tier">DICER1 Class</th>
                  <th data-term="duplex_5p3p">Duplex log2((5p+1)/(3p+1))</th>
                  <th data-term="frac_5p">5p Fraction</th>
                  <th data-term="let7_target_z">let-7 Target Z</th>
                </tr>
              </thead>
              <tbody></tbody>
            </table>
          </div>
        </div>
      </div>

      <div id="mir-pairs" class="subpanel mir-sub">
        <div class="card">
          <div class="card-head">
            <div>
              <h2>Top Repressive miRNA &times; mRNA Couplings &amp; Enrichr Target Sets</h2>
              <div class="meta-note" style="margin-top:2px;">13,369,752 pairs across N = 9,353 dual tumours &middot; Interactive ranked bargraph &amp; one-click Ma&rsquo;ayan Lab Enrichr gene-set handoff</div>
            </div>
            <div style="display:flex;gap:8px;align-items:center;flex-wrap:wrap;">
              <select id="axes-mir-filter" onchange="renderEnrichrAxesBars()">
                <option value="ALL">Bargraph: Top 12 Repressive Axes</option>
                <option value="200">Family: hsa-miR-200 / miR-141 (3p EMT)</option>
                <option value="205">Family: hsa-miR-205 (Epithelial)</option>
                <option value="OTHER">Other Repressive miRNA Axes</option>
              </select>
              <a href="api/v2/miRBioGenAtlas_gene_sets.gmt" download="miRBioGenAtlas_gene_sets.gmt" class="btn-subtle" style="text-decoration:none;display:inline-flex;align-items:center;height:32px;font-weight:600;">Download .GMT Library</a>
            </div>
          </div>
          <div class="enrichr-toolbar">
            <span><strong>Send Target Gene Set to Enrichr (Ma&rsquo;ayan Lab):</strong> One-click pathway &amp; TF enrichment on derepressed or inversely coupled mRNA targets</span>
            <div style="display:flex;gap:6px;flex-wrap:wrap;">
              <button class="btn-enrichr" onclick="sendPresetToEnrichr('let7')">5p let-7 Targets (10) &#8599;</button>
              <button class="btn-enrichr" onclick="sendPresetToEnrichr('mir200')">3p miR-200 Targets (6) &#8599;</button>
              <button class="btn-enrichr" onclick="sendPresetToEnrichr('topaxes')">Filtered Repressed mRNAs &#8599;</button>
            </div>
          </div>
          <div id="enrichr-axes-bars" class="enrichr-bars"></div>
          <div class="table-guide">
            <span><strong>Reading Guide:</strong> Ranked by strongest inverse expression coupling (<code>Pearson r &lt; 0</code> on <code>log2(RPM+1)</code> vs <code>log2(RSEM+1)</code>) across 9,353 dual-profiled TCGA tumours, capturing canonical RISC-mediated target mRNA destabilisation and lineage switches.</span>
            <span class="meta-note">Click any bar above or <code>&#8597;</code> headers to sort</span>
          </div>
          <div class="table-wrap">
            <table id="top-axes-table">
              <thead>
                <tr>
                  <th>Rank</th><th>Mature miRNA</th><th>Target mRNA</th><th>Tumours (n)</th>
                  <th data-term="pearson_couplings">Pearson r</th><th data-term="pearson_couplings">t-Stat</th>
                </tr>
              </thead>
              <tbody></tbody>
            </table>
          </div>
        </div>
      </div>

      <div id="mir-tdmd" class="subpanel mir-sub">
        <div class="card" style="margin-bottom:16px;">
          <div class="card-head">
            <div>
              <h2>miRNA &rarr; Target mRNA Kinetic Half-Life Decay (Saluki Metabolic Labeling + Lineage/CNA Deconfounding)</h2>
              <div class="meta-note" style="margin-top:2px;">21,324 calibrated human metabolic-labeling half-lives (Agarwal &amp; Kelley, Genome Biol. 2022) + TargetScan v8.0 seed sites across N = 9,353 dual tumours (Eq. F20)</div>
            </div>
            <div style="display:flex;gap:8px;align-items:center;">
              <button class="btn-subtle" onclick="downloadContainerPNG('kinetic-hl-svg','miRBioGenAtlas_Kinetic_mRNA_HalfLife_Decay.png')">Export PNG</button>
              <button class="btn-subtle" onclick="downloadContainerSVG('kinetic-hl-svg','miRBioGenAtlas_Kinetic_mRNA_HalfLife_Decay.svg')">Export SVG</button>
            </div>
          </div>
          <div class="dyn-ctrl-strip">
            <strong style="color:var(--ink);">Live Kinetic Controls:</strong>
            <label>Deconfounding:
              <select id="kin-deconf-mode" onchange="renderKineticDecayPlot()">
                <option value="lineage_cna">Lineage + cis-CNA Deconfounded (Eq. F20)</option>
                <option value="cna_only">cis-CNA Adjusted Only (Uncentered)</option>
                <option value="raw">Raw Unadjusted Pan-Cancer (Confounded)</option>
              </select>
            </label>
            <label>Simulated miRNA Dose:
              <input type="range" class="dyn-range" id="kin-mir-mult" min="0.5" max="2.5" step="0.1" value="1.0" oninput="renderKineticDecayPlot()">
              <span class="dyn-val-pill" id="kin-mir-mult-val">1.0&times;</span>
            </label>
            <label>Panel B X-Axis:
              <select id="kin-b-xaxis" onchange="renderKineticDecayPlot()">
                <option value="sites">Conserved Seed Sites</option>
                <option value="utr">3&prime;UTR Length (log10 nt)</option>
                <option value="ctx">TargetScan Best context++</option>
              </select>
            </label>
          </div>
          <div id="kinetic-hl-svg" class="svg-track" style="margin-bottom:14px;"></div>
          <div class="table-guide">
            <span><strong>Reading Guide:</strong> Regresses out cancer-type lineage intercepts and locus <code>cis-log2CNA</code> slopes (&gamma;<sub>CNA</sub>) across 9,353 tumours (Eq. <code>F20</code>). All 13 conserved 5p/3p seed targets shorten effective half-life <code>t&#8321;/&#8322;</code> under high miRNA expression, whereas rapid-turnover <code>MYC</code> (basal <code>t&#8321;/&#8322; = 1.18 h</code>, <code>k_deg,0 = 0.59/h</code>) and seedless <code>GAPDH</code> (<code>25.09 h</code>) resist destabilization.</span>
          </div>
          <div class="table-wrap">
            <table id="kinetic-table">
              <thead>
                <tr>
                  <th>Benchmark</th><th>Mature miRNA &rarr; Target</th><th data-term="mrna_halflife_kdeg">Basal t&#8321;/&#8322; (h)</th>
                  <th>Conserved Sites</th><th>CNA &gamma; Removed</th><th>Raw r</th>
                  <th data-term="mrna_halflife_kdeg">Deconfounded r</th><th data-term="mrna_halflife_kdeg">Implied High-miR t&#8321;/&#8322;</th>
                  <th>Decay Accel %</th><th>Deconfounded p</th>
                </tr>
              </thead>
              <tbody></tbody>
            </table>
          </div>
        </div>

        <div class="card" style="margin-bottom:16px;">
          <div class="card-head">
            <div>
              <h2>Mature miRNA Degradation: ZSWIM8 &amp; Endogenous Trigger-RNA TDMD Benchmarks</h2>
              <div class="meta-note" style="margin-top:2px;">Target-Directed miRNA Degradation (Shi et al. &amp; Han et al., Science 2020) mapped onto within-hairpin Guide : Passenger (*) ratios across 9,353 tumours (Eq. F21)</div>
            </div>
            <div style="display:flex;gap:8px;align-items:center;">
              <button class="btn-subtle" onclick="downloadContainerPNG('tdmd-zswim8-svg','miRBioGenAtlas_ZSWIM8_TDMD_Benchmarks.png')">Export PNG</button>
              <button class="btn-subtle" onclick="downloadContainerSVG('tdmd-zswim8-svg','miRBioGenAtlas_ZSWIM8_TDMD_Benchmarks.svg')">Export SVG</button>
            </div>
          </div>
          <div class="dyn-ctrl-strip">
            <strong style="color:var(--ink);">Live TDMD View:</strong>
            <label>Metric:
              <select id="tdmd-view-mode" onchange="renderTdmdZswim8Plot()">
                <option value="shift">Guide : Passenger* Depletion Shift (&Delta;log2)</option>
                <option value="corr">Lineage-Deconfounded vs Raw Pearson r</option>
              </select>
            </label>
            <label><input type="checkbox" id="tdmd-show-rescue" checked onchange="renderTdmdZswim8Plot()"> Show 10q22.2 ZSWIM8-Loss Rescue Diamonds</label>
          </div>
          <div id="tdmd-zswim8-svg" class="svg-track" style="margin-bottom:14px;"></div>
          <div class="table-guide">
            <span><strong>Reading Guide:</strong> While <code>DICER1</code> RNase IIIb mutations collapse 5p strands globally across all 192 duplexes, <strong>TDMD</strong> selectively destroys individual guide strands paired to endogenous trigger RNAs (<code>NREP &rarr; miR-29b-3p</code>, <code>CYRANO/OIP5-AS1 &rarr; miR-7-5p</code>, <code>SERPINE1 &rarr; miR-30c-5p</code>, <code>BCL2L11 &rarr; miR-221/222-3p</code>) when <code>10q22.2 ZSWIM8</code> is intact, partially rescuing upon <code>ZSWIM8</code> deletion/LoF (216 coding-mutant TCGA tumours).</span>
          </div>
          <div class="table-wrap">
            <table id="tdmd-table">
              <thead>
                <tr>
                  <th>Benchmark</th><th>Trigger RNA</th><th>Guide Strand</th><th>Passenger (*) Strand</th>
                  <th>Active TDMD Med (n)</th><th>Low-Trigger Med (n)</th>
                  <th data-term="zswim8_tdmd">Guide Shift (&Delta;log2)</th><th>ZSWIM8-Depleted Med</th>
                  <th data-term="zswim8_tdmd">Lineage-Adj r</th><th>Two-Sided p</th>
                </tr>
              </thead>
              <tbody></tbody>
            </table>
          </div>
        </div>

        <div class="card">
          <div class="card-head">
            <div>
              <h2>Human Metabolic-Labeling mRNA Half-Life (t&#8321;/&#8322;) &amp; TargetScan v8.0 3&prime;UTR Seed Catalog (126 Genes)</h2>
              <div class="meta-note" style="margin-top:2px;">Biogenesis machinery, ZSWIM8/CCR4&ndash;NOT decay effectors, TDMD trigger RNAs, and canonical/Top-250 repressed target mRNAs</div>
            </div>
            <div style="display:flex;gap:8px;align-items:center;flex-wrap:wrap;">
              <select id="hl-role-filter" onchange="renderHlCatalogTable()">
                <option value="ALL">Category: All 126 Genes</option>
                <option value="Biogenesis_Machinery">Biogenesis Machinery (15)</option>
                <option value="TDMD_and_RISC_Decay_Effector">ZSWIM8 &amp; RISC Decay Effectors</option>
                <option value="Endogenous_TDMD_Trigger_RNA">Endogenous TDMD Trigger RNAs</option>
                <option value="Canonical_miRNA_Target_or_Control">Canonical Targets &amp; Kinetic Controls</option>
                <option value="Top250_PanCancer_Repressed_Target">Top-250 Repressed Targets</option>
              </select>
              <input type="text" class="ctrl-input" id="hl-q" placeholder="Filter gene or miRNA family..." oninput="renderHlCatalogTable()" style="width:210px;">
              <button class="btn-subtle" onclick="exportHlCatalogCSV()">Export CSV</button>
            </div>
          </div>
          <div class="table-wrap" style="max-height:340px;">
            <table id="hl-cat-table">
              <thead>
                <tr>
                  <th>Gene</th><th>Functional Category</th><th data-term="mrna_halflife_kdeg">Basal t&#8321;/&#8322; (h)</th>
                  <th>k_deg,0 (h&#8315;&sup1;)</th><th>4sU Assays</th><th>3&prime;UTR (nt)</th>
                  <th>Conserved Sites (8mer / 7m8)</th><th>Best context++</th><th>Empirical / Seed miRNA Families</th>
                </tr>
              </thead>
              <tbody></tbody>
            </table>
          </div>
        </div>
      </div>

      <div id="mir-custom" class="subpanel mir-sub">
        <div class="card" style="margin-bottom:16px;">
          <div class="card-head">
            <div>
              <h2>Standalone Small-RNA 5p:3p Cleavage, AGO2-Slicer &amp; ZSWIM8 TDMD Scorer (vs N = 9,578 TCGA Reference)</h2>
              <div class="meta-note" style="margin-top:2px;">Upload or paste your own mature miRNA RPM / count matrix (<code>miRNA_ID &times; Sample_1..N</code>) to separate global RNase IIIb 5p loss from single-hairpin TDMD guide decay</div>
            </div>
            <span class="meta-note" id="user-mirna-summary"></span>
          </div>
          <textarea id="user-mirna-input" class="batch-area" style="min-height:115px;" placeholder="miRNA_ID&#9;Patient_PPB_01&#9;Patient_WT_Control&#10;hsa-let-7a-5p&#9;12&#9;2600&#10;hsa-let-7a-3p&#9;54&#9;62"></textarea>
          <div class="controls" style="margin-top:10px;">
            <button class="btn-action" onclick="runUserMirnaScorer()">Score Small-RNA Matrix</button>
            <label class="btn-subtle" style="height:34px;display:inline-flex;align-items:center;cursor:pointer;font-weight:600;color:var(--accent);border-color:rgba(0,112,155,0.35);">
              Upload miRNA (.tsv / .csv)
              <input type="file" accept=".tsv,.csv,.txt" style="display:none;" onchange="handleMirnaFileSelect(this.files)">
            </label>
            <button class="btn-subtle" style="height:34px;" onclick="loadCustomMirnaDemo('dicer')">Demo: DICER1 IIIb vs WT</button>
            <button class="btn-subtle" style="height:34px;" onclick="loadCustomMirnaDemo('lin28')">Demo: LIN28B Wilms</button>
            <button class="btn-subtle" style="height:34px;" onclick="loadCustomMirnaDemo('tdmd')">Demo: CYRANO/NREP ZSWIM8 TDMD</button>
            <a class="btn-subtle" href="examples/sample_smallrna_rpm.tsv" download style="height:34px;display:inline-flex;align-items:center;text-decoration:none;" title="Download raw sample small-RNA RPM TSV file">&#8681; Sample miRNA .TSV</a>
            <button class="btn-subtle" style="height:34px;" onclick="copyCalculatorPermalink('mirna', this)" title="Copy bookmarkable URL to this interactive small-RNA cleavage &amp; TDMD output">Bookmark Result Link</button>
            <button class="btn-subtle" style="height:34px;" onclick="downloadContainerSVG('user-mirna-svg','miRBioGenAtlas_User_SmallRNA_5p3p.svg')">Export SVG</button>
            <button class="btn-subtle" style="height:34px;" onclick="exportUserMirnaCSV()">Export CSV</button>
          </div>
          <div id="user-mirna-svg" class="svg-track" style="margin-bottom:12px;"></div>
          <div class="table-wrap" style="max-height:280px;">
            <table id="user-mirna-table">
              <thead>
                <tr>
                  <th>Sample</th><th>Duplexes</th><th data-term="duplex_5p3p">Duplex log2(5p:3p)</th>
                  <th>TCGA Percentile (n=9,578)</th><th data-term="frac_5p">5p Frac</th>
                  <th>let-7 RPM</th><th>miR-451a&minus;144</th><th data-term="zswim8_tdmd">TDMD Guide Depletion</th><th>Enzymatic / Turnover Diagnosis</th>
                </tr>
              </thead>
              <tbody></tbody>
            </table>
          </div>
        </div>

        <div class="card">
          <div class="card-head">
            <div>
              <h2>Built-In Standalone Hypergeometric miRNA-Regulon Enrichment (Eq. F19 &middot; 100% Offline)</h2>
              <div class="meta-note" style="margin-top:2px;">Exact log-gamma Fisher/hypergeometric over-representation &amp; Benjamini&ndash;Hochberg FDR across 18 curated 5p/3p target regulons without external API calls</div>
            </div>
            <div style="display:flex;gap:8px;align-items:center;">
              <button class="btn-subtle" onclick="downloadContainerSVG('user-ora-svg','miRBioGenAtlas_Standalone_ORA.svg')">Export SVG</button>
              <button class="btn-subtle" onclick="exportUserOraCSV()">Export CSV</button>
            </div>
          </div>
          <textarea id="user-ora-input" class="batch-area" style="min-height:76px;" placeholder="Paste differentially expressed or mutated human gene symbols (comma, space, or newline separated)..."></textarea>
          <div class="controls" style="margin-top:10px;">
            <button class="btn-action" onclick="runStandaloneOraBrowser()">Run Local ORA</button>
            <button class="btn-subtle" style="height:34px;" onclick="loadOraPreset('let7')">Preset: Derepressed 5p let-7 Targets</button>
            <button class="btn-subtle" style="height:34px;" onclick="loadOraPreset('mir200')">Preset: 3p miR-200 EMT Targets</button>
            <button class="btn-subtle" style="height:34px;" onclick="loadOraPreset('p53hrd')">Preset: miR-34 / 8q24 HRD Signature</button>
            <a class="btn-subtle" href="examples/sample_target_genes.txt" download style="height:34px;display:inline-flex;align-items:center;text-decoration:none;" title="Download sample gene list file">&#8681; Sample Genes .TXT</a>
            <button class="btn-subtle" style="height:34px;" onclick="copyCalculatorPermalink('ora', this)" title="Copy bookmarkable URL to this interactive ORA enrichment output">Bookmark ORA Link</button>
          </div>
          <div id="user-ora-svg" class="svg-track" style="margin-bottom:12px;"></div>
          <div class="table-wrap" style="max-height:280px;">
            <table id="user-ora-table">
              <thead>
                <tr>
                  <th>Regulon / Gene Set</th><th>Overlap (k / K)</th><th data-term="standalone_ora">Odds Ratio</th>
                  <th data-term="standalone_ora">Exact Hypergeom p</th><th data-term="standalone_ora">BH-FDR q</th><th>Matched Genes</th>
                </tr>
              </thead>
              <tbody></tbody>
            </table>
          </div>
        </div>
      </div>
    </section>

    <!-- TAB 4: CLINICAL & BIOLOGY (CONSOLIDATED CLEANLY) -->
    <section id="tab-clinical" class="panel">
      <div class="view-bar">
        <div class="seg-group" style="flex-wrap:wrap;">
          <button class="seg-btn active" onclick="switchSub('clin-sub', 'clin-roc', this)">ClinVar ROC-AUC</button>
          <button class="seg-btn" onclick="switchSub('clin-sub', 'clin-msk', this)">MSK-IMPACT (10,945)</button>
          <button class="seg-btn" onclick="switchSub('clin-sub', 'clin-ped', this)">Pediatric (3,511)</button>
          <button class="seg-btn" onclick="switchSub('clin-sub', 'clin-drug', this); renderPharmacogenomicBars();">Pharmacogenomics (266)</button>
          <button class="seg-btn" onclick="switchSub('clin-sub', 'clin-gtex', this)">Germline &amp; GTEx</button>
          <button class="seg-btn" onclick="switchSub('clin-sub', 'clin-cptac', this)">Proteomics &amp; CRISPR</button>
          <button class="seg-btn" onclick="switchSub('clin-sub', 'clin-surv', this)">Survival &amp; HRD</button>
          <button class="seg-btn" id="seg-clin-mtb" onclick="switchSub('clin-sub', 'clin-mtb', this); runPatientActionability();">Preclinical Multi-Omics</button>
        </div>
        <button class="guide-btn" onclick="openGuideDrawer('clinical')">&#9432; How this works</button>
      </div>

      <div id="clin-roc" class="subpanel clin-sub active">
        <div class="card">
          <div class="card-head">
            <div>
              <h2>ClinVar Pathogenic vs Benign Missense Discrimination</h2>
              <div class="meta-note" style="margin-top:2px;">Non-circular clinical benchmark &middot; Empirical multi-predictor ROC curves &amp; Hanley&ndash;McNeil 95% CIs</div>
            </div>
            <div style="display:flex;gap:8px;align-items:center;flex-wrap:wrap;">
              <select id="roc-sub-sel" onchange="renderClinvarRocPlot()">
                <option value="All15_Missense_AllStars">Subset: All-15 Missense (n = 612)</option>
                <option value="All15_Missense_HighConf_ge2Stars">Subset: High-Confidence &ge;2-Star (n = 384)</option>
                <option value="NonTP53_14Genes_Missense_AllStars">Subset: Non-TP53 14 Genes (n = 222)</option>
                <option value="Core10_Biogenesis_Missense_AllStars">Subset: Core-10 Biogenesis (n = 170)</option>
              </select>
              <button class="btn-subtle" onclick="downloadContainerPNG('clinvar-roc-plot','miRBioGenAtlas_ClinVar_ROC.png')">Export PNG</button>
              <button class="btn-subtle" onclick="downloadContainerSVG('clinvar-roc-plot','miRBioGenAtlas_ClinVar_ROC.svg')">Export SVG</button>
            </div>
          </div>
          <div class="dyn-ctrl-strip">
            <strong style="color:var(--ink);">Live ROC Operating Point:</strong>
            <label>Predictor:
              <select id="roc-pred-focus" onchange="renderClinvarRocPlot()">
                <option value="AlphaMissense">AlphaMissense</option>
                <option value="Joint_Composite">Joint Evo+3D Composite</option>
                <option value="ESM1v_650M">&minus;ESM-1v (650M)</option>
                <option value="ESM2_3B">&minus;ESM-2 (3B)</option>
                <option value="ESM_IF1_3D">&minus;ESM-IF1 (3D Fold)</option>
              </select>
            </label>
            <label>Target Specificity (1&minus;FPR):
              <input type="range" class="dyn-range" id="roc-spec-slider" min="0.50" max="0.99" step="0.01" value="0.95" oninput="renderClinvarRocPlot()">
              <span class="dyn-val-pill" id="roc-spec-val">95%</span>
            </label>
            <span id="roc-live-readout" style="font-family:var(--mono);font-size:11px;color:var(--ink);"></span>
          </div>
          <div id="clinvar-roc-plot" class="svg-track" style="margin-bottom:14px;"></div>
          <div class="table-guide">
            <span><strong>Reading Guide:</strong> Evaluates zero-shot predictors on independent NCBI ClinVar Pathogenic/LP vs Benign/LB missense variants &middot; <strong>ROC-AUC</strong>: <code>0.50</code> = random, <code>1.00</code> = ideal separation [Hanley&ndash;McNeil 95% CI] &middot; <strong>PR-AUC (Base)</strong>: precision-recall area vs pathogenic prevalence baseline.</span>
            <span class="meta-note"><code>1star+</code> restricts to multi-submitter / expert-reviewed stars &ge;1</span>
          </div>
          <div class="table-wrap">
            <table id="clinvar-roc-table">
              <thead>
                <tr>
                  <th>Subset</th><th>Predictor</th><th>Pathogenic</th><th>Benign</th>
                  <th data-term="roc_pr_auc">ROC-AUC (95% CI)</th>
                  <th data-term="roc_pr_auc">PR-AUC (Base)</th>
                  <th data-term="rank_shift_p">Mann&ndash;Whitney p</th>
                </tr>
              </thead>
              <tbody></tbody>
            </table>
          </div>
        </div>
      </div>

      <div id="clin-msk" class="subpanel clin-sub">
        <div class="card" style="margin-bottom:16px;">
          <div class="card-head">
            <h2>MSK-IMPACT (N = 10,945) vs TCGA (N = 10,195) Replication</h2>
            <button class="btn-subtle" onclick="downloadContainerSVG('msk-rep-plot','miRBioGenAtlas_MSK_IMPACT_Replication.svg')">Export SVG</button>
          </div>
          <div id="msk-rep-plot" class="svg-track" style="margin-bottom:14px;"></div>
          <div class="table-guide">
            <span><strong>Reading Guide:</strong> Compares somatic coding mutation prevalence in prospective clinical sequencing (<strong>MSK-IMPACT</strong>, primary + metastatic) against <strong>TCGA</strong> primary tumours &middot; <strong>3D Pocket %</strong> = mutations hitting active-site residues (&le;6 &Aring;).</span>
            <span class="meta-note">Genes absent from earlier MSK-IMPACT bait sets show lower profiled N</span>
          </div>
          <div class="table-wrap">
            <table id="msk-rep-table">
              <thead>
                <tr>
                  <th>Gene</th><th>MSK N</th><th>MSK Mut %</th><th>TCGA Mut %</th>
                  <th data-term="hypermutator">Non-Hypermut %</th><th>Truncating %</th>
                  <th data-term="struct_tier">3D Pocket %</th><th>Primary / Met %</th>
                </tr>
              </thead>
              <tbody></tbody>
            </table>
          </div>
        </div>
        <div class="card">
          <div class="card-head">
            <h2>MSK-IMPACT DICER1 Cancer-Type Breakdown</h2>
            <span class="meta-note">RNase IIIb metal-binding hotspots: E1705, D1709, G1809, D1810, E1813</span>
          </div>
          <div class="table-wrap" style="max-height:300px;">
            <table id="msk-dicer-table">
              <thead>
                <tr><th>Cancer Type</th><th>N</th><th>DICER1 Mut</th><th data-term="struct_tier">RNase IIIb Hotspot</th><th>Truncating</th></tr>
              </thead>
              <tbody></tbody>
            </table>
          </div>
        </div>
      </div>

      <div id="clin-gtex" class="subpanel clin-sub">
        <div class="card" style="margin-bottom:16px;">
          <div class="card-head">
            <h2>Germline Constraint (gnomAD v4), Localisation (HPA) &amp; Tractability</h2>
            <button class="btn-subtle" onclick="downloadContainerSVG('gnomad-scatter-plot','miRBioGenAtlas_gnomAD_Constraint.svg')">Export SVG</button>
          </div>
          <div id="gnomad-scatter-plot" class="svg-track" style="margin-bottom:14px;"></div>
          <div class="table-guide">
            <span><strong>Reading Guide:</strong> <code>LOEUF &lt; 0.35</code> &amp; <code>pLI &ge; 0.90</code> = severe human germline LoF intolerance (&gt;800k exomes/genomes) &middot; <code>Missense Z &ge; 3.09</code> = missense-depleted &middot; <strong>Specificity (&tau;)</strong>: <code>0</code> = ubiquitous housekeeping, <code>1</code> = tissue-restricted (e.g. testis <code>LIN28A/B &gt; 0.97</code>).</span>
            <span class="meta-note">Open Targets <code>Ligandable</code> = small-molecule binding pocket</span>
          </div>
          <div class="table-wrap">
            <table id="gene-ref-table">
              <thead>
                <tr>
                  <th>Gene</th><th data-term="gnomad_pli">pLI</th><th data-term="gnomad_loeuf">LOEUF</th>
                  <th data-term="gnomad_misz">Missense Z</th><th>Compartment</th>
                  <th data-term="gtex_tpm">Median TPM</th><th>Peak Tissue</th>
                  <th data-term="tau_spec">Specificity (&tau;)</th><th data-term="tractability">Tractability</th><th>ClinVar P / Total</th>
                </tr>
              </thead>
              <tbody></tbody>
            </table>
          </div>
        </div>
        <div class="card">
          <div class="card-head">
            <div>
              <h2>GTEx v10 Healthy Adult Expression (54 Tissues)</h2>
              <div class="meta-note" style="margin-top:2px;">Switch between ubiquitous Core-10 enzymes (&tau; &lt; 0.38) and oncofetal LIN28A/B (&tau; &gt; 0.97)</div>
            </div>
            <select id="gtex-gene" onchange="renderGtexBars()"></select>
          </div>
          <div id="gtex-bars" class="table-wrap" style="max-height:360px;"></div>
        </div>
      </div>

      <div id="clin-cptac" class="subpanel clin-sub">
        <div class="card" style="margin-bottom:16px;">
          <div class="card-head">
            <h2>CPTAC Proteogenomics (N = 1,002) &amp; DepMap CRISPR Essentiality (N = 1,208)</h2>
            <button class="btn-subtle" onclick="downloadContainerSVG('cptac-depmap-plot','miRBioGenAtlas_CPTAC_DepMap.svg')">Export SVG</button>
          </div>
          <div id="cptac-depmap-plot" class="svg-track" style="margin-bottom:14px;"></div>
          <div class="table-guide">
            <span><strong>Reading Guide:</strong> <strong>Buffering &Delta;&rho;</strong> = <code>&rho;(CNA,mRNA) &minus; &rho;(CNA,Protein)</code> (&gt;+0.15 indicates post-transcriptional degradation of unbound complex partners) &middot; <strong>Chronos</strong>: <code>0</code> = neutral, <code>&le;&minus;0.5</code> = cell-line dependency, <code>&le;&minus;1.0</code> = pan-essential.</span>
            <span class="meta-note"><span class="leg-item"><i class="dot dot-crimson"></i>Essential</span> vs <span class="leg-item"><i class="dot dot-petrol"></i>Buffered paralog</span></span>
          </div>
          <div class="table-wrap">
            <table id="consortia-table">
              <thead>
                <tr>
                  <th>Gene</th><th>Role</th><th>PDB</th>
                  <th data-term="cptac_rho">CNA&rarr;mRNA &rho;</th><th data-term="cptac_rho">CNA&rarr;Protein &rho;</th>
                  <th data-term="cptac_atten">Buffering &Delta;&rho;</th><th data-term="depmap_chronos">Chronos</th>
                  <th data-term="depmap_chronos">% Dep (&le;&minus;0.5)</th><th>Class</th>
                </tr>
              </thead>
              <tbody></tbody>
            </table>
          </div>
        </div>
        <div class="card">
          <div class="card-head"><h2>CRISPR Collateral Synthetic Lethality &amp; Oncofetal Addiction</h2></div>
          <div class="table-guide">
            <span><strong>Reading Guide:</strong> Negative <strong>&Delta;Chronos</strong> (<code>Median_Altered &minus; Median_Control &lt; 0</code>) indicates stronger CRISPR knockout lethality in the altered cell-line group (e.g. <code>1p34.3 AGO1/3/4</code> loss sensitises cells to <code>AGO2</code> knockout).</span>
          </div>
          <div class="table-wrap">
            <table id="collat-table">
              <thead>
                <tr>
                  <th>Test</th><th>Target</th><th>Hypothesis</th><th>Altered (n, Med)</th><th>Control (n, Med)</th>
                  <th data-term="depmap_chronos">&Delta;Chronos</th><th data-term="rank_shift_p">Two-Sided p</th>
                </tr>
              </thead>
              <tbody></tbody>
            </table>
          </div>
        </div>
      </div>

      <div id="clin-surv" class="subpanel clin-sub">
        <div class="card" style="margin-bottom:16px;">
          <div class="card-head">
            <div>
              <h2>Kaplan&ndash;Meier Survival Curves, Numbers at Risk &amp; Multivariable Breslow Cox Forest Plot</h2>
              <div class="meta-note" style="margin-top:2px;">Exact step survival &amp; Greenwood 95% CIs paired with cancer-type-stratified log-rank &amp; multivariable Cox HRs</div>
            </div>
            <div style="display:flex;gap:8px;align-items:center;flex-wrap:wrap;">
              <select id="km-select" onchange="renderSurvKmAndForestPlot()"></select>
              <button class="btn-subtle" onclick="downloadContainerPNG('surv-km-forest-plot','miRBioGenAtlas_KaplanMeier_Cox.png')">Export PNG</button>
              <button class="btn-subtle" onclick="downloadContainerSVG('surv-km-forest-plot','miRBioGenAtlas_KaplanMeier_Cox.svg')">Export SVG</button>
            </div>
          </div>
          <div class="dyn-ctrl-strip">
            <strong style="color:var(--ink);">Live Survival Scrubber:</strong>
            <label>Time Cursor:
              <input type="range" class="dyn-range" id="km-cursor-t" min="6" max="120" step="2" value="60" oninput="renderSurvKmAndForestPlot()">
              <span class="dyn-val-pill" id="km-cursor-val">60m</span>
            </label>
            <label>Horizon:
              <select id="km-horizon" onchange="renderSurvKmAndForestPlot()">
                <option value="AUTO">Full Follow-Up</option>
                <option value="60">60 Months (5-Yr)</option>
                <option value="36">36 Months (3-Yr)</option>
              </select>
            </label>
            <label><input type="checkbox" id="km-show-ci" checked onchange="renderSurvKmAndForestPlot()"> 95% Greenwood CI</label>
            <label>Forest Sort:
              <select id="surv-forest-sort" onchange="renderSurvKmAndForestPlot()">
                <option value="default">Cohort Order</option>
                <option value="hr">Highest Hazard Ratio</option>
                <option value="p">Strongest p-value</option>
              </select>
            </label>
          </div>
          <div id="surv-km-forest-plot" class="svg-track" style="margin-bottom:14px;"></div>
          <div class="table-guide">
            <span><strong>Reading Guide:</strong> <strong>HR &gt; 1.0</strong> = higher hazard (shorter survival) compared strictly within histological cancer-type strata (<code>OS</code> Overall, <code>DSS</code> Disease-Specific, <code>PFI</code> Progression-Free) &middot; <strong>Multivariable Cox HR</strong> adjusts simultaneously for Age, Sex, AJCC Stage &amp; TMB. Click any benchmark in the forest plot to switch its Kaplan&ndash;Meier curve.</span>
          </div>
          <div class="table-wrap">
            <table id="surv-table">
              <thead>
                <tr>
                  <th>Benchmark</th><th>Cohort</th><th data-term="surv_endpoints">Endpoint</th>
                  <th>Altered</th><th>Control</th>
                  <th data-term="strat_hr">Stratified HR (95% CI)</th><th>Log-Rank p</th>
                  <th data-term="multivar_cox">Multivariable Cox HR</th><th>Cox p</th>
                </tr>
              </thead>
              <tbody></tbody>
            </table>
          </div>
        </div>
        <div class="card">
          <div class="card-head">
            <h2>Homologous Recombination Deficiency (HRD) Across 8q24.3 AGO2 GISTIC2 States &amp; Immune Benchmarks</h2>
            <div style="display:flex;gap:8px;align-items:center;">
              <button class="btn-subtle" onclick="downloadContainerPNG('hrd-gistic-plot','miRBioGenAtlas_AGO2_HRD_BoxPlot.png')">Export PNG</button>
              <button class="btn-subtle" onclick="downloadContainerSVG('hrd-gistic-plot','miRBioGenAtlas_AGO2_HRD_BoxPlot.svg')">Export SVG</button>
            </div>
          </div>
          <div class="dyn-ctrl-strip">
            <strong style="color:var(--ink);">Live HRD Threshold:</strong>
            <label>Clinical Scar Cutoff:
              <input type="range" class="dyn-range" id="hrd-cut-slider" min="15" max="65" step="1" value="42" oninput="renderHrdBoxPlot()">
              <span class="dyn-val-pill" id="hrd-cut-val">&ge;42</span>
            </label>
            <button type="button" class="btn-subtle" style="height:24px;padding:0 8px;font-size:11px;" onclick="document.getElementById('hrd-cut-slider').value=42;renderHrdBoxPlot()">Myriad (&ge;42)</button>
            <button type="button" class="btn-subtle" style="height:24px;padding:0 8px;font-size:11px;" onclick="document.getElementById('hrd-cut-slider').value=33;renderHrdBoxPlot()">Veliparib (&ge;33)</button>
            <label><input type="checkbox" id="hrd-show-jitter" checked onchange="renderHrdBoxPlot()"> Show Sampled Jitter</label>
          </div>
          <div id="hrd-gistic-plot" class="svg-track" style="margin-bottom:14px;"></div>
          <div class="table-guide">
            <span><strong>Reading Guide:</strong> <strong>HRD Score</strong> = <code>LOH + LST + TAI</code> genomic scar sum across 9,899 tumours (<code>&ge;42</code> clinical HRD threshold; focal <code>8q24.3 AGO2 +2</code> co-amplifies with chromosomal instability, median 33 vs 7).</span>
          </div>
          <div class="table-wrap">
            <table id="imm-table">
              <thead>
                <tr>
                  <th>Benchmark</th><th data-term="hrd_score">Metric</th><th>Group A</th><th>Med A</th><th>Group B</th><th>Med B</th>
                  <th data-term="rank_shift_p">Shift</th><th data-term="rank_shift_p">Two-Sided p</th>
                </tr>
              </thead>
              <tbody></tbody>
            </table>
          </div>
        </div>
      </div>

      <div id="clin-ped" class="subpanel clin-sub">
        <div class="card" style="margin-bottom:16px;">
          <div class="card-head">
            <div>
              <h2>Pediatric Oncology Validation Across 6 Cohorts (N = 3,511 Childhood Tumours)</h2>
              <div class="meta-note" style="margin-top:2px;">NCI TARGET (Wilms, Neuroblastoma, Osteosarcoma, Rhabdoid), DKFZ Pediatric Pan-Cancer &amp; European MAPPYACTS</div>
            </div>
            <button class="btn-subtle" onclick="downloadContainerSVG('ped-overview-plot','miRBioGenAtlas_Pediatric_3D_Overview.svg')">Export SVG</button>
          </div>
          <div id="ped-overview-plot" class="svg-track" style="margin-bottom:14px;"></div>
          <div class="table-guide">
            <span><strong>Reading Guide:</strong> Captures childhood nuclear Microprocessor (<code>DROSHA E1147K / D1151G</code>, <code>DGCR8 E518K</code>) and cytoplasmic <code>DICER1</code> hotspots plus chromosome <code>6q16.3 LIN28B</code> copy gains across Wilms&rsquo; tumour and osteosarcoma.</span>
          </div>
          <div class="table-wrap">
            <table id="ped-cohort-table">
              <thead>
                <tr>
                  <th>Study ID</th><th>Pediatric Cohort</th><th>Seq N</th><th>CNA N</th>
                  <th>Core-10 Mut %</th><th>DROSHA/DGCR8</th><th>DICER1</th>
                  <th data-term="struct_tier">3D Pocket (&le;6 &Aring;)</th><th>TP53</th><th>6q16 LIN28B Gain</th>
                </tr>
              </thead>
              <tbody></tbody>
            </table>
          </div>
        </div>
        <div class="card">
          <div class="card-head">
            <div>
              <h2>Pediatric Microprocessor &amp; Biogenesis 3D Structural Variants</h2>
              <div class="meta-note" style="margin-top:2px;">Like somatic DICER1 RNase IIIb hotspots, recurrent pediatric DROSHA (E1147K, D1151G) and DGCR8 (E518K) mutations preserve 3D fold stability (&Delta;logP &gt; &minus;1.5)</div>
            </div>
          </div>
          <div class="table-wrap">
            <table id="ped-var-table">
              <thead>
                <tr>
                  <th>3D</th><th>Gene</th><th>Variant</th><th>Pediatric n</th>
                  <th data-term="clingen_acmg">ClinGen ACMG</th><th data-term="mech_regime">3D Mechanism</th>
                  <th data-term="kpi_pdb">PDB</th><th data-term="dist_na">RNA (&Aring;)</th><th data-term="dist_metal">Metal (&Aring;)</th>
                  <th data-term="alphamissense">AlphaMissense</th><th data-term="esm_if1">ESM-IF1 &Delta;logP</th><th>Histologies</th>
                </tr>
              </thead>
              <tbody></tbody>
            </table>
          </div>
        </div>
      </div>

      <div id="clin-drug" class="subpanel clin-sub">
        <div class="card">
          <div class="card-head">
            <div>
              <h2>Lineage-Deconfounded Small-Molecule Pharmacogenomics (266 Oncology Drugs &middot; 224,202 Curves)</h2>
              <div class="meta-note" style="margin-top:2px;">Broad CCLE / Sanger GDSC dose-response screens matched to 15-gene CNA, mRNA &amp; mutations &middot; Verified by Nutlin-3a&ndash;TP53 positive control (p = 4.4e-30)</div>
            </div>
            <div style="display:flex;gap:8px;align-items:center;flex-wrap:wrap;">
              <select id="pgx-filter" onchange="renderPharmacogenomicBars()">
                <option value="ALL">Biomarker: All Sensitive Hits</option>
                <option value="LIN28">LIN28A/B Oncofetal Reactivation</option>
                <option value="1p34.3">1p34.3 AGO1/3/4 Depletion</option>
                <option value="Core-10">Core-10 Pathogenic Mutants</option>
                <option value="CTRL">Include Nutlin-3a Positive Control</option>
              </select>
              <select id="pgx-compound-sel" onchange="renderPgxBoxPlot(this.value)"></select>
              <label style="font-size:11.5px;display:inline-flex;align-items:center;gap:5px;color:var(--ink-2);"><input type="checkbox" id="pgx-show-dots" checked onchange="renderPgxBoxPlot()"> Cell-Line Dots</label>
              <button class="btn-subtle" onclick="downloadContainerPNG('pgx-box-plot','miRBioGenAtlas_Pharmacogenomics_IC50.png')">Export PNG</button>
              <button class="btn-subtle" onclick="downloadContainerSVG('pgx-box-plot','miRBioGenAtlas_Pharmacogenomics_IC50.svg')">Export SVG</button>
            </div>
          </div>
          <div id="pgx-box-plot" class="svg-track" style="margin-bottom:12px;"></div>
          <div id="pgx-bars-wrap" class="enrichr-bars"></div>
          <div class="table-guide">
            <span><strong>Reading Guide:</strong> <strong>Fold IC50 &lt; 1.0</strong> and <strong>&Delta;AUC &lt; 0</strong> indicate lower required drug concentration (higher sensitivity) in the altered group &middot; <strong>Lineage-Adj p</strong> tests tissue-centered <code>log10(IC50)</code> residuals (Eq. <code>F18</code>) so haematopoietic vs solid or SCLC vs NSCLC lineage differences are removed.</span>
          </div>
          <div class="table-wrap">
            <table id="pgx-table">
              <thead>
                <tr>
                  <th>Biomarker Stratum</th><th>Compound</th><th>Molecular Target</th>
                  <th>Altered (n, Med &mu;M)</th><th>Control (n, Med &mu;M)</th>
                  <th data-term="gdsc_ic50_resid">Fold IC50</th><th data-term="gdsc_ic50_resid">&Delta;AUC</th>
                  <th data-term="rank_shift_p">Raw p</th><th data-term="gdsc_ic50_resid">Lineage-Adj p</th>
                </tr>
              </thead>
              <tbody></tbody>
            </table>
          </div>
        </div>
      </div>

      <div id="clin-mtb" class="subpanel clin-sub">
        <div class="card">
          <div class="card-head">
            <div>
              <h2>Preclinical Multi-Omics &amp; Cell-Line Pharmacogenomic Explorer (Research-Only CCLE/GDSC Screen)</h2>
              <div class="meta-note" style="margin-top:2px;">Non-clinical research hypothesis generator &middot; Integrates coding variants (.VCF/HGVS), focal CNAs, 5p:3p cleavage, HRD, and in vitro 266-compound cell-line IC50 residuals (not for therapeutic decision-making)</div>
            </div>
            <div style="display:flex;gap:8px;align-items:center;flex-wrap:wrap;">
              <button class="btn-subtle" onclick="loadMtbPreset('wilms')">Example 1: DROSHA + LIN28B</button>
              <button class="btn-subtle" onclick="loadMtbPreset('ppb')">Example 2: Two-Hit DICER1</button>
              <button class="btn-subtle" onclick="loadMtbPreset('hgsoc')">Example 3: 8q24/1p34</button>
              <button class="btn-subtle" onclick="copyCalculatorPermalink('preclinical', this)">Bookmark Link</button>
              <button class="btn-subtle" onclick="downloadContainerSVG('mtb-drug-svg','miRBioGenAtlas_Preclinical_MultiOmics.svg')">Export SVG</button>
              <button class="btn-action" onclick="exportMtbJson()">Export JSON</button>
            </div>
          </div>
          <div class="controls" style="margin-bottom:14px;padding:12px;background:var(--canvas);border:1px solid var(--line-soft);border-radius:10px;">
            <input type="text" class="ctrl-input" id="mtb-vars" style="width:290px;" placeholder="Variants (e.g. DROSHA E1147K; DICER1 Q84*, DICER1 E1705K)" oninput="runPatientActionability()">
            <select id="mtb-cna" onchange="runPatientActionability()">
              <option value="NONE">CNA: Diploid / No Focal Driver</option>
              <option value="LIN28B_GAIN">6q16.3 LIN28B Gain (Pediatric Wilms/OS)</option>
              <option value="AGO2_AMP_1P34_DEL">8q24.3 AGO2 +2 Amp + 1p34.3 AGO1/3/4 Co-Del</option>
              <option value="AGO2_AMP">8q24.3 AGO2 +2 Focal Amplification</option>
              <option value="1P34_DEL">1p34.3 AGO1/3/4 Syntenic Co-Deletion</option>
              <option value="DICER1_DEL">14q32.13 DICER1 Deep Deletion (−2)</option>
            </select>
            <label style="font-size:12px;color:var(--ink-2);display:inline-flex;align-items:center;gap:5px;">LIN28 Z:
              <input type="number" step="0.2" id="mtb-lin28z" value="2.8" class="ctrl-input" style="width:74px;" oninput="runPatientActionability()">
            </label>
            <label style="font-size:12px;color:var(--ink-2);display:inline-flex;align-items:center;gap:5px;">5p:3p log2:
              <input type="number" step="0.05" id="mtb-d53" value="0.28" class="ctrl-input" style="width:78px;" oninput="runPatientActionability()">
            </label>
            <label style="font-size:12px;color:var(--ink-2);display:inline-flex;align-items:center;gap:5px;">HRD:
              <input type="number" step="1" id="mtb-hrd" value="12" class="ctrl-input" style="width:68px;" oninput="runPatientActionability()">
            </label>
          </div>
          <div id="mtb-cards-grid" class="eq-grid" style="margin-bottom:14px;"></div>
          <div id="mtb-drug-svg" class="svg-track"></div>
        </div>
      </div>
    </section>

    <!-- TAB 5: FORMULAS (LATEX), PATHWAY, DATASETS, API & GLOSSARY -->
    <section id="tab-docs" class="panel">
      <div class="view-bar">
        <div class="seg-group">
          <button class="seg-btn active" id="seg-eq" onclick="switchSub('doc-sub', 'doc-formulas', this)">Equations (21)</button>
          <button class="seg-btn" id="seg-path" onclick="switchSub('doc-sub', 'doc-pathway', this); renderHarmonizomeGraph();">Pathway &amp; Knowledge Graph</button>
          <button class="seg-btn" id="seg-ds" onclick="switchSub('doc-sub', 'doc-datasets', this)">Datasets (47)</button>
          <button class="seg-btn" id="seg-api" onclick="switchSub('doc-sub', 'doc-api', this); renderApiSnippet();">API, .ipynb &amp; .GMT</button>
          <button class="seg-btn" id="seg-gl" onclick="switchSub('doc-sub', 'doc-glossary', this)">Glossary (55)</button>
        </div>
      </div>

      <div id="doc-formulas" class="subpanel doc-sub active">
        <div class="table-guide" style="margin-bottom:14px;">
          <span><strong>Mathematical Methods &amp; Primary Literature Citations:</strong> All 21 equations powering cohort denominators, GISTIC2 filtering, 3D rotamers, AI language models, 5p:3p enzymology, standalone hypergeometric ORA, kinetic mRNA half-life decay, ZSWIM8 TDMD, proteomics, survival models, ClinGen ACMG calibration, and pharmacogenomics, rendered in KaTeX with clickable DOIs.</span>
          <span class="meta-note">Direct links: <code>#eq=F1</code> &ndash; <code>#eq=F21</code></span>
        </div>
        <div class="controls" style="margin-bottom:16px;">
          <select id="formula-cat" onchange="renderFormulas()">
            <option value="ALL">All 21 Equations</option>
            <option value="Genomics">Genomics &amp; Cohorts</option>
            <option value="3D Structure">3D Structure &amp; Rotamers</option>
            <option value="AI & Biophysics">AI Language Models &amp; Inverse Folding</option>
            <option value="Small-RNA">Small-RNA Enzymology &amp; Couplings</option>
            <option value="Proteomics & Tissue">Tissue Specificity &amp; Proteomics</option>
            <option value="Biostatistics">Biostatistics, ClinGen ACMG &amp; Survival</option>
          </select>
          <input type="text" class="ctrl-input" id="formula-q" placeholder="Filter by equation, author, or journal (e.g. Pejaver, Cox, Grantham, Cheng)..." oninput="renderFormulas()" style="width:320px;">
        </div>
        <div id="formula-cards-wrap" class="eq-grid"></div>
      </div>

      <div id="doc-pathway" class="subpanel doc-sub">
        <div class="card">
          <div class="card-head">
            <div>
              <h2>Canonical miRNA Biogenesis Cascade, Knowledge Graph &amp; Nested Gene Tiers</h2>
              <div class="meta-note" style="margin-top:2px;">Harmonizome-style multi-omics knowledge network linking genes &rarr; enzymatic complexes &rarr; pan-cancer phenotypes</div>
            </div>
            <div style="display:flex;gap:8px;align-items:center;">
              <select id="hz-gene-sel" onchange="renderHarmonizomeGraph()"></select>
              <button class="btn-action" style="height:32px;" onclick="loadPresetMutation(document.getElementById('hz-gene-sel').value, '')">Open in 3D Explorer &rarr;</button>
            </div>
          </div>
          <div class="pathway-steps">
            <div class="p-card">
              <div style="font-size:11px;color:var(--accent);font-weight:600;">1 &middot; Nucleus</div>
              <div style="font-weight:600;margin:3px 0;">Microprocessor</div>
              <div style="font-size:12px;color:var(--ink-2);"><strong>DROSHA</strong> + <strong>DGCR8</strong> crop pri-miRNAs into ~70-nt pre-miRNAs (<code>9ASM</code>).</div>
            </div>
            <div class="p-card">
              <div style="font-size:11px;color:var(--accent);font-weight:600;">2 &middot; Pore</div>
              <div style="font-weight:600;margin:3px 0;">Nuclear Export</div>
              <div style="font-size:12px;color:var(--ink-2);"><strong>XPO5</strong> exports 2-nt 3&prime;-overhang hairpins with RanGTP (<code>3A6P</code>).</div>
            </div>
            <div class="p-card">
              <div style="font-size:11px;color:var(--accent);font-weight:600;">3 &middot; Cytoplasm</div>
              <div style="font-weight:600;margin:3px 0;">5p / 3p Dicing</div>
              <div style="font-size:12px;color:var(--ink-2);"><strong>DICER1</strong> + <strong>TARBP2 / PRKRA</strong> cleave 5p (IIIb) &amp; 3p (IIIa) strands (<code>7XW2</code>).</div>
            </div>
            <div class="p-card">
              <div style="font-size:11px;color:var(--accent);font-weight:600;">4 &middot; RISC</div>
              <div style="font-weight:600;margin:3px 0;">Argonaute Slicing</div>
              <div style="font-size:12px;color:var(--ink-2);"><strong>AGO2</strong> (8q24.3 Slicer) &amp; 1p34.3 <strong>AGO1/3/4</strong> guide target silencing (<code>4W5N</code>).</div>
            </div>
            <div class="p-card">
              <div style="font-size:11px;color:var(--accent);font-weight:600;">5 &middot; Regulation</div>
              <div style="font-weight:600;margin:3px 0;">Let-7 &amp; Accessories</div>
              <div style="font-size:12px;color:var(--ink-2);"><strong>LIN28A/B</strong> block <em>let-7</em>; <strong>SMAD2/4</strong> &amp; <strong>TP53</strong> modulate pri-miRNAs.</div>
            </div>
          </div>

          <div class="hz-grid">
            <div class="hz-card" style="background:#ffffff;">
              <div style="display:flex;justify-content:space-between;align-items:baseline;margin-bottom:6px;">
                <strong style="font-size:13px;">Interactive Pathway-to-Phenotype Knowledge Graph</strong>
                <span class="meta-note">Click any gene node to inspect standardized multi-omics profile</span>
              </div>
              <div id="hz-network-svg"></div>
            </div>
            <div class="hz-card" id="hz-gene-card"></div>
          </div>

          <div class="table-wrap" style="margin-bottom:16px;">
            <table>
              <thead><tr><th>Tier</th><th>Genes</th><th>Included Symbols</th><th>Scope</th></tr></thead>
              <tbody>
                <tr><td><strong>Core-10</strong></td><td>10</td><td><code>DROSHA, DGCR8, XPO5, DICER1, TARBP2, PRKRA, AGO1–4</code></td><td>Dedicated maturation &amp; RISC machinery (collapses 1p34.3).</td></tr>
                <tr><td><strong>Extended-12</strong></td><td>12</td><td>Core-10 + <code>LIN28A, LIN28B</code></td><td>Adds direct oncofetal <em>let-7</em> blockade.</td></tr>
                <tr><td><strong>Panel-14</strong></td><td>14</td><td>Extended-12 + <code>SMAD2, SMAD4</code></td><td>Adds 18q21.1 SMAD Microprocessor cofactors.</td></tr>
                <tr><td><strong>All-15</strong></td><td>15</td><td>Panel-14 + <code>TP53</code></td><td>Gene/3D comparison only (excluded from pathway union).</td></tr>
              </tbody>
            </table>
          </div>

          <h3 style="font-size:13.5px;margin:16px 0 8px;">Excluded Pleiotropic / Downstream Candidates</h3>
          <div class="table-wrap">
            <table id="excluded-cands-table">
              <thead><tr><th>Gene</th><th>Locus</th><th>Function</th><th>Exclusion Rationale</th></tr></thead>
              <tbody></tbody>
            </table>
          </div>
        </div>
      </div>

      <div id="doc-datasets" class="subpanel doc-sub">
        <div class="card" style="margin-bottom:16px;">
          <div class="card-head">
            <h2>12 Integrated Public Consortia</h2>
            <span class="meta-note">47 SHA-256-verified raw archives</span>
          </div>
          <div class="table-wrap">
            <table id="consortia-sources-table">
              <thead><tr><th>Consortium</th><th>Scale</th><th>Layers</th><th>Join Key</th></tr></thead>
              <tbody></tbody>
            </table>
          </div>
        </div>
        <div class="card">
          <div class="card-head">
            <h2>44 Derived CSV / CSV.GZ Datasets</h2>
            <input type="text" class="ctrl-input" id="ds-q" placeholder="Filter datasets..." oninput="renderDatasetsCatalogue()" style="width:220px;">
          </div>
          <div class="table-wrap">
            <table id="datasets-cat-table">
              <thead><tr><th>File (<code>data/</code>)</th><th>Rows &times; Cols</th><th>Size</th><th>Key</th><th>Description</th></tr></thead>
              <tbody></tbody>
            </table>
          </div>
        </div>
      </div>

      <div id="doc-api" class="subpanel doc-sub">
        <div class="card" style="margin-bottom:16px;">
          <div class="card-head">
            <div>
              <h2>Static JSON REST API (<code>/api/v2/</code>), Executable Jupyter Notebook &amp; Enrichr <code>.GMT</code></h2>
              <div class="meta-note" style="margin-top:2px;">CORS-open static JSON &amp; GMT endpoints on GitHub Pages plus one-click Appyter-style <code>.ipynb</code> workflow export</div>
            </div>
            <div style="display:flex;gap:8px;align-items:center;flex-wrap:wrap;">
              <select id="api-gene-sel" onchange="renderApiSnippet()"></select>
              <button class="btn-subtle" style="height:34px;font-weight:600;color:var(--accent);border-color:rgba(0,112,155,0.35);" onclick="downloadAnalysisNotebook('gene')">Download Notebook (.ipynb)</button>
              <a id="api-open-link" href="api/v2/genes/DICER1.json" target="_blank" rel="noopener" class="btn-action" style="text-decoration:none;display:inline-flex;align-items:center;height:34px;">Open Gene JSON &#8599;</a>
            </div>
          </div>
          <div class="table-wrap" style="margin-bottom:16px;">
            <table>
              <thead><tr><th>Endpoint</th><th>Scope</th><th>Action</th></tr></thead>
              <tbody>
                <tr><td><code>api/v2/index.json</code></td><td>Atlas manifest, version, DOI, assemblies &amp; endpoint index</td><td><a href="api/v2/index.json" target="_blank" rel="noopener" style="color:var(--accent);text-decoration:none;font-weight:600;">Open JSON &#8599;</a></td></tr>
                <tr><td><code>api/v2/panel.json</code></td><td>All 15 biogenesis proteins with gnomAD v4, GTEx v10, CPTAC, DepMap &amp; PDB metadata</td><td><a href="api/v2/panel.json" target="_blank" rel="noopener" style="color:var(--accent);text-decoration:none;font-weight:600;">Open JSON &#8599;</a></td></tr>
                <tr><td><code>api/v2/pancancer.json</code></td><td>480 gene &times; study alteration frequencies, 32-study pathway burden &amp; sample denominators</td><td><a href="api/v2/pancancer.json" target="_blank" rel="noopener" style="color:var(--accent);text-decoration:none;font-weight:600;">Open JSON &#8599;</a></td></tr>
                <tr><td><code>api/v2/pediatric_and_drugs.json</code></td><td>6 childhood cancer cohorts (N = 3,511), pediatric 3D variants &amp; 266-drug GDSC/CCLE benchmarks</td><td><a href="api/v2/pediatric_and_drugs.json" target="_blank" rel="noopener" style="color:var(--accent);text-decoration:none;font-weight:600;">Open JSON &#8599;</a></td></tr>
                <tr><td><code>api/v2/kinetic_decay_and_tdmd.json</code></td><td>21,324 calibrated mRNA half-lives, 15 kinetic decay benchmarks &amp; 8 ZSWIM8 TDMD benchmarks</td><td><a href="api/v2/kinetic_decay_and_tdmd.json" target="_blank" rel="noopener" style="color:var(--accent);text-decoration:none;font-weight:600;">Open JSON &#8599;</a></td></tr>
                <tr><td><code>api/v2/miRBioGenAtlas_gene_sets.gmt</code></td><td>Enrichr / GSEA Gene Matrix Transposed (<code>.gmt</code>) library of pathway tiers &amp; 5p/3p target sets</td><td><a href="api/v2/miRBioGenAtlas_gene_sets.gmt" download="miRBioGenAtlas_gene_sets.gmt" style="color:var(--accent);text-decoration:none;font-weight:600;">Download .GMT &darr;</a></td></tr>
                <tr><td><code id="api-gene-path">api/v2/genes/DICER1.json</code></td><td>Per-gene GRCh38/GRCh37 CDS exons, TCGA somatic variants, ClinVar P/LP &amp; residue 3D constraint track</td><td><a id="api-gene-row-link" href="api/v2/genes/DICER1.json" target="_blank" rel="noopener" style="color:var(--accent);text-decoration:none;font-weight:600;">Open JSON &#8599;</a></td></tr>
              </tbody>
            </table>
          </div>
          <div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:6px;">
            <strong style="font-size:13px;">Programmatic Quick-Start (curl, Python &amp; Local CLI)</strong>
            <button class="btn-subtle" id="btn-copy-api" onclick="copyApiCode()">Copy Snippet</button>
          </div>
          <pre id="api-code-box" style="margin:0;padding:14px 16px;background:#111315;color:#e8eaed;border-radius:10px;font-family:var(--mono);font-size:12px;line-height:1.55;overflow-x:auto;"></pre>
        </div>
      </div>

      <div id="doc-glossary" class="subpanel doc-sub">
        <div class="table-guide" style="margin-bottom:14px;">
          <span><strong>Interactive Term Glossary:</strong> Every dotted metric header across the portal links to these 55 definitions, biological thresholds, LaTeX equations, and primary literature citations.</span>
        </div>
        <div class="controls" style="margin-bottom:16px;">
          <input type="text" class="ctrl-input" id="gloss-q" placeholder="Filter glossary terms (e.g. LOEUF, GISTIC2, ESM-IF1, Chronos, HRD)..." oninput="renderGlossaryCards()" style="width:360px;">
          <span class="meta-note" id="gloss-count"></span>
        </div>
        <div id="glossary-cards-wrap" class="eq-grid"></div>
      </div>
    </section>

  </div>
</main>

<!-- Instant Dynamic SVG Plot Tooltip & Interactive Lightbox Modal -->
<div id="dyn-plot-tip" class="no-print" role="tooltip"></div>
<div id="plot-lightbox-modal" class="lightbox-backdrop no-print" onclick="if(event.target===this)closePlotLightbox()">
  <div class="lightbox-card">
    <div style="display:flex;justify-content:space-between;align-items:center;gap:12px;margin-bottom:12px;">
      <div>
        <strong id="lightbox-title" style="font-size:14px;">Interactive Plot Inspector</strong>
        <span class="meta-note" style="margin-left:10px;">Shift + Scroll to zoom &middot; Drag to pan &middot; Hover any point/bar for values</span>
      </div>
      <div style="display:flex;gap:6px;align-items:center;">
        <button class="btn-subtle" onclick="zoomSvgBox('lightbox-svg-stage', 1.35)">Zoom +</button>
        <button class="btn-subtle" onclick="zoomSvgBox('lightbox-svg-stage', 0.74)">Zoom &minus;</button>
        <button class="btn-subtle" onclick="resetSvgZoom('lightbox-svg-stage')">Reset 1:1</button>
        <button class="btn-subtle" onclick="downloadContainerPNG('lightbox-svg-stage','miRBioGenAtlas_Expanded_Plot.png')">PNG 2&times;</button>
        <button class="btn-subtle" onclick="downloadContainerSVG('lightbox-svg-stage','miRBioGenAtlas_Expanded_Plot.svg')">SVG</button>
        <button class="btn-action" onclick="closePlotLightbox()">Close &times;</button>
      </div>
    </div>
    <div id="lightbox-svg-stage" class="svg-track" style="padding:8px;border:1px solid var(--line-soft);border-radius:10px;"></div>
  </div>
</div>

<!-- Light Floating KaTeX Popover -->
<div id="term-popover" class="popover" role="dialog" aria-live="polite">
  <div style="display:flex;justify-content:space-between;align-items:flex-start;">
    <span class="pop-cat" id="tp-cat"></span>
    <button onclick="hideTermPopover(true)" style="border:none;background:none;color:var(--ink-3);cursor:pointer;font-size:15px;line-height:1;">&times;</button>
  </div>
  <div class="pop-title" id="tp-title"></div>
  <div class="pop-desc" id="tp-meaning"></div>
  <div class="pop-math" id="tp-math"></div>
  <div id="tp-vars" class="eq-vars" style="margin-top:0;margin-bottom:8px;"></div>
  <div class="pop-thresh" id="tp-thresh"></div>
  <div class="pop-cite" id="tp-cite"></div>
</div>

<!-- Contextual Right Slide-Over Guide Drawer -->
<div id="drawer-backdrop" class="drawer-backdrop" onclick="closeGuideDrawer()"></div>
<aside id="guide-drawer" class="drawer" aria-label="Section guide">
  <div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:14px;">
    <span class="pop-cat">View Guide</span>
    <button class="btn-subtle" onclick="closeGuideDrawer()">Close</button>
  </div>
  <h3 id="gd-title" style="margin:0 0 4px;font-size:17px;"></h3>
  <p id="gd-sub" style="margin:0 0 14px;font-size:12.5px;color:var(--ink-2);"></p>
  <div id="gd-math" class="eq-math-box" style="margin-bottom:8px;"></div>
  <div id="gd-vars" class="eq-vars" style="margin-top:0;margin-bottom:16px;"></div>
  <ul id="gd-points" style="padding-left:18px;margin:0 0 20px;color:var(--ink-2);font-size:13px;line-height:1.6;"></ul>
  <button class="btn-action" style="width:100%;" onclick="closeGuideDrawer();openFormulaTab();">Browse All 19 LaTeX Equations &rarr;</button>
</aside>

<!-- Clean Home-Page About, Authors, Citation & Access Section -->
<section id="about-atlas" class="about-section">
  <div class="wrap">
    <div class="about-grid">
      <div>
        <div style="font-family:var(--mono);font-size:11px;color:var(--accent);font-weight:600;text-transform:uppercase;letter-spacing:0.05em;margin-bottom:4px;">About the Resource</div>
        <h2 style="margin:0 0 8px;font-size:18px;font-weight:650;letter-spacing:-0.02em;">miRBioGenAtlas (v2.0.2)</h2>
        <p style="margin:0;color:var(--ink-2);font-size:13px;line-height:1.58;">
          <strong>miRBioGenAtlas</strong> is an open-access, multi-consortium reference of the human microRNA biogenesis machinery integrating somatic coding mutations, chromosome-arm-deconfounded copy-number alterations, 213,940-variant 3D structural and language-model saturation scores, endogenous mature <code>5p:3p</code> small-RNA readouts, pediatric oncogenomics, and 266-drug pharmacogenomics across 24,651 sequenced human tumours. All 3D side-chain modelling and queries execute locally in your browser with zero tracking or data upload.
        </p>

        <div class="pillars-row">
          <div class="pillar-tile">
            <div style="font-weight:600;font-size:12.5px;margin-bottom:2px;">Reproducible by Design</div>
            <div style="font-size:11.5px;color:var(--ink-2);">Built deterministically from 47 SHA-256-verified raw snapshots with 8 automated integrity tests.</div>
          </div>
          <div class="pillar-tile">
            <div style="font-weight:600;font-size:12.5px;margin-bottom:2px;">Open Dual Licensing</div>
            <div style="font-size:11.5px;color:var(--ink-2);">Derived tables &amp; figures: <strong>CC BY 4.0</strong> · Pipeline, CLI &amp; 3D web explorer: <strong>MIT License</strong>.</div>
          </div>
          <div class="pillar-tile">
            <div style="font-weight:600;font-size:12.5px;margin-bottom:2px;">Instant CLI &amp; Bulk Data</div>
            <div style="font-size:11.5px;color:var(--ink-2);">44 CSV/CSV.GZ tables plus offline Python CLI: <code>query_variant.py DICER1 E1705K</code>.</div>
          </div>
        </div>
      </div>

      <div class="cite-box" style="display:flex;flex-direction:column;justify-content:space-between;gap:12px;">
        <div>
          <div style="display:flex;justify-content:space-between;align-items:center;gap:8px;margin-bottom:6px;">
            <strong style="color:var(--ink);font-size:13px;">How to Cite &amp; Data Access</strong>
            <div style="display:flex;gap:6px;">
              <button class="btn-subtle" id="btn-copy-cite" onclick="copyCitationText('text')">Copy Citation</button>
              <button class="btn-subtle" id="btn-copy-bib" onclick="copyCitationText('bibtex')">Copy BibTeX</button>
            </div>
          </div>
          <div style="background:#ffffff;border:1px solid var(--line-soft);border-radius:8px;padding:10px 12px;font-size:12px;line-height:1.5;color:var(--ink);">
            Gayam, P. K. R., Earny, V. A., Aranjani, J. M. &amp; Mahammad, F. S. <em>miRBioGenAtlas: Pan-cancer alteration landscape of the miRNA biogenesis machinery across 32 TCGA cancer studies</em> (v2.0.2). <strong>Zenodo</strong> <a href="https://doi.org/10.5281/zenodo.24455067" target="_blank" rel="noopener" style="color:var(--accent);text-decoration:none;">https://doi.org/10.5281/zenodo.24455067</a> (2026).
          </div>
        </div>

        <div style="display:flex;flex-wrap:wrap;gap:8px;align-items:center;justify-content:space-between;">
          <div style="display:flex;gap:8px;flex-wrap:wrap;">
            <a href="https://doi.org/10.5281/zenodo.24455067" target="_blank" rel="noopener" class="btn-action" style="text-decoration:none;display:inline-flex;align-items:center;height:31px;font-size:12px;">Download Zenodo Deposit (44 MB)</a>
            <a href="https://github.com/siddugayam/miRBioGenAtlas" target="_blank" rel="noopener" class="btn-subtle" style="text-decoration:none;display:inline-flex;align-items:center;height:31px;">GitHub &amp; CLI</a>
          </div>
          <span style="font-family:var(--mono);font-size:11px;color:var(--ink-3);">Concept DOI: 10.5281/zenodo.24337286</span>
        </div>
      </div>
    </div>

    <!-- Authors & Affiliations -->
    <div style="margin-bottom:8px;display:flex;justify-content:space-between;align-items:baseline;flex-wrap:wrap;gap:8px;">
      <div style="font-size:13px;font-weight:600;color:var(--ink);">Authors &amp; Institutional Affiliations — Manipal Academy of Higher Education (MAHE), Manipal, India</div>
      <a href="mailto:fayaz.shaik@manipal.edu" style="font-size:12px;color:var(--accent);text-decoration:none;">Correspondence: fayaz.shaik@manipal.edu</a>
    </div>

    <div class="authors-grid">
      <div class="author-card">
        <div>
          <div style="font-weight:600;font-size:13px;color:var(--ink);">Gayam Prasanna Kumar Reddy</div>
          <div style="font-size:11.5px;color:var(--ink-2);margin-top:3px;">Dept. of Pharmaceutical Biotechnology, Manipal College of Pharmaceutical Sciences (MCOPS), MAHE</div>
        </div>
        <a class="orcid-link" href="https://orcid.org/0000-0001-5032-364X" target="_blank" rel="noopener">ORCID &middot; 0000-0001-5032-364X</a>
      </div>

      <div class="author-card">
        <div>
          <div style="font-weight:600;font-size:13px;color:var(--ink);">Venkat Abhiram Earny</div>
          <div style="font-size:11.5px;color:var(--ink-2);margin-top:3px;">Dept. of Microbiology, Kasturba Medical College (KMC), MAHE</div>
        </div>
        <a class="orcid-link" href="https://orcid.org/0009-0008-6926-553X" target="_blank" rel="noopener">ORCID &middot; 0009-0008-6926-553X</a>
      </div>

      <div class="author-card">
        <div>
          <div style="font-weight:600;font-size:13px;color:var(--ink);">Jesil Mathew Aranjani</div>
          <div style="font-size:11.5px;color:var(--ink-2);margin-top:3px;">Dept. of Pharmaceutical Biotechnology, Manipal College of Pharmaceutical Sciences (MCOPS), MAHE</div>
        </div>
        <a class="orcid-link" href="https://orcid.org/0000-0002-7666-3252" target="_blank" rel="noopener">ORCID &middot; 0000-0002-7666-3252</a>
      </div>

      <div class="author-card">
        <div>
          <div style="display:flex;justify-content:space-between;align-items:center;gap:6px;">
            <span style="font-weight:600;font-size:13px;color:var(--ink);">Fayaz Shaik Mahammad*</span>
            <span class="ver-pill" style="color:var(--accent);background:var(--accent-soft);">Corresponding</span>
          </div>
          <div style="font-size:11.5px;color:var(--ink-2);margin-top:3px;">Manipal Institute of Technology (MIT), MAHE, Manipal 576104, Karnataka, India</div>
        </div>
        <a class="orcid-link" href="https://orcid.org/0000-0002-1212-7952" target="_blank" rel="noopener">ORCID &middot; 0000-0002-1212-7952</a>
      </div>
    </div>

    <div style="font-size:11.5px;color:var(--ink-3);line-height:1.5;">
      <strong>Consortium Attribution &amp; Research Disclaimer:</strong> Harmonises public open-access data from TCGA PanCancer Atlas / NCI GDC, cBioPortal, MSK-IMPACT, RCSB PDB, AlphaFold DB, AlphaMissense, Meta ESM, NCBI ClinVar, gnomAD v4, GTEx v10, Human Protein Atlas, CPTAC, Broad DepMap, and Open Targets. Provided strictly for scientific research and educational use; not intended for direct clinical diagnostic decision-making without validated laboratory confirmation.
    </div>
  </div>
</section>

<footer>
  <div class="wrap" style="display:flex;justify-content:space-between;flex-wrap:wrap;gap:10px;">
    <span>&copy; 2026 miRBioGenAtlas Authors &middot; Manipal Academy of Higher Education (MAHE), Manipal, India</span>
    <span><a href="https://doi.org/10.5281/zenodo.24455067" target="_blank" rel="noopener" style="color:var(--accent);text-decoration:none;">DOI: 10.5281/zenodo.24455067</a> &middot; <a href="https://github.com/siddugayam/miRBioGenAtlas" target="_blank" rel="noopener" style="color:var(--accent);text-decoration:none;">GitHub</a> &middot; CC BY 4.0 / MIT</span>
  </div>
</footer>

<script>
window.SAT_CACHE = window.SAT_CACHE || {{}};
window.STRUCT3D_CACHE = window.STRUCT3D_CACHE || {{}};
window.RCSB_CACHE = window.RCSB_CACHE || {{}};
const ATLAS = {data_json};
const LOW_N = new Set(["ACC","CHOL","DLBC","KICH","MESO","UCS","UVM"]);
const GENE_SET = new Set(ATLAS.panel.map(p => p.geneSymbol));

function renderLatex(tex, el, displayMode) {{
  if (!el) return;
  if (!tex) {{ el.style.display = 'none'; return; }}
  el.style.display = '';
  if (typeof katex !== 'undefined') {{
    try {{
      katex.render(tex, el, {{ displayMode: !!displayMode, throwOnError: false }});
      return;
    }} catch (e) {{}}
  }}
  el.textContent = tex;
}}

const AA_PROPS = {{
  A: {{three:'ALA', name:'Alanine', cls:'Aliphatic nonpolar', q:0.0, vol:88.6, kd:1.8, hd:0, ha:0, arom:0, metal:0}},
  R: {{three:'ARG', name:'Arginine', cls:'Basic (+)', q:1.0, vol:173.4, kd:-4.5, hd:5, ha:0, arom:0, metal:0}},
  N: {{three:'ASN', name:'Asparagine', cls:'Polar amide', q:0.0, vol:114.1, kd:-3.5, hd:2, ha:1, arom:0, metal:1}},
  D: {{three:'ASP', name:'Aspartate', cls:'Acidic (-)', q:-1.0, vol:111.1, kd:-3.5, hd:0, ha:2, arom:0, metal:1}},
  C: {{three:'CYS', name:'Cysteine', cls:'Thiol', q:0.0, vol:108.5, kd:2.5, hd:1, ha:1, arom:0, metal:1}},
  Q: {{three:'GLN', name:'Glutamine', cls:'Polar amide', q:0.0, vol:143.8, kd:-3.5, hd:2, ha:1, arom:0, metal:1}},
  E: {{three:'GLU', name:'Glutamate', cls:'Acidic (-)', q:-1.0, vol:138.4, kd:-3.5, hd:0, ha:2, arom:0, metal:1}},
  G: {{three:'GLY', name:'Glycine', cls:'Achiral', q:0.0, vol:60.1, kd:-0.4, hd:0, ha:0, arom:0, metal:0}},
  H: {{three:'HIS', name:'Histidine', cls:'Imidazole', q:0.1, vol:153.2, kd:-3.2, hd:1, ha:1, arom:1, metal:1}},
  I: {{three:'ILE', name:'Isoleucine', cls:'Hydrophobic', q:0.0, vol:166.7, kd:4.5, hd:0, ha:0, arom:0, metal:0}},
  L: {{three:'LEU', name:'Leucine', cls:'Hydrophobic', q:0.0, vol:166.7, kd:3.8, hd:0, ha:0, arom:0, metal:0}},
  K: {{three:'LYS', name:'Lysine', cls:'Basic (+)', q:1.0, vol:168.6, kd:-3.9, hd:3, ha:0, arom:0, metal:0}},
  M: {{three:'MET', name:'Methionine', cls:'Thioether', q:0.0, vol:162.9, kd:1.9, hd:0, ha:1, arom:0, metal:0}},
  F: {{three:'PHE', name:'Phenylalanine', cls:'Aromatic', q:0.0, vol:189.9, kd:2.8, hd:0, ha:0, arom:1, metal:0}},
  P: {{three:'PRO', name:'Proline', cls:'Cyclic rigid', q:0.0, vol:112.7, kd:-1.6, hd:0, ha:0, arom:0, metal:0}},
  S: {{three:'SER', name:'Serine', cls:'Polar OH', q:0.0, vol:89.0, kd:-0.8, hd:1, ha:1, arom:0, metal:0}},
  T: {{three:'THR', name:'Threonine', cls:'Polar OH', q:0.0, vol:116.1, kd:-0.7, hd:1, ha:1, arom:0, metal:0}},
  W: {{three:'TRP', name:'Tryptophan', cls:'Indole aromatic', q:0.0, vol:227.8, kd:-0.9, hd:1, ha:0, arom:1, metal:0}},
  Y: {{three:'TYR', name:'Tyrosine', cls:'Phenolic aromatic', q:0.0, vol:193.6, kd:-1.3, hd:1, ha:1, arom:1, metal:0}},
  V: {{three:'VAL', name:'Valine', cls:'Hydrophobic', q:0.0, vol:140.0, kd:4.2, hd:0, ha:0, arom:0, metal:0}}
}};

const THREE_TO_ONE = {{}};
Object.entries(AA_PROPS).forEach(([one, info]) => {{ THREE_TO_ONE[info.three] = one; }});

const GRANTHAM_CPV = {{
  S:[1.42,9.2,32], R:[0.65,10.5,124], L:[0.00,4.9,111], P:[0.39,8.0,32.5], T:[0.71,8.6,61],
  A:[0.00,8.1,31], V:[0.00,5.9,84], G:[0.74,9.0,3], I:[0.00,5.2,111], F:[0.00,5.2,132],
  Y:[0.20,6.2,136], C:[2.75,5.5,55], H:[0.58,10.4,96], Q:[0.89,10.5,85], N:[1.33,11.6,56],
  K:[0.33,11.3,119], D:[1.38,13.0,54], E:[0.92,12.3,83], M:[0.00,5.7,105], W:[0.13,5.4,170]
}};
function granthamDist(a, b) {{
  if (a === b || !GRANTHAM_CPV[a] || !GRANTHAM_CPV[b]) return 0;
  const [ca, pa, va] = GRANTHAM_CPV[a], [cb, pb, vb] = GRANTHAM_CPV[b];
  return Math.round(50.723 * Math.sqrt(1.833*(ca-cb)*(ca-cb) + 0.1018*(pa-pb)*(pa-pb) + 0.000399*(va-vb)*(va-vb)));
}}

function tagDot(cls, label) {{
  return `<span class="tag"><i class="dot ${{cls}}"></i>${{label}}</span>`;
}}

const PROTEIN_DOMAINS = {{
  DROSHA: [
    [1, 215, 'P-rich', '#64748b'], [216, 390, 'RS-rich', '#0284c7'],
    [391, 875, 'CED Central', '#0d9488'], [876, 1056, 'RNase IIIa', '#d97706'],
    [1107, 1233, 'RNase IIIb', '#c5221f'], [1260, 1334, 'dsRBD', '#4f46e5']
  ],
  DGCR8: [
    [276, 498, 'Rhed Heme-Dimer', '#0d9488'], [511, 576, 'dsRBD 1', '#00709b'],
    [620, 684, 'dsRBD 2', '#4f46e5'], [700, 750, 'CTT', '#d97706']
  ],
  XPO5: [
    [26, 106, 'IBN-N', '#00709b'], [120, 1190, 'HEAT Solenoid', '#0d9488']
  ],
  DICER1: [
    [51, 227, 'Helicase N', '#0284c7'], [235, 428, 'HEL2i', '#0d9488'],
    [433, 602, 'Helicase C', '#00709b'], [630, 722, 'DUF283', '#64748b'],
    [752, 890, 'Platform', '#6366f1'], [895, 1042, 'PAZ', '#4f46e5'],
    [1276, 1403, 'RNase IIIa', '#d97706'], [1666, 1824, 'RNase IIIb', '#c5221f'],
    [1849, 1914, 'dsRBD', '#0f766e']
  ],
  TARBP2: [
    [30, 96, 'dsRBD 1', '#00709b'], [159, 226, 'dsRBD 2', '#4f46e5'], [298, 365, 'Medipal / Dicer-BD', '#0d9488']
  ],
  PRKRA: [
    [35, 99, 'dsRBD 1', '#00709b'], [127, 192, 'dsRBD 2', '#4f46e5'], [245, 311, 'Medipal', '#d97706']
  ],
  AGO1: [[25, 165, 'N-term', '#64748b'], [225, 367, 'PAZ', '#4f46e5'], [430, 572, 'MID', '#0d9488'], [578, 820, 'PIWI', '#c5221f']],
  AGO2: [[28, 167, 'N-term', '#64748b'], [227, 369, 'PAZ', '#4f46e5'], [432, 574, 'MID', '#0d9488'], [580, 822, 'PIWI Slicer', '#c5221f']],
  AGO3: [[28, 168, 'N-term', '#64748b'], [228, 370, 'PAZ', '#4f46e5'], [433, 575, 'MID', '#0d9488'], [581, 823, 'PIWI', '#c5221f']],
  AGO4: [[24, 164, 'N-term', '#64748b'], [222, 365, 'PAZ', '#4f46e5'], [428, 573, 'MID', '#0d9488'], [579, 824, 'PIWI', '#00709b']],
  LIN28A: [[39, 112, 'CSD Cold-Shock', '#00709b'], [137, 178, 'CCHC Zn-Knuckles', '#c5221f']],
  LIN28B: [[29, 102, 'CSD Cold-Shock', '#00709b'], [127, 168, 'CCHC Zn-Knuckles', '#c5221f']],
  SMAD2: [[14, 176, 'MH1 DNA-BD', '#00709b'], [177, 271, 'Linker', '#94a3b8'], [272, 467, 'MH2 Interface', '#c5221f']],
  SMAD4: [[18, 142, 'MH1 DNA-BD', '#00709b'], [143, 318, 'Linker', '#94a3b8'], [319, 552, 'MH2 Interface', '#c5221f']],
  TP53: [[1, 61, 'TAD', '#0d9488'], [62, 94, 'PRD', '#64748b'], [95, 292, 'Core DNA-Binding', '#c5221f'], [325, 356, 'Tetramer', '#4f46e5'], [363, 393, 'CTD', '#d97706']]
}};

function domainAtPos(gene, pos) {{
  const doms = PROTEIN_DOMAINS[gene] || [];
  for (let i = 0; i < doms.length; i++) {{
    if (pos >= doms[i][0] && pos <= doms[i][1]) return {{ idx: i, start: doms[i][0], end: doms[i][1], name: doms[i][2], color: doms[i][3] }};
  }}
  return null;
}}

let viewer3d = null;
let spinActive = false;
let showNeighbors = true;
let showSurface3D = false;
let showContact2D = false;
let theatre3D = false;
let suppressHashSync = false;
let dmsCenterPos = 1705;
let active3DState = {{ gene: 'DICER1', pos: 1705, wt: 'E', mut: 'K', lastPdbText: '' }};

function recordRecentVariant(gene, label) {{
  try {{
    const key = 'mirbiogen_recent_v2';
    const cur = JSON.parse(sessionStorage.getItem(key) || '[]');
    const item = `${{gene}} ${{label}}`;
    const next = [item, ...cur.filter(x => x !== item)].slice(0, 5);
    sessionStorage.setItem(key, JSON.stringify(next));
  }} catch (e) {{}}
}}

function showRecentOrSuggestions(val) {{
  if ((val || '').trim()) {{ updateSearchSuggestions(val); return; }}
  try {{
    const rec = JSON.parse(sessionStorage.getItem('mirbiogen_recent_v2') || '[]');
    if (!rec.length) return;
    const menu = document.getElementById('suggest-menu');
    window._SUG_FNS = rec.map(r => () => runGlobalSearch(r));
    menu.innerHTML = rec.map((r, i) => `
      <div class="sug-row" onclick="window._SUG_FNS[${{i}}]();document.getElementById('suggest-menu').classList.remove('open');">
        <span>${{r}}</span>
        <span class="sug-cat">Recent</span>
      </div>
    `).join('');
    menu.classList.add('open');
  }} catch (e) {{}}
}}

function syncUrlHash(customHash) {{
  if (suppressHashSync || !window.history || !window.history.replaceState) return;
  try {{
    window.history.replaceState(null, '', customHash);
  }} catch (e) {{}}
}}

function switchTab(id, btn, skipHash) {{
  document.querySelectorAll('.panel').forEach(p => p.classList.remove('active'));
  document.querySelectorAll('.nav-tab').forEach(b => b.classList.remove('active'));
  const panelEl = document.getElementById(id);
  if (panelEl) panelEl.classList.add('active');
  if (btn) btn.classList.add('active');
  if (id === 'tab-variants') {{
    setTimeout(() => {{
      if (viewer3d) viewer3d.resize();
      refresh3DScene(true);
    }}, 40);
    if (!skipHash) {{
      const {{ gene, wt, pos, mut }} = active3DState;
      syncUrlHash(`#variant=${{gene}}:${{wt}}${{pos}}${{mut}}`);
    }}
  }} else if (!skipHash) {{
    const mapTab = {{ 'tab-heatmap':'pancancer', 'tab-mirna':'mirna', 'tab-clinical':'clinical', 'tab-docs':'docs' }};
    if (mapTab[id]) syncUrlHash(`#tab=${{mapTab[id]}}`);
  }}
}}

function switchSub(groupCls, targetId, btn) {{
  document.querySelectorAll('.' + groupCls).forEach(el => el.classList.remove('active'));
  document.getElementById(targetId).classList.add('active');
  if (btn && btn.parentElement) {{
    btn.parentElement.querySelectorAll('.seg-btn').forEach(b => b.classList.remove('active'));
    btn.classList.add('active');
  }}
}}

function openFormulaTab(eqId) {{
  switchTab('tab-docs', document.getElementById('btn-tab-docs'), true);
  switchSub('doc-sub', 'doc-formulas', document.getElementById('seg-eq'));
  if (eqId) {{
    document.getElementById('formula-cat').value = 'ALL';
    document.getElementById('formula-q').value = '';
    renderFormulas();
    syncUrlHash(`#eq=${{eqId}}`);
    setTimeout(() => {{
      const el = document.getElementById(eqId);
      if (el) el.scrollIntoView({{behavior: 'smooth', block: 'center'}});
    }}, 40);
  }} else {{
    syncUrlHash('#tab=docs');
  }}
}}

function renderFormulaVars(varsList, boxEl, hdrLabel) {{
  if (!boxEl) return;
  if (!Array.isArray(varsList) || !varsList.length) {{
    boxEl.innerHTML = '';
    boxEl.style.display = 'none';
    return;
  }}
  boxEl.style.display = 'flex';
  boxEl.innerHTML = `<div class="eq-vars-hdr">${{hdrLabel || 'Where (Symbols & Variables)'}}</div>` +
    varsList.map(pair => `<div class="eq-var-row"><span class="eq-var-sym"></span><span class="eq-var-desc">${{pair[1] || ''}}</span></div>`).join('');
  boxEl.querySelectorAll('.eq-var-sym').forEach((sp, k) => {{
    renderLatex((varsList[k] && varsList[k][0]) || '', sp, false);
  }});
}}

function openGuideDrawer(key) {{
  const g = ATLAS.guides && ATLAS.guides[key];
  if (!g) return;
  document.getElementById('gd-title').textContent = g.title;
  document.getElementById('gd-sub').textContent = g.subtitle;
  renderLatex(g.latex, document.getElementById('gd-math'), true);
  renderFormulaVars(g.vars, document.getElementById('gd-vars'), 'Symbols in Formula');
  document.getElementById('gd-points').innerHTML = g.points.map(p => `<li style="margin-bottom:8px;">${{p}}</li>`).join('');
  document.getElementById('drawer-backdrop').classList.add('open');
  document.getElementById('guide-drawer').classList.add('open');
}}

function closeGuideDrawer() {{
  document.getElementById('drawer-backdrop').classList.remove('open');
  document.getElementById('guide-drawer').classList.remove('open');
}}

const CODON_TO_AA = {{
  TTT:'F',TTC:'F',TTA:'L',TTG:'L',CTT:'L',CTC:'L',CTA:'L',CTG:'L',
  ATT:'I',ATC:'I',ATA:'I',ATG:'M',GTT:'V',GTC:'V',GTA:'V',GTG:'V',
  TCT:'S',TCC:'S',TCA:'S',TCG:'S',CCT:'P',CCC:'P',CCA:'P',CCG:'P',
  ACT:'T',ACC:'T',ACA:'T',ACG:'T',GCT:'A',GCC:'A',GCA:'A',GCG:'A',
  TAT:'Y',TAC:'Y',TAA:'*',TAG:'*',CAT:'H',CAC:'H',CAA:'Q',CAG:'Q',
  AAT:'N',AAC:'N',AAA:'K',AAG:'K',GAT:'D',GAC:'D',GAA:'E',GAG:'E',
  TGT:'C',TGC:'C',TGA:'*',TGG:'W',CGT:'R',CGC:'R',CGA:'R',CGG:'R',
  AGT:'S',AGC:'S',AGA:'R',AGG:'R',GGT:'G',GGC:'G',GGA:'G',GGG:'G'
}};
const DNA_COMP = {{ A:'T', T:'A', C:'G', G:'C' }};

function mapGenomicSnvToProtein(chromRaw, posNum, refRaw, altRaw, preferredAssembly) {{
  const chr = String(chromRaw).replace(/^chr/i, '').toUpperCase();
  const pos = Number(posNum);
  const ref = String(refRaw || '').toUpperCase();
  const alt = String(altRaw || '').toUpperCase();
  if (!pos || ref.length !== 1 || alt.length !== 1 || !DNA_COMP[ref] || !DNA_COMP[alt]) return null;
  const cdsMap = ATLAS.cds_genomic || {{}};
  const builds = preferredAssembly === 'GRCh37' ? ['GRCh37', 'GRCh38'] : ['GRCh38', 'GRCh37'];

  for (const bld of builds) {{
    const exKey = bld === 'GRCh38' ? 'cds_exons_grch38' : 'cds_exons_grch37';
    const stKey = bld === 'GRCh38' ? 'strand' : 'strand_grch37';
    for (const [gene, gd] of Object.entries(cdsMap)) {{
      if (String(gd.chr).toUpperCase() !== chr) continue;
      const exons = gd[exKey] || [];
      const strand = gd[stKey] || gd.strand || 1;
      let cum = 0;
      for (let i = 0; i < exons.length; i++) {{
        const [exNum, cs, ce] = exons[i];
        if (pos >= cs && pos <= ce) {{
          const off = strand === 1 ? (pos - cs) : (ce - pos);
          const cIdx = cum + off;
          const cRef = strand === 1 ? ref : DNA_COMP[ref];
          const cAlt = strand === 1 ? alt : DNA_COMP[alt];
          const seq = gd.cds_seq || '';
          if (cIdx < 0 || cIdx >= seq.length) break;
          if (seq[cIdx] !== cRef) {{
            return {{ err: `${{bld}} ref allele mismatch at chr${{chr}}:${{pos}} (expected ${{strand===1?seq[cIdx]:DNA_COMP[seq[cIdx]]}}, got ${{ref}})` }};
          }}
          const codStart = Math.floor(cIdx / 3) * 3;
          const wtCod = seq.slice(codStart, codStart + 3);
          const mutArr = wtCod.split('');
          mutArr[cIdx % 3] = cAlt;
          const mutCod = mutArr.join('');
          const wtAA = CODON_TO_AA[wtCod] || 'X';
          const mutAA = CODON_TO_AA[mutCod] || 'X';
          const codonPos = Math.floor(cIdx / 3) + 1;
          return {{
            gene, wt: wtAA, pos: codonPos, alt: mutAA,
            norm: `${{wtAA}}${{codonPos}}${{mutAA}}`,
            cdna: `c.${{cIdx + 1}}${{cRef}}>${{cAlt}}`,
            wtCod, mutCod, exon: exNum, totalExons: gd.total_exons,
            assembly: bld, vcf: `chr${{chr}}:${{pos}}:${{ref}}>${{alt}}`
          }};
        }}
        cum += (ce - cs + 1);
      }}
    }}
  }}
  return null;
}}

function mapCdnaHgvsToProtein(geneSym, cdnaToken) {{
  const gd = (ATLAS.cds_genomic || {{}})[geneSym];
  if (!gd || !gd.cds_seq) return null;
  const m = String(cdnaToken || '').trim().match(/^c\\.(\\d+)([ACGT])>([ACGT])$/i);
  if (!m) return null;
  const cIdx = parseInt(m[1], 10) - 1;
  const cRef = m[2].toUpperCase(), cAlt = m[3].toUpperCase();
  if (cIdx < 0 || cIdx >= gd.cds_seq.length) return {{ err: `c.${{cIdx+1}} outside ${{geneSym}} CDS` }};
  if (gd.cds_seq[cIdx] !== cRef) return {{ err: `${{geneSym}} c.${{cIdx+1}} reference base is ${{gd.cds_seq[cIdx]}} (not ${{cRef}})` }};
  const codStart = Math.floor(cIdx / 3) * 3;
  const wtCod = gd.cds_seq.slice(codStart, codStart + 3);
  const mutArr = wtCod.split(''); mutArr[cIdx % 3] = cAlt;
  const mutCod = mutArr.join('');
  const wtAA = CODON_TO_AA[wtCod] || 'X', mutAA = CODON_TO_AA[mutCod] || 'X';
  const codonPos = Math.floor(cIdx / 3) + 1;
  return {{ gene: geneSym, wt: wtAA, pos: codonPos, alt: mutAA, norm: `${{wtAA}}${{codonPos}}${{mutAA}}`, cdna: `c.${{cIdx+1}}${{cRef}}>${{cAlt}}`, wtCod, mutCod }};
}}

function reverseMapVariantToGenomic(gene, codonPos, wtAA, mutAA) {{
  const gd = (ATLAS.cds_genomic || {{}})[gene];
  if (!gd || !gd.cds_seq) return null;
  const codStart = (codonPos - 1) * 3;
  if (codStart < 0 || codStart + 3 > gd.cds_seq.length) return null;
  const wtCod = gd.cds_seq.slice(codStart, codStart + 3);

  const mapCdsIdxToGenomic = (cIdx, exList, strand) => {{
    let cum = 0;
    for (let i = 0; i < exList.length; i++) {{
      const [exNum, cs, ce] = exList[i];
      const len = ce - cs + 1;
      if (cIdx < cum + len) {{
        const off = cIdx - cum;
        const gPos = strand === 1 ? (cs + off) : (ce - off);
        return {{ exNum, gPos }};
      }}
      cum += len;
    }}
    return null;
  }};

  const gStart = mapCdsIdxToGenomic(codStart, gd.cds_exons_grch38 || [], gd.strand);
  if (!gStart) return null;
  const strandSym = gd.strand === 1 ? '+' : '−';

  if (wtAA === mutAA) {{
    return {{ wtCod, mutCod: wtCod, exon: gStart.exNum, totalExons: gd.total_exons, strandSym, chr: gd.chr, gPos: gStart.gPos, snvVcf: `chr${{gd.chr}}:${{gStart.gPos}}`, cdna: `c.${{codStart+1}}_${{codStart+3}}` }};
  }}

  let bestCod = '', bestDiffs = 99, diffIdx = -1;
  Object.entries(CODON_TO_AA).forEach(([cod, aa]) => {{
    if (aa !== mutAA) return;
    let d = 0, lastI = -1;
    for (let k = 0; k < 3; k++) {{ if (cod[k] !== wtCod[k]) {{ d++; lastI = k; }} }}
    if (d < bestDiffs) {{ bestDiffs = d; bestCod = cod; diffIdx = lastI; }}
  }});

  if (bestDiffs === 1 && diffIdx >= 0) {{
    const cIdx = codStart + diffIdx;
    const hit38 = mapCdsIdxToGenomic(cIdx, gd.cds_exons_grch38 || [], gd.strand);
    const cRef = wtCod[diffIdx], cAlt = bestCod[diffIdx];
    const gRef = gd.strand === 1 ? cRef : DNA_COMP[cRef];
    const gAlt = gd.strand === 1 ? cAlt : DNA_COMP[cAlt];
    return {{
      wtCod, mutCod: bestCod, nDiff: 1, exon: hit38.exNum, totalExons: gd.total_exons,
      strandSym, chr: gd.chr, gPos: hit38.gPos,
      snvVcf: `chr${{gd.chr}}:${{hit38.gPos}}:${{gRef}}>${{gAlt}}`,
      cdna: `c.${{cIdx + 1}}${{cRef}}>${{cAlt}}`
    }};
  }}
  return {{
    wtCod, mutCod: bestCod, nDiff: bestDiffs, exon: gStart.exNum, totalExons: gd.total_exons,
    strandSym, chr: gd.chr, gPos: gStart.gPos,
    snvVcf: `chr${{gd.chr}}:${{gStart.gPos}} (${{bestDiffs}}-nt codon edit)`,
    cdna: `c.${{codStart+1}}_${{codStart+3}}${{wtCod}}>${{bestCod}}`
  }};
}}

function resolveUniversalVariantQuery(rawLine) {{
  const s = (rawLine || '').trim();
  if (!s || s.startsWith('#')) return null;

  // 1. Check rsID or ClinVar VCV/ID
  const low = s.toLowerCase().replace(/^clinvar[:\\s]*/i, 'cv:');
  const idMap = ATLAS.id_lookup || {{}};
  if (idMap[low]) {{
    const [g, pc] = idMap[low].split(':');
    const m = pc.match(/^([A-Z])(\\d+)([A-Z*])$/);
    if (m) return {{ raw: s, gene: g, wt: m[1], pos: parseInt(m[2], 10), alt: m[3], norm: pc, note: s }};
  }}

  // 2. Check tab/space multi-column VCF data row: CHROM POS ID REF ALT ...
  const cols = s.split(/\\t+/);
  if (cols.length >= 5 && /^(?:chr)?(?:[1-9]|1\\d|2[0-2]|X|Y)$/i.test(cols[0]) && /^\\d+$/.test(cols[1])) {{
    const altFirst = cols[4].split(',')[0];
    const hit = mapGenomicSnvToProtein(cols[0], parseInt(cols[1], 10), cols[3], altFirst);
    if (!hit) return {{ skipVcfNonPanel: true }};
    if (hit.err) return {{ raw: `${{cols[0]}}:${{cols[1]}}:${{cols[3]}}>${{altFirst}}`, err: hit.err }};
    return {{ raw: hit.vcf, ...hit }};
  }}

  // 3. Check compact VCF / gnomAD / hg19 strings: [hg19:]chr14:95094139:C>T or 14-95094139-C-T or 14:95094139:C:T
  const vcfMatch = s.match(/^(?:(hg19|grch37|hg38|grch38)[:\\s-]+)?(?:chr)?([0-9XY]+)[:\\s-]+(\\d+)[:\\s-]+([ACGT])(?:>|:|-|\\s+)([ACGT])$/i);
  if (vcfMatch) {{
    const pref = (vcfMatch[1] && /19|37/i.test(vcfMatch[1])) ? 'GRCh37' : 'GRCh38';
    const hit = mapGenomicSnvToProtein(vcfMatch[2], parseInt(vcfMatch[3], 10), vcfMatch[4], vcfMatch[5], pref);
    if (!hit) return {{ raw: s, err: 'Coordinate outside canonical CDS exons of the 15-gene panel' }};
    if (hit.err) return {{ raw: s, err: hit.err }};
    return {{ raw: s, ...hit }};
  }}

  // 4. Check GENE + cDNA or Protein (e.g. DICER1 c.5113G>A or DICER1 p.Glu1705Lys or DICER1 E1705K)
  const parts = s.split(/[\\s:]+/);
  if (parts.length >= 2 && GENE_SET.has(parts[0].toUpperCase())) {{
    const gene = parts[0].toUpperCase();
    if (/^c\\./i.test(parts[1])) {{
      const ch = mapCdnaHgvsToProtein(gene, parts[1]);
      if (!ch) return {{ raw: s, gene, err: 'Unrecognised cDNA HGVS (use e.g. c.5113G>A)' }};
      if (ch.err) return {{ raw: s, gene, err: ch.err }};
      return {{ raw: s, ...ch }};
    }}
    const mut = normalizeMutToken(parts[1]);
    const m = mut.match(/^([A-Z])(\\d+)([A-Z*])$/);
    if (!m) return {{ raw: s, gene, err: 'Unrecognised substitution format' }};
    return {{ raw: s, gene, wt: m[1], pos: parseInt(m[2], 10), alt: m[3], norm: `${{m[1]}}${{m[2]}}${{m[3]}}` }};
  }}

  return {{ raw: s, err: 'Use GENE MUT, chr:pos:ref>alt, GENE c.posRef>Alt, or rsID' }};
}}

function normalizeMutToken(rawMut) {{
  let s = (rawMut || '').trim().replace(/^p\\./i, '');
  const m3 = s.match(/^([A-Za-z]{{3}})(\\d+)([A-Za-z]{{3}}|\\*)$/);
  if (m3) {{
    const w1 = THREE_TO_ONE[m3[1].toUpperCase()];
    const a1 = m3[3] === '*' ? '*' : THREE_TO_ONE[m3[3].toUpperCase()];
    if (w1 && a1) return w1 + m3[2] + a1;
  }}
  return s.toUpperCase();
}}

/* Google-style Instant Search Suggestions */
function updateSearchSuggestions(val) {{
  const menu = document.getElementById('suggest-menu');
  const q = (val || '').trim();
  if (!q) {{ menu.classList.remove('open'); return; }}
  const qUp = q.toUpperCase();
  const qLow = q.toLowerCase();
  const hits = [];

  const univ = resolveUniversalVariantQuery(q);
  if (univ && univ.gene && univ.norm && !univ.err) {{
    const extra = univ.cdna ? ` · ${{univ.cdna}}` : '';
    const bld = univ.assembly ? ` [${{univ.assembly}}]` : '';
    hits.push({{
      label: `${{univ.gene}} ${{univ.norm}}${{extra}}${{bld}}`,
      cat: 'Resolved 3D Variant',
      fn: () => openVariantIn3D(univ.gene, univ.norm)
    }});
  }}

  ATLAS.panel.forEach(p => {{
    if (p.geneSymbol.includes(qUp) || p.pathwayStep.toLowerCase().includes(qLow)) {{
      hits.push({{ label: `${{p.geneSymbol}} · ${{p.pathwayStep}} (${{p.cytoband}})`, cat: 'Gene 3D', fn: () => loadPresetMutation(p.geneSymbol, '') }});
    }}
  }});

  ATLAS.variants.slice(0, 400).forEach(v => {{
    if (hits.length < 8 && (`${{v.g}} ${{v.p}}`).toUpperCase().includes(qUp)) {{
      hits.push({{ label: `${{v.g}} ${{v.p}} (TCGA n=${{v.n}})`, cat: 'Variant', fn: () => openVariantIn3D(v.g, v.p.replace(/^p\\./i,'')) }});
    }}
  }});

  (ATLAS.formulas || []).forEach(f => {{
    if (hits.length < 9 && (`${{f.id}} ${{f.title}} ${{f.summary}}`).toLowerCase().includes(qLow)) {{
      hits.push({{ label: `${{f.id}}: ${{f.title}}`, cat: 'LaTeX Formula', fn: () => openFormulaTab(f.id) }});
    }}
  }});

  Object.values(ATLAS.glossary || {{}}).forEach(g => {{
    if (hits.length < 10 && (`${{g.title}} ${{g.meaning}}`).toLowerCase().includes(qLow)) {{
      hits.push({{
        label: g.title,
        cat: 'Glossary',
        fn: () => {{
          switchTab('tab-docs', document.getElementById('btn-tab-docs'));
          switchSub('doc-sub', 'doc-glossary', document.getElementById('seg-gl'));
          document.getElementById('gloss-q').value = q;
          renderGlossaryCards();
        }}
      }});
    }}
  }});

  if (!hits.length) {{ menu.classList.remove('open'); return; }}
  window._SUG_FNS = hits.map(h => h.fn);
  menu.innerHTML = hits.slice(0, 7).map((h, i) => `
    <div class="sug-row" onclick="window._SUG_FNS[${{i}}]();document.getElementById('suggest-menu').classList.remove('open');">
      <span>${{h.label}}</span>
      <span class="sug-cat">${{h.cat}}</span>
    </div>
  `).join('');
  menu.classList.add('open');
}}

function handleSearchKey(e) {{
  if (e.key === 'Escape') {{
    document.getElementById('suggest-menu').classList.remove('open');
    return;
  }}
  if (e.key === 'Enter') {{
    document.getElementById('suggest-menu').classList.remove('open');
    runGlobalSearch(e.target.value);
  }}
}}

function runGlobalSearch(raw) {{
  const trimmed = (raw || '').trim();
  if (!trimmed) return;
  const univ = resolveUniversalVariantQuery(trimmed);
  if (univ && univ.gene && univ.norm && !univ.err) {{
    loadPresetMutation(univ.gene, univ.norm);
    return;
  }}
  if (/^(api|rest|json|cli)$/i.test(trimmed)) {{
    openApiDocs();
    return;
  }}
  const parts = trimmed.split(/[\\s:]+/);
  if (parts.length >= 2 && GENE_SET.has(parts[0].toUpperCase())) {{
    loadPresetMutation(parts[0].toUpperCase(), normalizeMutToken(parts[1]));
    return;
  }}
  const q = normalizeMutToken(trimmed);
  if (GENE_SET.has(q)) {{
    loadPresetMutation(q, '');
    return;
  }}
  if (/^[A-Z]\\d+[A-Z]$/.test(q)) {{
    document.getElementById('sat-query').value = q;
    switchTab('tab-variants', document.getElementById('btn-tab-variants'));
    inspectSaturationCodon();
    return;
  }}
  const studyHit = (ATLAS.study_summary || []).find(s => s.tumour_acronym === q);
  if (studyHit) {{
    switchTab('tab-heatmap', document.getElementById('btn-tab-heatmap'));
    switchSub('pc-sub', 'pc-codes', document.querySelectorAll('#tab-heatmap .seg-btn')[2]);
    return;
  }}
  const qLow = trimmed.toLowerCase();
  const fHit = (ATLAS.formulas || []).find(f => (`${{f.id}} ${{f.title}}`).toLowerCase().includes(qLow));
  if (fHit) {{
    openFormulaTab(fHit.id);
    return;
  }}
  const gHit = Object.values(ATLAS.glossary || {{}}).find(g => (`${{g.title}} ${{g.cat}}`).toLowerCase().includes(qLow));
  if (gHit) {{
    switchTab('tab-docs', document.getElementById('btn-tab-docs'));
    switchSub('doc-sub', 'doc-glossary', document.getElementById('seg-gl'));
    document.getElementById('gloss-q').value = trimmed;
    renderGlossaryCards();
    return;
  }}
  switchTab('tab-variants', document.getElementById('btn-tab-variants'));
  switchSub('exp-sub', 'exp-tcga', document.getElementById('seg-exp-tcga'));
  document.getElementById('var-q').value = trimmed;
  renderVariants();
}}

/* Light KaTeX Popover Logic with Primary Citations */
const FORMULA_BY_ID = Object.fromEntries((ATLAS.formulas || []).map(f => [f.id, f]));
let tpPinned = false;
let tpTimer = null;
function showTermPopover(targetEl, pin) {{
  const key = targetEl.getAttribute('data-term');
  const item = ATLAS.glossary && ATLAS.glossary[key];
  if (!item) return;
  clearTimeout(tpTimer);
  if (pin) tpPinned = true;

  const pop = document.getElementById('term-popover');
  document.getElementById('tp-cat').textContent = item.cat || '';
  document.getElementById('tp-title').textContent = item.title || key;
  document.getElementById('tp-meaning').textContent = item.meaning || '';
  renderLatex(item.latex || '', document.getElementById('tp-math'), false);
  renderFormulaVars(item.vars, document.getElementById('tp-vars'), 'Symbols in Formula');
  document.getElementById('tp-thresh').textContent = item.thresholds || '';

  const citeEl = document.getElementById('tp-cite');
  const fRef = item.anchor ? FORMULA_BY_ID[item.anchor] : null;
  if (citeEl) {{
    if (fRef && fRef.refs && fRef.refs.length) {{
      const links = fRef.refs.slice(0, 2).map(r => `<a href="${{r.url}}" target="_blank" rel="noopener">${{r.cite}} &#8599;</a>`).join(' &middot; ');
      citeEl.innerHTML = `<span>Ref: ${{links}}</span><a href="#eq=${{fRef.id}}" onclick="event.preventDefault();hideTermPopover(true);openFormulaTab('${{fRef.id}}');">${{fRef.id}} &rarr;</a>`;
      citeEl.style.display = 'flex';
    }} else {{
      citeEl.style.display = 'none';
    }}
  }}

  pop.classList.add('visible');
  const rect = targetEl.getBoundingClientRect();
  const pw = pop.offsetWidth || 380;
  const ph = pop.offsetHeight || 200;
  let left = Math.min(Math.max(12, rect.left), window.innerWidth - pw - 14);
  let top = rect.bottom + 8;
  if (top + ph > window.innerHeight - 12 && rect.top - ph - 8 > 8) top = rect.top - ph - 8;
  pop.style.left = left + 'px';
  pop.style.top = top + 'px';
}}

function hideTermPopover(force) {{
  if (tpPinned && !force) return;
  tpPinned = false;
  document.getElementById('term-popover').classList.remove('visible');
}}

document.addEventListener('mouseover', e => {{
  const pop = document.getElementById('term-popover');
  if (pop && pop.contains(e.target)) {{ clearTimeout(tpTimer); return; }}
  const t = e.target.closest('[data-term]');
  if (t && !tpPinned) showTermPopover(t, false);
}});
document.addEventListener('mouseout', e => {{
  const pop = document.getElementById('term-popover');
  if (pop && pop.contains(e.target) && !pop.contains(e.relatedTarget)) {{
    if (!tpPinned) tpTimer = setTimeout(() => hideTermPopover(false), 220);
    return;
  }}
  const t = e.target.closest('[data-term]');
  if (t && !tpPinned) tpTimer = setTimeout(() => hideTermPopover(false), 240);
}});
document.addEventListener('click', e => {{
  const pop = document.getElementById('term-popover');
  const sug = document.getElementById('suggest-menu');
  if (sug && !e.target.closest('.search-shell')) sug.classList.remove('open');
  if (pop && pop.contains(e.target)) return;
  if (e.target.closest('th.sortable')) {{
    hideTermPopover(true);
    return;
  }}
  const t = e.target.closest('[data-term]');
  if (t) {{ e.stopPropagation(); showTermPopover(t, true); return; }}
  if (tpPinned) hideTermPopover(true);
}});
document.addEventListener('keydown', e => {{
  const tag = document.activeElement ? document.activeElement.tagName : '';
  const inField = (tag === 'INPUT' || tag === 'TEXTAREA' || tag === 'SELECT');
  if (e.key === 'Escape') {{ hideTermPopover(true); closeGuideDrawer(); document.getElementById('suggest-menu').classList.remove('open'); }}
  if ((e.metaKey || e.ctrlKey) && e.key.toLowerCase() === 'k') {{
    e.preventDefault();
    const gs = document.getElementById('global-search');
    gs.focus(); gs.select();
    showRecentOrSuggestions(gs.value);
    return;
  }}
  if (!inField && e.key === '/') {{
    e.preventDefault();
    const gs = document.getElementById('global-search');
    gs.focus();
    showRecentOrSuggestions(gs.value);
  }}
  if (!inField && document.getElementById('tab-variants').classList.contains('active') && !e.metaKey && !e.ctrlKey && !e.altKey) {{
    if (e.key === 'ArrowLeft') {{ e.preventDefault(); stepCodon(-1); }}
    else if (e.key === 'ArrowRight') {{ e.preventDefault(); stepCodon(1); }}
  }}
}});

function loadPresetMutation(gene, mutStr) {{
  document.getElementById('lol-gene').value = gene;
  document.getElementById('sat-query').value = normalizeMutToken(mutStr || '');
  switchTab('tab-variants', document.getElementById('btn-tab-variants'), true);
  renderLollipopAndLoadSat();
}}

function openVariantIn3D(gene, mutStr) {{
  loadPresetMutation(gene, mutStr);
  document.getElementById('struct3d-card').scrollIntoView({{behavior: 'smooth', block: 'start'}});
}}

function stepCodon(delta) {{
  const gene = document.getElementById('lol-gene').value;
  const gCache = window.SAT_CACHE ? window.SAT_CACHE[gene] : null;
  if (!gCache) return;
  const maxPos = Object.keys(gCache).length;
  const nextPos = Math.min(maxPos, Math.max(1, (active3DState.pos || 1) + delta));
  if (nextPos === active3DState.pos) return;
  selectCodonFromTrack(nextPos);
}}

function shareCurrentVariant(btnEl) {{
  const {{ gene, wt, pos, mut }} = active3DState;
  const url = `${{window.location.origin}}${{window.location.pathname}}#variant=${{gene}}:${{wt}}${{pos}}${{mut}}`;
  syncUrlHash(`#variant=${{gene}}:${{wt}}${{pos}}${{mut}}`);
  if (navigator.clipboard && navigator.clipboard.writeText) {{
    const orig = btnEl.textContent;
    navigator.clipboard.writeText(url).then(() => {{
      btnEl.textContent = 'Copied Link ✓';
      setTimeout(() => {{ btnEl.textContent = orig; }}, 1600);
    }});
  }}
}}

function heatColor(val, maxScale) {{
  const t = Math.min(1, Math.max(0, val / maxScale));
  const r = Math.round(255 - t * 255);
  const g = Math.round(255 - t * (255 - 88));
  const b = Math.round(255 - t * (255 - 124));
  return `background:rgb(${{r}},${{g}},${{b}});color:${{t > 0.52 ? '#fff' : '#202124'}};`;
}}

function drillDownHeatmapCell(gene, study) {{
  document.getElementById('lol-gene').value = gene;
  document.getElementById('sat-query').value = '';
  switchTab('tab-variants', document.getElementById('btn-tab-variants'));
  renderLollipopAndLoadSat();
  switchSub('exp-sub', 'exp-tcga', document.getElementById('seg-exp-tcga'));
  document.getElementById('var-gene').value = gene;
  document.getElementById('var-tier').value = 'ALL';
  document.getElementById('var-mech').value = 'ALL';
  document.getElementById('var-q').value = study;
  renderVariants();
  setTimeout(() => {{
    document.getElementById('exp-tcga').scrollIntoView({{behavior: 'smooth', block: 'start'}});
  }}, 60);
}}

function renderHeatmap() {{
  const metric = document.getElementById('hm-metric').value;
  const maxScale = (metric === 'mut' || metric === 'nhm') ? 0.12 : (metric === 'any' ? 0.85 : 0.40);
  const legEl = document.getElementById('hm-legend');
  if (legEl) {{
    legEl.innerHTML = `<span>0.00 (0%)</span><i class="hm-ramp"></i><span>${{maxScale.toFixed(2)}} (${{Math.round(maxScale * 100)}}%+)</span>`;
  }}
  const hmNotes = {{
    hc: '<strong>Strict High-Confidence (Default):</strong> Proportion (<code>0.00&ndash;1.00</code>) with nonsynonymous somatic mutation OR focal high-level <code>GISTIC2 &plusmn;2</code> CNA (strips shallow <code>&plusmn;1</code> whole-arm aneuploidy, which inflates raw calls 5.3-fold).',
    fcna: '<strong>Focal High-Level CNA Only (<code>GISTIC2 &plusmn;2</code>):</strong> Proportion of tumours with deep homozygous deletion (<code>&minus;2</code>) or high-level focal amplification (<code>+2</code>), excluding point mutations and arm-level <code>&plusmn;1</code> shifts.',
    mut: '<strong>Somatic Coding Mutation (All Matched):</strong> Proportion of tumours carrying &ge;1 nonsynonymous SNV, indel, or splice-site mutation across <code>N = 10,195</code> matched samples.',
    nhm: '<strong>Deconfounded Somatic Mutation (Non-Hypermutated):</strong> Restricts each study to non-POLE/MSI tumours (<code>TMB &le; 10 mut/Mb</code> &amp; <code>&lt;500</code> coding mutations) to isolate driver selection from hypermutator passenger noise.',
    any: '<strong>Broad Any Alteration:</strong> Nonsynonymous mutation OR any <code>GISTIC2 &ne; 0</code> call (includes shallow <code>&plusmn;1</code> chromosome-arm gains/losses &mdash; shown to illustrate aneuploidy inflation).'
  }};
  const expEl = document.getElementById('hm-explainer');
  if (expEl) {{
    expEl.innerHTML = `<span>${{hmNotes[metric] || hmNotes.hc}}</span><span class="meta-note"><code>0.10</code> = 10% of cohort &middot; <code>*</code> = Low-N cohort (N &lt; 100) &middot; Click any cell &rarr; inspect variants</span>`;
  }}
  const studies = [...new Set(ATLAS.long.map(r => r.t))].sort();
  const genes = ATLAS.panel.map(p => p.geneSymbol);
  const map = {{}};
  ATLAS.long.forEach(r => {{ map[r.g + '|' + r.t] = r; }});

  let html = '<table class="no-auto-sort"><thead><tr><th>Gene</th>';
  studies.forEach(s => {{ html += `<th style="text-align:center">${{s}}${{LOW_N.has(s)?'*':''}}</th>`; }});
  html += '</tr></thead><tbody>';
  genes.forEach(g => {{
    html += `<tr><td><strong>${{g}}</strong></td>`;
    studies.forEach(s => {{
      const r = map[g + '|' + s];
      const v = r ? r[metric] : 0;
      const tip = r ? `${{g}} in ${{s}} (N=${{r.N}}): ${{(v*100).toFixed(1)}}% (${{v.toFixed(3)}}) | mut=${{r.mut_n}}, +2=${{r.amp_n}}, -2=${{r.dd_n}} — Click to inspect variants` : '';
      html += `<td class="hm-cell" style="${{heatColor(v, maxScale)}}" title="${{tip}}" onclick="drillDownHeatmapCell('${{g}}','${{s}}')">${{v.toFixed(2)}}</td>`;
    }});
    html += '</tr>';
  }});
  html += '</tbody></table>';
  document.getElementById('hm-container').innerHTML = html;
}}

function ensureSatLoaded(gene, cb) {{
  if (window.SAT_CACHE && window.SAT_CACHE[gene]) {{
    const nCod = Object.keys(window.SAT_CACHE[gene]).length;
    document.getElementById('sat-status').textContent = `${{nCod.toLocaleString()}} aa · ${{(nCod * 19).toLocaleString()}} variants`;
    if (cb) cb();
    return;
  }}
  document.getElementById('sat-status').textContent = `Loading ${{gene}}...`;
  const sc = document.createElement('script');
  sc.src = `sat/${{gene}}.js`;
  sc.onload = () => {{
    const nCod = window.SAT_CACHE[gene] ? Object.keys(window.SAT_CACHE[gene]).length : 0;
    document.getElementById('sat-status').textContent = `${{nCod.toLocaleString()}} aa · ${{(nCod * 19).toLocaleString()}} variants`;
    if (cb) cb();
  }};
  sc.onerror = () => {{ if (cb) cb(); }};
  document.head.appendChild(sc);
}}

function ensureStruct3DLoaded(gene, cb) {{
  if (window.STRUCT3D_CACHE && window.STRUCT3D_CACHE[gene]) {{
    if (!window.STRUCT3D_CACHE[gene]._indexed) indexStruct3D(window.STRUCT3D_CACHE[gene]);
    if (cb) cb(window.STRUCT3D_CACHE[gene]);
    return;
  }}
  const sc = document.createElement('script');
  sc.src = `struct3d/${{gene}}.js`;
  sc.onload = () => {{
    const st = window.STRUCT3D_CACHE[gene];
    if (st && !st._indexed) indexStruct3D(st);
    if (cb) cb(st);
  }};
  sc.onerror = () => {{ if (cb) cb(null); }};
  document.head.appendChild(sc);
}}

function indexStruct3D(st) {{
  const byRes = {{}}, caList = [];
  st.a.forEach(row => {{
    const [pos, aname, x, y, z, plddt] = row;
    if (!byRes[pos]) byRes[pos] = [];
    byRes[pos].push(row);
    if (aname === 'CA') caList.push([pos, x, y, z, plddt]);
  }});
  st._byRes = byRes; st._caList = caList; st._indexed = true;
}}

function selectCodonFromTrack(pos) {{
  const gene = document.getElementById('lol-gene').value;
  const gCache = window.SAT_CACHE ? window.SAT_CACHE[gene] : null;
  let q = String(pos);
  if (gCache && gCache[q]) {{
    const obs = gCache[q].s.slice().sort((a,b) => (b[5] - a[5]) || ((b[1]||0) - (a[1]||0)))[0];
    if (obs) q = gCache[q].m[0] + pos + obs[0];
  }}
  document.getElementById('sat-query').value = q;
  inspectSaturationCodon();
}}

function selectMutAA(pos, wt, mutAA) {{
  document.getElementById('sat-query').value = wt + String(pos) + mutAA;
  inspectSaturationCodon();
}}

function focusDomainIn3D(gene, startPos, endPos) {{
  dmsCenterPos = Math.round((startPos + endPos) / 2);
  if (document.getElementById('exp-dms').classList.contains('active')) renderDmsHeatmap();
  if (viewer3d && active3DState.gene === gene) {{
    const span = [];
    for (let p = startPos; p <= endPos; p += 2) span.push(p);
    viewer3d.zoomTo({{model: 0, resi: span}}, 380);
  }}
}}

function syncGeneFromPublicBar(gene) {{
  if (!gene) return;
  renderGeneXrefStrip(gene);
  const lolSel = document.getElementById('lol-gene');
  if (lolSel && lolSel.value !== gene) {{
    lolSel.value = gene;
    document.getElementById('sat-query').value = '';
    renderLollipopAndLoadSat();
  }}
}}

function renderGeneXrefStrip(gene) {{
  const p = ATLAS.panel.find(x => x.geneSymbol === gene);
  if (!p) return;
  const pubSel = document.getElementById('pubbar-gene');
  if (pubSel && pubSel.value !== gene) pubSel.value = gene;

  const loeuf = p.gnomad_LOEUF !== '' ? Number(p.gnomad_LOEUF) : null;
  const lBg = loeuf === null ? '#f3f4f6' : (loeuf < 0.35 ? 'rgba(197,34,31,0.10)' : (loeuf < 0.60 ? 'rgba(176,96,0,0.12)' : 'rgba(0,112,155,0.09)'));
  const lCol = loeuf === null ? '#5f6368' : (loeuf < 0.35 ? '#c5221f' : (loeuf < 0.60 ? '#b06000' : '#00709b'));
  const lTxt = loeuf === null ? 'LOEUF —' : `LOEUF ${{loeuf.toFixed(2)}} · ${{loeuf < 0.35 ? 'Constrained' : (loeuf < 0.60 ? 'Moderate' : 'Tolerant')}}`;
  const pdb1 = (p.pdbComplexIds || '').split(';')[0].trim();
  const smBadge = p.opentargets_sm_tractable === '1'
    ? `<span class="loeuf-pill" data-term="tractability" style="background:rgba(19,115,51,0.10);color:#137333;">SM Ligandable</span>` : '';

  const bioEl = document.getElementById('gene-bio-badges');
  if (bioEl) {{
    bioEl.innerHTML = `<span class="loeuf-pill" data-term="gnomad_loeuf" style="background:${{lBg}};color:${{lCol}};">${{lTxt}}</span>${{smBadge}}`;
  }}

  const pubLinks = document.getElementById('public-datasets-links');
  if (pubLinks) {{
    pubLinks.innerHTML = `
      <a class="xref-pill" href="https://www.uniprot.org/uniprotkb/${{p.uniprotAccession}}" target="_blank" rel="noopener">UniProt ${{p.uniprotAccession}} &#8599;</a>
      <a class="xref-pill" href="https://alphafold.ebi.ac.uk/entry/${{p.uniprotAccession}}" target="_blank" rel="noopener">AlphaFold DB &#8599;</a>
      <a class="xref-pill" href="https://www.ebi.ac.uk/ProtVar/query?search=${{p.uniprotAccession}}" target="_blank" rel="noopener">ProtVar &#8599;</a>
      <a class="xref-pill" href="https://gnomad.broadinstitute.org/gene/${{p.ensemblGeneId}}?dataset=gnomad_r4" target="_blank" rel="noopener">gnomAD v4 &#8599;</a>
      <a class="xref-pill" href="https://platform.opentargets.org/target/${{p.ensemblGeneId}}" target="_blank" rel="noopener">Open Targets &#8599;</a>
      <a class="xref-pill" href="https://www.cbioportal.org/results/mutations?cancer_study_list=pancan_pcawg_2020&amp;gene_list=${{gene}}" target="_blank" rel="noopener">cBioPortal &#8599;</a>
      ${{pdb1 ? `<a class="xref-pill" href="https://www.rcsb.org/structure/${{pdb1}}" target="_blank" rel="noopener">RCSB ${{pdb1}} &#8599;</a>` : ''}}
      <a class="xref-pill" href="https://www.ncbi.nlm.nih.gov/clinvar/?term=${{gene}}%5Bgene%5D" target="_blank" rel="noopener">NCBI ClinVar &#8599;</a>
      <a class="xref-pill" href="https://gtexportal.org/home/gene/${{gene}}" target="_blank" rel="noopener">GTEx v10 &#8599;</a>
      <a class="xref-pill" href="https://doi.org/10.5281/zenodo.24455067" target="_blank" rel="noopener">Zenodo Deposit &#8599;</a>
    `;
  }}
}}

function downloadLollipopSVG() {{
  const svgEl = document.querySelector('#lollipop-svg-wrap svg');
  if (!svgEl) return;
  const src = '<?xml version="1.0" encoding="UTF-8"?>\\n' + svgEl.outerHTML;
  const a = document.createElement('a');
  a.href = URL.createObjectURL(new Blob([src], {{type: 'image/svg+xml;charset=utf-8'}}));
  a.download = `${{active3DState.gene}}_domain_lollipop_track.svg`;
  a.click();
}}

function updateLollipopActiveMarker(pos) {{
  const marker = document.getElementById('lol-active-needle');
  const label = document.getElementById('lol-active-lbl');
  const gene = document.getElementById('lol-gene').value;
  const tr = ATLAS.tracks[gene] || [];
  if (!marker || !tr.length) return;
  const L = tr.length, W = 1420, padL = 94, padR = 26;
  const x = padL + ((Math.min(L, Math.max(1, pos)) - 1) / Math.max(1, L - 1)) * (W - padL - padR);
  marker.setAttribute('x1', x.toFixed(1));
  marker.setAttribute('x2', x.toFixed(1));
  if (label) {{
    label.setAttribute('x', Math.min(W - 46, Math.max(padL + 24, x)).toFixed(1));
    label.textContent = `aa ${{pos}}`;
  }}
}}

function renderLollipopAndLoadSat() {{
  const gene = document.getElementById('lol-gene').value;
  renderGeneXrefStrip(gene);
  const domSel = document.getElementById('dms-domain-sel');
  if (domSel) {{
    const doms = PROTEIN_DOMAINS[gene] || [];
    domSel.innerHTML = '<option value="">Jump to domain...</option>' +
      doms.map(d => `<option value="${{d[0]}}-${{d[1]}}">${{d[2]}} (${{d[0]}}–${{d[1]}})</option>`).join('');
  }}

  const tr = ATLAS.tracks[gene] || [];
  if (!tr.length) return;
  const L = tr.length;
  const W = 1420, H = 206, padL = 94, padR = 26;
  const plotW = W - padL - padR;
  const xOf = pos => padL + ((pos - 1) / Math.max(1, L - 1)) * plotW;

  let maxCnt = 1;
  tr.forEach(c => {{ if (c[7] + c[8] > maxCnt) maxCnt = c[7] + c[8]; }});

  let domCapsules = '';
  (PROTEIN_DOMAINS[gene] || []).forEach(([ds, de, dname, dcol]) => {{
    const x1 = xOf(ds), x2 = xOf(Math.min(L, de));
    const dw = Math.max(6, x2 - x1);
    const showTxt = dw >= 48;
    const shortLbl = dw < 76 && dname.length > 9 ? dname.slice(0, 8) + '…' : dname;
    domCapsules += `<g style="cursor:pointer" onclick="focusDomainIn3D('${{gene}}',${{ds}},${{de}})">
      <rect x="${{x1.toFixed(1)}}" y="112" width="${{dw.toFixed(1)}}" height="20" rx="5" fill="${{dcol}}" fill-opacity="0.88">
        <title>${{gene}} ${{dname}} domain (${{ds}}–${{de}} aa) — Click to focus domain in 3D</title>
      </rect>
      ${{showTxt ? `<text x="${{(x1 + dw/2).toFixed(1)}}" y="125.5" font-size="10" font-weight="600" fill="#ffffff" text-anchor="middle" pointer-events="none">${{shortLbl}}</text>` : ''}}
    </g>`;
  }});

  let pockets = '', amPath = '', stems = '';
  tr.forEach(c => {{
    const [pos, wt, plddt, pkt, am, e2, if1, tcgaN, cvN, pdb] = c;
    const x = xOf(pos);
    if (pkt === 1) {{
      pockets += `<rect x="${{x-1.3}}" y="107" width="2.6" height="5" fill="#c5221f" opacity="0.9" style="cursor:pointer" onclick="selectCodonFromTrack(${{pos}})"><title>${{gene}} ${{wt}}${{pos}} · 3D active pocket &le;6Å (${{pdb}})</title></rect>`;
    }}
    if (am !== null) {{
      const yAm = 182 - am * 28;
      amPath += (amPath ? ' L' : 'M') + x.toFixed(1) + ',' + yAm.toFixed(1);
    }}
    if (tcgaN > 0 || cvN > 0) {{
      const h = 14 + (Math.log2(tcgaN + cvN + 1) / Math.log2(maxCnt + 1)) * 78;
      const yTop = 105 - h;
      const col = pkt === 1 ? '#c5221f' : (cvN > 0 ? '#00709b' : '#5f6368');
      const r = Math.min(6.4, 2.8 + Math.log2(tcgaN + cvN + 1));
      stems += `<g style="cursor:pointer" onclick="selectCodonFromTrack(${{pos}})">
        <line x1="${{x.toFixed(1)}}" y1="105" x2="${{x.toFixed(1)}}" y2="${{yTop.toFixed(1)}}" stroke="${{col}}" stroke-width="1.25" opacity="0.72"/>
        <circle cx="${{x.toFixed(1)}}" cy="${{yTop.toFixed(1)}}" r="${{r.toFixed(1)}}" fill="${{col}}" stroke="#fff" stroke-width="0.8">
          <title>${{gene}} ${{wt}}${{pos}} · TCGA: ${{tcgaN}} · ClinVar P/LP: ${{cvN}}</title>
        </circle>
      </g>`;
    }}
  }});

  let ticks = '';
  const step = L > 1200 ? 200 : (L > 500 ? 100 : 50);
  for (let p = 1; p <= L; p += step) {{
    ticks += `<text x="${{xOf(p).toFixed(1)}}" y="200" font-size="10.5" fill="#80868b" text-anchor="middle">${{p}}</text>`;
  }}
  ticks += `<text x="${{xOf(L).toFixed(1)}}" y="200" font-size="10.5" fill="#80868b" text-anchor="end">${{L}} aa</text>`;

  document.getElementById('lollipop-svg-wrap').innerHTML = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${{W}} ${{H}}" width="100%" height="206">
    <text x="6" y="24" font-size="10" font-weight="600" fill="#80868b">VARIANTS</text>
    <text x="6" y="126" font-size="10" font-weight="600" fill="#80868b">DOMAINS</text>
    <text x="6" y="174" font-size="10" font-weight="600" fill="#80868b">CONSTRAINT</text>
    <rect x="${{padL}}" y="119" width="${{plotW}}" height="6" rx="3" fill="#dfe3e8"/>
    ${{domCapsules}}${{pockets}}
    <line id="lol-active-needle" x1="${{padL}}" y1="14" x2="${{padL}}" y2="186" stroke="#00709b" stroke-width="1.6" stroke-dasharray="3,2" opacity="0.85"/>
    <text id="lol-active-lbl" x="${{padL + 24}}" y="12" font-size="10" font-family="monospace" font-weight="600" fill="#00709b" text-anchor="middle"></text>
    ${{stems}}
    <path d="${{amPath}}" fill="none" stroke="#00709b" stroke-width="1.15" opacity="0.82"/>
    <line x1="${{padL}}" y1="${{182 - 0.564*28}}" x2="${{W-padR}}" y2="${{182 - 0.564*28}}" stroke="#c5221f" stroke-dasharray="3,3" stroke-width="0.8" opacity="0.65"/>
    ${{ticks}}
  </svg>
  <div class="plot-legend">
    <span class="leg-item"><i class="swatch" style="background:#c5221f;margin:0;"></i>3D Active Pocket (&le;6 &Aring; RNA/Metal)</span>
    <span class="leg-item"><i class="swatch" style="background:#00709b;margin:0;"></i>ClinVar Pathogenic / LP</span>
    <span class="leg-item"><i class="swatch" style="background:#5f6368;margin:0;"></i>TCGA Somatic (stem height = log&#8322; count)</span>
    <span class="leg-item"><i class="leg-box" style="background:#4f46e5;"></i>UniProt Domains (click capsule to zoom 3D)</span>
    <span class="leg-item"><i class="leg-line" style="background:#00709b;"></i>Mean AlphaMissense (<i class="leg-line" style="border-top:2px dashed #c5221f;height:0;width:12px;"></i> 0.564 pathogenic cutoff)</span>
    <span class="leg-item"><span style="color:#00709b;font-weight:700;">&#9478;</span>Active 3D residue</span>
  </div>`;

  ensureSatLoaded(gene, () => {{
    const rawQ = document.getElementById('sat-query').value.trim().toUpperCase();
    const gCache = window.SAT_CACHE[gene] || {{}};
    const m = rawQ.match(/^([A-Z])?(\\d+)([A-Z])?$/);
    if (!m || !gCache[m[2]] || (m[1] && gCache[m[2]].m[0] !== m[1])) {{
      const bestTrack = tr.slice().sort((a,b) => ((b[7]+b[8])*2 + b[3]*5) - ((a[7]+a[8])*2 + a[3]*5))[0];
      const defPos = bestTrack ? bestTrack[0] : 1;
      const entry = gCache[String(defPos)];
      if (entry) {{
        const topSub = entry.s.slice().sort((a,b) => (b[5]-a[5]) || ((b[1]||0)-(a[1]||0)))[0];
        document.getElementById('sat-query').value = entry.m[0] + defPos + (topSub ? topSub[0] : '');
      }}
    }}
    ensureStruct3DLoaded(gene, () => inspectSaturationCodon());
  }});
}}

function vecSub(a, b) {{ return [a[0]-b[0], a[1]-b[1], a[2]-b[2]]; }}
function vecCross(a, b) {{ return [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]; }}
function vecDot(a, b) {{ return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]; }}
function vecNorm(a) {{ const l = Math.hypot(a[0], a[1], a[2]) || 1; return [a[0]/l, a[1]/l, a[2]/l]; }}

function rotateAroundAxis(pt, origin, axisUnit, rad) {{
  const p = [pt[0]-origin[0], pt[1]-origin[1], pt[2]-origin[2]];
  const c = Math.cos(rad), s = Math.sin(rad);
  const kxp = vecCross(axisUnit, p), kdp = vecDot(axisUnit, p);
  return [
    origin[0] + p[0]*c + kxp[0]*s + axisUnit[0]*kdp*(1-c),
    origin[1] + p[1]*c + kxp[1]*s + axisUnit[1]*kdp*(1-c),
    origin[2] + p[2]*c + kxp[2]*s + axisUnit[2]*kdp*(1-c)
  ];
}}

function formatPdbAtom(serial, atomName, res3, chain, resSeq, x, y, z, bfac) {{
  const an = atomName.length < 4 ? (' ' + atomName).padEnd(4, ' ') : atomName.slice(0, 4);
  const el = atomName.replace(/[0-9]/g, '').slice(0, 1);
  return 'ATOM  ' + String(serial).padStart(5, ' ') + ' ' + an + ' ' + res3.padStart(3, ' ') + ' ' + chain +
    String(resSeq).padStart(4, ' ') + '    ' + x.toFixed(3).padStart(8, ' ') + y.toFixed(3).padStart(8, ' ') +
    z.toFixed(3).padStart(8, ' ') + '  1.00' + bfac.toFixed(2).padStart(6, ' ') + '          ' + el.padStart(2, ' ');
}}

function computeMutant3DGeometry(st, pos, wtAA, mutAA) {{
  if (!st || !st._byRes[pos]) return null;
  const resRows = st._byRes[pos], bb = {{}};
  resRows.forEach(r => {{ bb[r[1]] = [r[2], r[3], r[4], r[5]]; }});
  if (!bb.N || !bb.CA || !bb.C) return null;

  const ca = bb.CA, envAtoms = [];
  let caNeighbors8A = 0;
  st._caList.forEach(c => {{
    if (c[0] === pos) return;
    const dCa = Math.hypot(c[1]-ca[0], c[2]-ca[1], c[3]-ca[2]);
    if (dCa <= 8.0) caNeighbors8A++;
    if (dCa <= 12.5) (st._byRes[c[0]] || []).forEach(ar => envAtoms.push([c[0], ar[1], ar[2], ar[3], ar[4]]));
  }});

  const u = vecNorm(vecSub(bb.N, bb.CA));
  const w = vecNorm(vecCross(u, vecSub(bb.C, bb.CA)));
  const v = vecCross(w, u);
  const templates = (ATLAS.rotamers && ATLAS.rotamers[mutAA]) ? ATLAS.rotamers[mutAA] : [[]];
  const spinAngles = (mutAA === 'G' || mutAA === 'A' || mutAA === 'P') ? [0] : [0, -20, 20, -40, 40, 60, -60, 120, -120, 180];

  let bestAtoms = [], bestScore = Infinity, bestMinDist = 99.9, bestClashes = [], bestContacts = [];
  templates.forEach(tpl => {{
    const basePts = tpl.map(([aname, cu, cv, cw]) => [
      aname, ca[0] + cu*u[0] + cv*v[0] + cw*w[0], ca[1] + cu*u[1] + cv*v[1] + cw*w[1], ca[2] + cu*u[2] + cv*v[2] + cw*w[2]
    ]);
    const cbRow = basePts.find(p => p[0] === 'CB');
    const axis = cbRow ? vecNorm(vecSub([cbRow[1], cbRow[2], cbRow[3]], ca)) : u;

    spinAngles.forEach(deg => {{
      const rad = deg * Math.PI / 180.0;
      const cand = basePts.map(([aname, x, y, z]) => {{
        if (aname === 'CB' || deg === 0) return [aname, x, y, z];
        const rp = rotateAroundAxis([x, y, z], ca, axis, rad);
        return [aname, rp[0], rp[1], rp[2]];
      }});

      let clashScore = 0.0, minD = 99.9;
      const clashes = [], contacts = [];
      cand.forEach(([aname, x, y, z]) => {{
        envAtoms.forEach(([epos, eaname, ex, ey, ez]) => {{
          if (Math.abs(epos - pos) === 1 && aname === 'CB' && (eaname === 'N' || eaname === 'C')) return;
          const d = Math.hypot(x - ex, y - ey, z - ez);
          if (d < minD) minD = d;
          if (d < 2.40) {{
            clashScore += (2.40 - d) * (2.40 - d) * 25.0;
            clashes.push({{from:[x,y,z], to:[ex,ey,ez], d:d}});
          }} else if (d < 3.0) clashScore += (3.0 - d) * 0.4;
          if (d >= 2.40 && d <= 3.75 && aname !== 'CB') contacts.push({{from:[x,y,z], to:[ex,ey,ez], d:d}});
        }});
      }});
      clashScore += Math.abs(deg) * 0.0005;
      if (clashScore < bestScore) {{
        bestScore = clashScore; bestAtoms = cand; bestMinDist = minD > 50 ? null : minD;
        bestClashes = clashes.sort((a,b)=>a.d-b.d).slice(0, 6);
        bestContacts = contacts.sort((a,b)=>a.d-b.d).slice(0, 5);
      }}
    }});
  }});

  return {{ bb, mutSidechain: bestAtoms, caNeighbors8A, mutMinDist: bestMinDist, clashes: bestClashes, contacts: bestContacts }};
}}

function buildPdbModels(gene, st, pos, wtAA, mutAA, geom, colorMode) {{
  const seq = st.s, trMap = {{}};
  (ATLAS.tracks[gene] || []).forEach(c => {{ trMap[c[0]] = c; }});
  const mode = document.getElementById('mol3d-mode').value;

  const linesWT = [];
  let serial = 1;
  st.a.forEach(([rpos, aname, x, y, z, plddt]) => {{
    if (mode === 'mutant' && rpos === pos && !['N','CA','C','O'].includes(aname)) return;
    const aa1 = seq[rpos - 1] || 'A';
    const res3 = AA_PROPS[aa1] ? AA_PROPS[aa1].three : 'ALA';
    let bval = plddt;
    if (colorMode === 'am') bval = (trMap[rpos] && trMap[rpos][4] !== null) ? trMap[rpos][4] * 100.0 : 20.0;
    else if (colorMode === 'pocket') bval = (trMap[rpos] && trMap[rpos][3] === 1) ? 95.0 : 25.0;
    linesWT.push(formatPdbAtom(serial++, aname, res3, 'A', rpos, x, y, z, bval));
  }});
  linesWT.push('TER', 'END');

  const linesMut = [];
  if (geom) {{
    const mut3 = AA_PROPS[mutAA] ? AA_PROPS[mutAA].three : 'ALA';
    let mser = 1;
    ['N','CA','C','O'].forEach(bn => {{
      if (geom.bb[bn]) {{
        const [bx, by, bz, bp] = geom.bb[bn];
        linesMut.push(formatPdbAtom(mser++, bn, mut3, 'M', pos, bx, by, bz, bp));
      }}
    }});
    geom.mutSidechain.forEach(([aname, mx, my, mz]) => linesMut.push(formatPdbAtom(mser++, aname, mut3, 'M', pos, mx, my, mz, 99.0)));
    linesMut.push('TER', 'END');
  }}
  return {{ wtPdb: linesWT.join('\\n'), mutPdb: linesMut.join('\\n') }};
}}

function ensureViewerInitialized() {{
  if (viewer3d) return viewer3d;
  const el = document.getElementById('mol3d-canvas');
  if (!el || typeof $3Dmol === 'undefined') return null;
  viewer3d = $3Dmol.createViewer(el, {{ backgroundColor: '#111315', antialias: true }});
  return viewer3d;
}}

function update3DLegend(mode, colorMode) {{
  const leg = document.getElementById('mol3d-legend');
  if (!leg) return;
  if (mode === 'rcsb') {{
    leg.innerHTML = `
      <span><strong style="color:#fff;">Experimental PDB:</strong></span>
      <span><i class="swatch" style="background:#64748b;"></i>Protein</span>
      <span><i class="swatch" style="background:#f59e0b;"></i>Bound RNA/DNA</span>
      <span><i class="swatch" style="background:#10b981;"></i>Catalytic Mg&sup2;&#8314;/Zn&sup2;&#8314;</span>
      <span><i class="swatch" style="background:#e11d48;"></i>Selected codon</span>
    `;
    return;
  }}
  let bbKey = '';
  if (colorMode === 'plddt') {{
    bbKey = `<span><strong style="color:#fff;">pLDDT:</strong> <i class="swatch" style="background:#0053d6;"></i>&ge;90 <i class="swatch" style="background:#65cbf3;margin-left:5px;"></i>70–90 <i class="swatch" style="background:#ffdb13;margin-left:5px;"></i>50–70 <i class="swatch" style="background:#ff7d45;margin-left:5px;"></i>&lt;50</span>`;
  }} else if (colorMode === 'domain') {{
    bbKey = `<span><strong style="color:#fff;">Backbone:</strong> UniProt Domains (<i class="swatch" style="background:#475569;margin-left:3px;"></i>Inter-domain)</span>`;
  }} else if (colorMode === 'am') {{
    bbKey = `<span data-term="alphamissense"><strong style="color:#fff;">AM:</strong> <i class="swatch" style="background:#c5221f;"></i>&ge;0.564 Pathogenic <i class="swatch" style="background:#d97706;margin-left:5px;"></i>0.34–0.564 <i class="swatch" style="background:#00709b;margin-left:5px;"></i>&le;0.34 Benign</span>`;
  }} else {{
    bbKey = `<span data-term="dist_na"><strong style="color:#fff;">Pocket:</strong> <i class="swatch" style="background:#e11d48;"></i>&le;6&Aring; Active site <i class="swatch" style="background:#64748b;margin-left:5px;"></i>&gt;6&Aring; Scaffold</span>`;
  }}
  leg.innerHTML = `
    ${{bbKey}}
    <span style="opacity:0.4;">|</span>
    <span><i class="swatch" style="background:#0095c8;"></i>WT</span>
    <span data-term="rotamer_clash"><i class="swatch" style="background:#e11d48;"></i>Mutant rotamer</span>
    <span data-term="burial_8a"><i class="swatch" style="background:#94a3b8;"></i>8&Aring; shell</span>
    <span data-term="dist_na"><i class="swatch" style="background:#f59e0b;"></i>Contact (2.4–3.8&Aring;)</span>
    <span data-term="rotamer_clash"><i class="swatch" style="background:#ff3b30;"></i>Clash (&lt;2.4&Aring;)</span>
  `;
}}

function refresh3DScene(keepCamera) {{
  const v = ensureViewerInitialized();
  if (!v) return;
  const {{ gene, pos, wt, mut }} = active3DState;
  const mode = document.getElementById('mol3d-mode').value;
  const colorMode = document.getElementById('mol3d-color').value;
  update3DLegend(mode, colorMode);

  if (mode === 'rcsb') {{ renderExperimentalRCSB(gene, pos, wt, mut); return; }}

  ensureStruct3DLoaded(gene, st => {{
    if (!st) return;
    const domHit = domainAtPos(gene, pos);
    document.getElementById('mol3d-hud').textContent = `${{gene}} · ${{st.u}} (${{st.s.length}} aa)${{domHit ? ' · ' + domHit.name : ''}}`;
    const geom = computeMutant3DGeometry(st, pos, wt, mut);
    const pdbs = buildPdbModels(gene, st, pos, wt, mut, geom, colorMode);
    active3DState.lastPdbText = pdbs.wtPdb + (mode !== 'wt' ? ('\\n' + pdbs.mutPdb) : '');

    v.removeAllModels(); v.removeAllShapes(); v.removeAllLabels();
    if (typeof v.removeAllSurfaces === 'function') v.removeAllSurfaces();
    v.addModel(pdbs.wtPdb, 'pdb');
    v.setStyle({{model: 0}}, {{cartoon: {{colorfunc: atom => {{
      if (colorMode === 'domain') {{
        const dm = domainAtPos(gene, atom.resi);
        return dm ? dm.color : '#475569';
      }}
      const b = atom.b;
      if (colorMode === 'plddt') return b >= 90 ? '#0053d6' : (b >= 70 ? '#65cbf3' : (b >= 50 ? '#ffdb13' : '#ff7d45'));
      if (colorMode === 'am') return b >= 56.4 ? '#c5221f' : (b >= 34.0 ? '#d97706' : '#00709b');
      return b >= 80 ? '#e11d48' : '#64748b';
    }}, opacity: 0.86}}}});

    let nbrRes = [];
    if (geom && geom.bb.CA) {{
      const [cx, cy, cz] = geom.bb.CA;
      nbrRes = st._caList.filter(c => c[0] !== pos && Math.hypot(c[1]-cx, c[2]-cy, c[3]-cz) <= 8.5).map(c => c[0]);
      if (showNeighbors && nbrRes.length) {{
        v.addStyle({{model: 0, resi: nbrRes}}, {{stick: {{radius: 0.10, colorscheme: 'Jmol', opacity: 0.5}}}});
      }}
      if (showSurface3D && nbrRes.length && typeof $3Dmol !== 'undefined') {{
        v.addSurface($3Dmol.SurfaceType.VDW, {{opacity: 0.32, color: '#cbd5e1'}}, {{model: 0, resi: nbrRes.concat([pos])}});
      }}
    }}
    if (mode === 'overlay' || mode === 'wt') {{
      v.addStyle({{model: 0, resi: pos}}, {{stick: {{radius: 0.21, color: '#0095c8', opacity: mode==='overlay'?0.72:1}}, sphere: {{scale: 0.25, color: '#0095c8', opacity: mode==='overlay'?0.72:1}}}});
    }}
    if ((mode === 'overlay' || mode === 'mutant') && pdbs.mutPdb && wt !== mut) {{
      v.addModel(pdbs.mutPdb, 'pdb');
      v.setStyle({{model: 1}}, {{stick: {{radius: 0.24, color: '#e11d48'}}, sphere: {{scale: 0.28, color: '#e11d48'}}}});
      if (geom) {{
        geom.contacts.forEach(ct => v.addCylinder({{start:{{x:ct.from[0],y:ct.from[1],z:ct.from[2]}}, end:{{x:ct.to[0],y:ct.to[1],z:ct.to[2]}}, radius:0.045, dashed:true, dashLength:0.22, gapLength:0.16, color:'#f59e0b'}}));
        geom.clashes.forEach(cl => v.addCylinder({{start:{{x:cl.from[0],y:cl.from[1],z:cl.from[2]}}, end:{{x:cl.to[0],y:cl.to[1],z:cl.to[2]}}, radius:0.075, dashed:true, dashLength:0.18, gapLength:0.12, color:'#ff3b30'}}));
      }}
    }}
    if (geom && geom.bb.CA) {{
      const [lx, ly, lz] = geom.bb.CA;
      v.addLabel(wt === mut ? `${{gene}} ${{wt}}${{pos}}` : `${{gene}} ${{wt}}${{pos}}${{mut}}`, {{
        position: {{x: lx, y: ly + 1.8, z: lz}}, backgroundColor: '#202124', fontColor: '#fff', fontSize: 12, backgroundOpacity: 0.85
      }});
    }}
    v.setClickable({{model: 0}}, true, atom => {{ if (atom && atom.resi) selectCodonFromTrack(atom.resi); }});
    v.render();
    if (!keepCamera) zoomToMutatedResidue();
    if (showContact2D) renderContactMap2D();
  }});
}}

function renderExperimentalRCSB(gene, pos, wt, mut) {{
  const v = ensureViewerInitialized();
  if (!v) return;
  const gCache = window.SAT_CACHE ? window.SAT_CACHE[gene] : null;
  const entry = gCache ? gCache[String(pos)] : null;
  const pInfo = ATLAS.panel.find(p => p.geneSymbol === gene);
  const pdbRaw = (entry && entry.m[1]) ? entry.m[1].split(':')[0] : ((pInfo && pInfo.pdbComplexIds) ? pInfo.pdbComplexIds.split(';')[0].trim() : '');
  if (!pdbRaw) {{ document.getElementById('mol3d-mode').value = 'overlay'; refresh3DScene(); return; }}

  document.getElementById('mol3d-hud').textContent = `${{gene}} · RCSB PDB ${{pdbRaw}}`;
  const drawCif = cifTxt => {{
    v.removeAllModels(); v.removeAllShapes(); v.removeAllLabels();
    if (typeof v.removeAllSurfaces === 'function') v.removeAllSurfaces();
    v.addModel(cifTxt, 'cif');
    v.setStyle({{}}, {{cartoon: {{color: '#64748b', opacity: 0.82}}}});
    v.addStyle({{resn: ['A','U','G','C','DA','DT','DG','DC']}}, {{cartoon: {{color: '#d97706'}}, stick: {{radius: 0.13, color: '#f59e0b'}}}});
    v.addStyle({{elem: ['MG','ZN','CA','MN']}}, {{sphere: {{radius: 1.3, color: '#10b981'}}}});
    v.addStyle({{resi: pos}}, {{stick: {{radius: 0.26, color: '#e11d48'}}, sphere: {{scale: 0.30, color: '#e11d48'}}}});
    v.addLabel(`PDB ${{pdbRaw}} · ${{gene}} ${{wt}}${{pos}}`, {{resi: pos, backgroundColor: '#202124', fontColor: '#fff', fontSize: 12}});
    v.zoomTo({{resi: pos}}, 400); v.render();
  }};
  if (window.RCSB_CACHE[pdbRaw]) {{ drawCif(window.RCSB_CACHE[pdbRaw]); return; }}
  fetch(`https://files.rcsb.org/download/${{pdbRaw}}.cif`)
    .then(r => {{ if (!r.ok) throw new Error(); return r.text(); }})
    .then(txt => {{ window.RCSB_CACHE[pdbRaw] = txt; drawCif(txt); }})
    .catch(() => {{ document.getElementById('mol3d-mode').value = 'overlay'; refresh3DScene(); }});
}}

function zoomToMutatedResidue() {{ if (viewer3d) {{ const p = active3DState.pos; viewer3d.zoomTo({{model:0, resi:[Math.max(1,p-4),p,p+4]}}, 360); viewer3d.zoom(0.82, 160); }} }}
function resetFullProtein3D() {{ if (viewer3d) viewer3d.zoomTo({{model: 0}}, 400); }}
function toggleNeighbors3D() {{ showNeighbors = !showNeighbors; document.getElementById('btn-nbrs').textContent = `Shell: ${{showNeighbors ? 'On' : 'Off'}}`; refresh3DScene(true); }}
function toggleSurface3D() {{
  showSurface3D = !showSurface3D;
  const btn = document.getElementById('btn-surf');
  if (btn) btn.classList.toggle('active-vp', showSurface3D);
  refresh3DScene(true);
}}
function toggleContactMap2D() {{
  showContact2D = !showContact2D;
  const hud = document.getElementById('contact-hud');
  const btn = document.getElementById('btn-2dmap');
  if (hud) hud.classList.toggle('open', showContact2D);
  if (btn) btn.classList.toggle('active-vp', showContact2D);
  if (showContact2D) renderContactMap2D();
}}
function renderContactMap2D() {{
  const cvs = document.getElementById('contact-canvas');
  if (!cvs) return;
  const {{ gene, pos }} = active3DState;
  const st = window.STRUCT3D_CACHE ? window.STRUCT3D_CACHE[gene] : null;
  if (!st || !st._caList) return;
  const L = st.s.length, N = 192, pad = 6, M = N - pad;
  document.getElementById('contact-max-lbl').textContent = `${{L}} aa`;
  const ctx = cvs.getContext('2d');
  ctx.fillStyle = '#111315';
  ctx.fillRect(0, 0, N, N);

  const caByPos = {{}};
  st._caList.forEach(c => {{ caByPos[c[0]] = c; }});
  const img = ctx.createImageData(M, M);
  const data = img.data;
  for (let py = 0; py < M; py++) {{
    const r1 = 1 + Math.floor((py / M) * L);
    const c1 = caByPos[r1];
    for (let px = 0; px < M; px++) {{
      const r2 = 1 + Math.floor((px / M) * L);
      const c2 = caByPos[r2];
      const off = (py * M + px) * 4;
      if (!c1 || !c2) {{ data[off]=20; data[off+1]=22; data[off+2]=26; data[off+3]=255; continue; }}
      const d = Math.hypot(c1[1]-c2[1], c1[2]-c2[2], c1[3]-c2[3]);
      const conf = Math.min(c1[4], c2[4]) / 100.0;
      if (d <= 24.0) {{
        const t = (1.0 - d / 24.0) * (0.35 + 0.65 * conf);
        data[off]   = Math.round(18 + t * 0);
        data[off+1] = Math.round(26 + t * 165);
        data[off+2] = Math.round(32 + t * 145);
        data[off+3] = 255;
      }} else {{
        data[off]=22; data[off+1]=25; data[off+2]=30; data[off+3]=255;
      }}
    }}
  }}
  ctx.putImageData(img, pad, pad);

  (PROTEIN_DOMAINS[gene] || []).forEach(([ds, de, _, dcol]) => {{
    const a = pad + ((ds - 1) / L) * M, b = pad + (Math.min(L, de) / L) * M;
    ctx.fillStyle = dcol;
    ctx.fillRect(a, 0, Math.max(2, b - a), 4);
    ctx.fillRect(0, a, 4, Math.max(2, b - a));
  }});

  const cp = pad + ((Math.min(L, Math.max(1, pos)) - 1) / L) * M;
  ctx.strokeStyle = '#ff4d6d';
  ctx.lineWidth = 1;
  ctx.beginPath();
  ctx.moveTo(cp, pad); ctx.lineTo(cp, N);
  ctx.moveTo(pad, cp); ctx.lineTo(N, cp);
  ctx.stroke();
}}
function handleContactMapClick(ev) {{
  const cvs = document.getElementById('contact-canvas');
  const st = window.STRUCT3D_CACHE ? window.STRUCT3D_CACHE[active3DState.gene] : null;
  if (!cvs || !st) return;
  const rect = cvs.getBoundingClientRect();
  const x = (ev.clientX - rect.left) * (cvs.width / rect.width);
  const pad = 6, M = cvs.width - pad;
  const targetPos = Math.min(st.s.length, Math.max(1, 1 + Math.round(((x - pad) / M) * (st.s.length - 1))));
  selectCodonFromTrack(targetPos);
}}
function toggleSpin3D() {{ if (viewer3d) {{ spinActive = !spinActive; viewer3d.spin(spinActive ? 'y' : false); document.getElementById('btn-spin').textContent = spinActive ? 'Stop' : 'Spin'; }} }}
function toggleTheatre3D() {{
  theatre3D = !theatre3D;
  const wb = document.getElementById('explorer-workbench');
  const btn = document.getElementById('btn-expand3d');
  if (wb) wb.classList.toggle('theatre', theatre3D);
  if (btn) {{
    btn.textContent = theatre3D ? 'Standard' : 'Expand';
    btn.classList.toggle('active-vp', theatre3D);
  }}
  setTimeout(() => {{
    if (viewer3d) {{ viewer3d.resize(); viewer3d.render(); }}
  }}, 200);
}}
function download3DSnapshotPNG() {{
  if (!viewer3d) return;
  viewer3d.render();
  const uri = viewer3d.pngURI();
  if (!uri) return;
  const {{ gene, wt, pos, mut }} = active3DState;
  const a = document.createElement('a');
  a.href = uri;
  a.download = `${{gene}}_${{wt}}${{pos}}${{mut}}_3D.png`;
  a.click();
}}
function printVariantReport() {{
  if (viewer3d) {{
    viewer3d.render();
    const imgEl = document.getElementById('print-3d-img');
    if (imgEl) imgEl.src = viewer3d.pngURI();
  }}
  const dtEl = document.getElementById('print-report-date');
  if (dtEl) dtEl.textContent = new Date().toISOString().slice(0, 10);
  setTimeout(() => window.print(), 80);
}}
function downloadMutatedPDB() {{
  if (!active3DState.lastPdbText) return;
  const {{ gene, wt, pos, mut }} = active3DState;
  const a = document.createElement('a');
  a.href = URL.createObjectURL(new Blob([active3DState.lastPdbText], {{type: 'chemical/x-pdb'}}));
  a.download = `${{gene}}_${{wt}}${{pos}}${{mut}}.pdb`; a.click();
}}

function buildProtVarRadarSVG(am, e2, if1, gDist, minPocketA, accentCol) {{
  const sAm  = am !== null ? Math.min(1, Math.max(0, am)) : 0;
  const sSeq = e2 !== null ? Math.min(1, Math.max(0, -e2 / 10.0)) : 0;
  const sIf1 = if1 !== null ? Math.min(1, Math.max(0, -if1 / 4.0)) : 0;
  const sChm = Math.min(1, Math.max(0, gDist / 180.0));
  const sPkt = minPocketA !== null ? Math.min(1, Math.max(0, 1.0 - minPocketA / 16.0)) : 0.1;
  const vals = [sAm, sSeq, sIf1, sChm, sPkt];
  const lbls = ['AM', 'Seq', 'Fold', 'Chem', 'Pocket'];
  const cx = 62, cy = 60, R = 36;
  const ptAt = (i, rFrac) => {{
    const ang = -Math.PI / 2 + (i * 2 * Math.PI) / 5;
    return [cx + Math.cos(ang) * R * rFrac, cy + Math.sin(ang) * R * rFrac];
  }};
  let rings = '', axes = '', lblSvg = '';
  [0.5, 1.0].forEach(rf => {{
    const poly = [0,1,2,3,4].map(i => ptAt(i, rf).map(v=>v.toFixed(1)).join(',')).join(' ');
    rings += `<polygon points="${{poly}}" fill="none" stroke="#dadce0" stroke-width="0.8"/>`;
  }});
  lbls.forEach((lb, i) => {{
    const [ax, ay] = ptAt(i, 1.0);
    const [lx, ly] = ptAt(i, 1.32);
    axes += `<line x1="${{cx}}" y1="${{cy}}" x2="${{ax.toFixed(1)}}" y2="${{ay.toFixed(1)}}" stroke="#e2e6ea" stroke-width="0.8"/>`;
    lblSvg += `<text x="${{lx.toFixed(1)}}" y="${{(ly + 3).toFixed(1)}}" font-size="8.5" font-weight="600" fill="#5f6368" text-anchor="middle">${{lb}}</text>`;
  }});
  const dataPoly = vals.map((v, i) => ptAt(i, Math.max(0.08, v)).map(x=>x.toFixed(1)).join(',')).join(' ');
  return `<svg viewBox="0 0 124 116" width="122" height="114" aria-label="5-axis biophysical impact radar">
    ${{rings}}${{axes}}
    <polygon points="${{dataPoly}}" fill="${{accentCol}}" fill-opacity="0.22" stroke="${{accentCol}}" stroke-width="1.6"/>
    ${{lblSvg}}
  </svg>`;
}}

/* ClinGen SVI Bayesian ACMG/AMP PP3 / BP4 / PM1 / PVS1 Calibration (Tavtigian 2018; Pejaver 2022; N = 612 ClinVar controls) */
const PANEL_BY_GENE = Object.fromEntries(ATLAS.panel.map(p => [p.geneSymbol, p]));
function computeClinGenAcmg(gene, wt, pos, alt, am, if1, dna, dmet) {{
  if (wt === alt) {{
    return {{ code: 'WT_Ref', pts: 0, lr: 1.0, post: 0.10, cls: 'acmg-ind', pm1: false, summary: 'Canonical wild-type reference residue' }};
  }}
  const pInfo = PANEL_BY_GENE[gene] || {{}};
  const loeuf = pInfo.gnomad_LOEUF !== '' && pInfo.gnomad_LOEUF !== undefined ? Number(pInfo.gnomad_LOEUF) : 0.99;
  const inPocket = (dna !== null && dna <= 6.0) || (dmet !== null && dmet <= 6.0);

  if (alt === '*') {{
    const pvs = (loeuf < 0.40 || gene === 'TP53');
    const pts = pvs ? 8 : 2;
    const odds = (0.10 / 0.90) * Math.pow(350, pts / 8.0);
    return {{
      code: pvs ? 'PVS1_LoF' : 'LoF_Mod',
      pts,
      lr: pvs ? 350.0 : 4.33,
      post: odds / (1.0 + odds),
      cls: pvs ? 'acmg-pvs1' : 'acmg-mod',
      pm1: inPocket,
      summary: pvs ? `Nonsense truncation in LoF-intolerant gene (LOEUF ${{loeuf.toFixed(3)}})` : `Nonsense variant in LoF-tolerant cofactor (LOEUF ${{loeuf.toFixed(3)}})`
    }};
  }}

  let baseCode = 'Indeterminate', pts = 0, lr = 0.66, cls = 'acmg-ind';
  if (am !== null) {{
    if (am >= 0.86) {{ baseCode = 'PP3_Strong'; pts = 4; lr = 21.80; cls = 'acmg-strong'; }}
    else if (am >= 0.80) {{ baseCode = 'PP3_Mod'; pts = 2; lr = 4.78; cls = 'acmg-mod'; }}
    else if (am >= 0.34) {{ baseCode = 'Indeterminate'; pts = 0; lr = 0.66; cls = 'acmg-ind'; }}
    else if (am >= 0.15) {{ baseCode = 'BP4_Mod'; pts = -2; lr = 0.12; cls = 'acmg-bmod'; }}
    else {{ baseCode = 'BP4_Strong'; pts = -4; lr = 0.015; cls = 'acmg-bstrong'; }}
  }}
  const applyPm1 = inPocket && (am === null || am >= 0.34);
  if (applyPm1) {{
    pts += 2;
    if (cls === 'acmg-ind') cls = 'acmg-mod';
  }}
  const code = applyPm1 ? (baseCode === 'Indeterminate' ? 'PM1_Pocket' : `${{baseCode}}+PM1`) : baseCode;
  const odds = (0.10 / 0.90) * Math.pow(350, pts / 8.0);
  const post = odds / (1.0 + odds);
  return {{
    code,
    pts,
    lr,
    post,
    cls,
    pm1: applyPm1,
    summary: `Empirical LR+ = ${{lr >= 1 ? lr.toFixed(1) : lr.toFixed(3)}} · ACMG ${{pts >= 0 ? '+' + pts : pts}} pts · P_post = ${{post.toFixed(2)}}`
  }};
}}

/* Clean Minimal Visual Scorecard */
function renderPropertyDeltaCard(gene, pos, wt, mut, entry, subRow) {{
  const box = document.getElementById('prop-delta-panel');
  const st = window.STRUCT3D_CACHE ? window.STRUCT3D_CACHE[gene] : null;
  const geom = st ? computeMutant3DGeometry(st, pos, wt, mut) : null;
  const wp = AA_PROPS[wt] || AA_PROPS.A, mp = AA_PROPS[mut] || wp;
  const [_, pdb, dna, dmet, dprt, plddt] = entry.m;
  const [alt, am, e2, e1v, if1, tn, cv] = subRow || [mut, null, null, null, null, 0, ''];

  const dq = mp.q - wp.q, dvol = mp.vol - wp.vol, gDist = granthamDist(wt, mut);
  const constrained = (am !== null && am >= 0.564) || (e2 !== null && e2 <= -5.0);
  const regimeTag = wt === mut ? tagDot('dot-emerald', 'Wild-type')
    : (constrained ? ((if1 !== null && if1 > -1.5) ? tagDot('dot-crimson', 'Fold-preserving active site') : tagDot('dot-amber', 'Fold-destabilising'))
                   : tagDot('dot-petrol', 'Neutral'));
  const radarCol = wt === mut ? '#137333' : (constrained ? ((if1 !== null && if1 > -1.5) ? '#c5221f' : '#b06000') : '#00709b');
  const acmg = computeClinGenAcmg(gene, wt, pos, mut, am, if1, dna, dmet);
  const acmgBar = wt !== mut ? `
    <div class="acmg-bar" data-term="clingen_acmg">
      <span style="display:inline-flex;align-items:center;gap:7px;flex-wrap:wrap;">
        <strong style="color:var(--ink);">ClinGen SVI ACMG:</strong>
        <span class="acmg-pill ${{acmg.cls}}">${{acmg.code}} (${{acmg.pts >= 0 ? '+' + acmg.pts : acmg.pts}} pts)</span>
      </span>
      <span style="font-family:var(--mono);font-size:11px;">LR+ = <strong>${{acmg.lr >= 1 ? acmg.lr.toFixed(1) : acmg.lr.toFixed(3)}}</strong> &middot; P<sub>post</sub> = <strong>${{acmg.post.toFixed(2)}}</strong></span>
    </div>
  ` : '';

  const clashCount = geom ? geom.clashes.length : 0;
  const aaCells = entry.s.map(r => {{
    const a = r[0], rAm = r[1], rE2 = r[2], rIf1 = r[4];
    const cns = (rAm !== null && rAm >= 0.564) || (rE2 !== null && rE2 <= -5.0);
    const topCol = cns ? ((rIf1 !== null && rIf1 > -1.5) ? '#c5221f' : '#b06000') : '#00709b';
    return `<button class="aa-cell ${{a===mut?'active':''}}" style="border-top-color:${{topCol}};" onclick="selectMutAA(${{pos}},'${{wt}}','${{a}}')" title="${{wt}}${{pos}}${{a}}">${{a}}</button>`;
  }}).join('');

  const pktDists = [dna, dmet, dprt].filter(x => x !== null);
  const minPktA = pktDists.length ? Math.min(...pktDists) : null;
  const domHit = domainAtPos(gene, pos);
  const domBadge = domHit ? `<span class="tag" style="background:${{domHit.color}}18;color:${{domHit.color}};font-weight:600;">${{domHit.name}}</span>` : '';
  const gInfo = reverseMapVariantToGenomic(gene, pos, wt, mut);
  const genomicBar = gInfo ? `
    <div style="display:flex;justify-content:space-between;align-items:center;gap:6px;flex-wrap:wrap;margin-top:6px;padding:5px 9px;background:var(--canvas);border:1px solid var(--line-soft);border-radius:7px;font-family:var(--mono);font-size:11px;color:var(--ink-2);">
      <span>GRCh38 <strong>${{gInfo.snvVcf}}</strong> &middot; ${{gInfo.cdna}} &middot; Codon ${{gInfo.wtCod}}&rarr;${{gInfo.mutCod}} &middot; Exon ${{gInfo.exon}}/${{gInfo.totalExons}} (${{gInfo.strandSym}})</span>
      <button class="btn-subtle no-print" style="height:21px;padding:0 7px;font-size:10.5px;" onclick="navigator.clipboard.writeText('${{gInfo.snvVcf}}');this.textContent='Copied ✓';setTimeout(()=>this.textContent='Copy VCF',1300)">Copy VCF</button>
    </div>
  ` : '';

  const pocketNote = (dmet !== null && dmet <= 6.0) ? `${{dmet}} Å from catalytic metal`
    : ((dna !== null && dna <= 6.0) ? `${{dna}} Å from bound RNA/DNA` : `${{geom ? geom.caNeighbors8A : '—'}} Cα within 8 Å`);

  const oneLine = wt === mut
    ? `${{wp.name}} at codon ${{pos}} (${{pocketNote}}; pLDDT ${{plddt ?? '—'}}). Pick any amino acid above to model its 3D side chain.`
    : `<strong>${{wp.name}} &rarr; ${{mp.name}}</strong> (${{pocketNote}}${{pdb ? ' in PDB ' + pdb : ''}}) · ${{clashCount === 0 ? '0 steric clashes' : clashCount + ' clash(es) <2.4 Å'}} · TCGA tumours: <strong>${{tn}}</strong>${{cv ? ' · ClinVar: ' + cv : ''}}.`;

  box.innerHTML = `
    <div>
      <div style="display:flex;justify-content:space-between;align-items:center;gap:8px;flex-wrap:wrap;">
        <div style="display:flex;align-items:center;gap:7px;flex-wrap:wrap;">
          <span style="font-size:18px;font-weight:650;letter-spacing:-0.02em;">
            ${{gene}} <code>${{wt}}${{pos}}${{mut}}</code>
          </span>
          <span style="font-size:12.5px;color:var(--ink-3);">p.${{wp.three}}${{pos}}${{mp.three}}</span>
          ${{domBadge}}
        </div>
        <div style="display:flex;align-items:center;gap:6px;flex-wrap:wrap;">
          ${{regimeTag}}
          <button class="btn-subtle no-print" style="height:26px;padding:0 9px;font-size:11.5px;" onclick="shareCurrentVariant(this)" title="Copy direct URL to this 3D variant">Share Link</button>
          <button class="btn-subtle no-print" style="height:26px;padding:0 9px;font-size:11.5px;" onclick="printVariantReport()" title="Print or save 1-page PDF report">Report / PDF</button>
        </div>
      </div>
      ${{genomicBar}}
      ${{acmgBar}}

      <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:6px;margin-top:10px;margin-bottom:-6px;font-size:11px;color:var(--ink-3);">
        <span>19-AA Substitution Strip (click any residue to mutate in 3D):</span>
        <span style="display:inline-flex;gap:9px;">
          <span class="leg-item"><i class="leg-line" style="background:#c5221f;"></i>Active-site</span>
          <span class="leg-item"><i class="leg-line" style="background:#b06000;"></i>Unfolding</span>
          <span class="leg-item"><i class="leg-line" style="background:#00709b;"></i>Neutral</span>
        </span>
      </div>
      <div class="aa-strip">${{aaCells}}</div>

      <div class="metric-tiles">
        <div class="m-tile" data-term="alphamissense">
          <span class="m-lbl">AlphaMissense</span>
          <div class="m-val">${{am !== null ? am.toFixed(3) : '—'}}</div>
          <div class="m-sub">${{am !== null ? (am >= 0.564 ? 'Pathogenic' : (am <= 0.34 ? 'Benign' : 'Ambiguous')) : '—'}}</div>
        </div>
        <div class="m-tile" data-term="esm_if1">
          <span class="m-lbl">ESM-IF1 3D &Delta;logP</span>
          <div class="m-val">${{if1 !== null ? if1.toFixed(2) : '—'}}</div>
          <div class="m-sub">${{if1 !== null ? (if1 <= -1.5 ? 'Unfolding' : 'Fold intact') : '—'}}</div>
        </div>
        <div class="m-tile" data-term="esm2_llr">
          <span class="m-lbl">ESM-2 (3B) &Delta;&ell;</span>
          <div class="m-val">${{e2 !== null ? e2.toFixed(2) : '—'}}</div>
          <div class="m-sub">${{e2 !== null ? (e2 <= -5 ? 'Constrained' : 'Tolerated') : '—'}}</div>
        </div>
        <div class="m-tile" data-term="delta_q">
          <span class="m-lbl">Charge &Delta;q</span>
          <div class="m-val">${{dq >= 0 ? '+' : ''}}${{dq.toFixed(1)}} e</div>
          <div class="m-sub">${{wp.cls}} &rarr; ${{mp.cls}}</div>
        </div>
        <div class="m-tile" data-term="delta_vol">
          <span class="m-lbl">Volume &Delta;V</span>
          <div class="m-val">${{dvol >= 0 ? '+' : ''}}${{dvol.toFixed(0)}} &Aring;&sup3;</div>
          <div class="m-sub" data-term="rotamer_clash">${{clashCount === 0 ? '0 clashes (<2.4Å)' : clashCount + ' clash(es)'}}</div>
        </div>
        <div class="m-tile" data-term="grantham">
          <span class="m-lbl">Grantham D</span>
          <div class="m-val">${{gDist}}</div>
          <div class="m-sub">${{gDist <= 50 ? 'Conservative' : (gDist <= 100 ? 'Moderate' : 'Radical')}}</div>
        </div>
      </div>
    </div>

    <div class="score-bottom">
      <div class="summary-pill">${{oneLine}}</div>
      <div class="radar-box" title="ProtVar-style 5-axis normalized fingerprint: AlphaMissense (AM), ESM-2 constraint (Seq), ESM-IF1 unfolding (Fold), Grantham radicality (Chem), and 3D Pocket proximity (Pocket)">
        ${{buildProtVarRadarSVG(am, e2, if1, gDist, minPktA, radarCol)}}
        <span style="font-size:9.5px;color:var(--ink-3);font-family:var(--mono);margin-top:-2px;">0&rarr;1 Impact Radar</span>
      </div>
    </div>
  `;
}}

function inspectSaturationCodon() {{
  const gene = document.getElementById('lol-gene').value;
  const rawQ = normalizeMutToken(document.getElementById('sat-query').value);
  const box = document.getElementById('sat-codon-detail');
  if (!rawQ) return;
  const gCache = window.SAT_CACHE ? window.SAT_CACHE[gene] : null;
  if (!gCache) {{ ensureSatLoaded(gene, inspectSaturationCodon); return; }}

  const mVar = rawQ.match(/^([A-Z])?(\\d+)([A-Z*])?$/);
  if (!mVar || !gCache[mVar[2]]) return;
  const posStr = mVar[2], pos = parseInt(posStr, 10), entry = gCache[posStr];
  const [wt, pdb, dna, dmet, dprt, plddt] = entry.m;
  const targetAlt = (mVar[3] && mVar[3] !== '*') ? mVar[3] : '';

  let activeSubRow = (targetAlt && targetAlt !== wt) ? (entry.s.find(r => r[0] === targetAlt) || null) : null;
  if (!activeSubRow) activeSubRow = entry.s.slice().sort((a,b) => (b[5] - a[5]) || ((b[1]||0) - (a[1]||0)))[0];
  const mut3D = activeSubRow ? activeSubRow[0] : wt;

  active3DState = {{ gene, pos, wt, mut: mut3D, lastPdbText: active3DState.lastPdbText }};
  dmsCenterPos = pos;
  recordRecentVariant(gene, `${{wt}}${{pos}}${{mut3D}}`);
  updateLollipopActiveMarker(pos);
  if (document.getElementById('exp-dms').classList.contains('active')) renderDmsHeatmap();
  if (document.getElementById('tab-variants').classList.contains('active')) {{
    syncUrlHash(`#variant=${{gene}}:${{wt}}${{pos}}${{mut3D}}`);
  }}
  ensureStruct3DLoaded(gene, () => {{
    renderPropertyDeltaCard(gene, pos, wt, mut3D, entry, activeSubRow);
    refresh3DScene(false);
  }});

  let html = `<div class="card-head">
      <h2>All 19 Substitutions at ${{gene}} ${{wt}}${{pos}}</h2>
      <span class="meta-note">PDB ${{pdb || 'AlphaFold v6'}} · RNA ${{dna ?? '—'}} Å · Metal ${{dmet ?? '—'}} Å</span>
    </div>
    <div class="table-guide no-print">
      <span><strong>Thresholds:</strong> <code>AlphaMissense &ge; 0.564</code> Pathogenic &middot; <code>ESM-2 &le; &minus;5.0</code> Constrained &middot; <code>ESM-IF1 &gt; &minus;1.5</code> Fold-preserving (<span class="leg-item"><i class="dot dot-crimson"></i>Active site</span>) vs <code>&le; &minus;1.5</code> (<span class="leg-item"><i class="dot dot-amber"></i>Unfolding</span>) &middot; <code>Grantham &gt; 100</code> Radical.</span>
      <span class="meta-note">Click <strong>View</strong> to model side chain in 3D &middot; Click <code>&#8597;</code> headers to sort</span>
    </div>
    <div class="table-wrap" style="max-height:420px;">
      <table>
        <thead><tr><th>3D</th><th>Variant</th><th data-term="grantham">Grantham</th><th data-term="delta_q">&Delta;q</th><th data-term="delta_vol">&Delta;V (&Aring;&sup3;)</th><th data-term="alphamissense">AlphaMissense</th><th data-term="esm2_llr">ESM-2</th><th data-term="esm1v_llr">ESM-1v</th><th data-term="esm_if1">ESM-IF1</th><th data-term="mech_regime">Mechanism</th><th>TCGA</th><th>ClinVar</th></tr></thead>
        <tbody>`;
  entry.s.forEach(r => {{
    const [alt, am, e2, e1v, if1, tn, cv] = r;
    const wp = AA_PROPS[wt] || AA_PROPS.A, mp = AA_PROPS[alt] || wp;
    const dq = mp.q - wp.q, dv = mp.vol - wp.vol, gd = granthamDist(wt, alt);
    const cns = (am !== null && am >= 0.564) || (e2 !== null && e2 <= -5.0);
    const regime = cns ? ((if1 !== null && if1 > -1.5) ? tagDot('dot-crimson','Active site') : tagDot('dot-amber','Unfolding')) : tagDot('dot-petrol','Neutral');
    html += `<tr>
      <td><button class="btn-subtle" style="height:24px;padding:0 9px;font-size:11.5px;" onclick="selectMutAA(${{pos}},'${{wt}}','${{alt}}')">View</button></td>
      <td><code>${{wt}}${{pos}}${{alt}}</code></td>
      <td>${{gd}}</td><td>${{dq>=0?'+':''}}${{dq.toFixed(1)}}</td><td>${{dv>=0?'+':''}}${{dv.toFixed(0)}}</td>
      <td>${{am !== null ? am.toFixed(3) : '—'}}</td><td>${{e2 !== null ? e2.toFixed(2) : '—'}}</td>
      <td>${{e1v !== null ? e1v.toFixed(2) : '—'}}</td><td>${{if1 !== null ? if1.toFixed(2) : '—'}}</td>
      <td>${{regime}}</td><td>${{tn > 0 ? '<strong>'+tn+'</strong>' : '0'}}</td><td>${{cv || '—'}}</td>
    </tr>`;
  }});
  box.innerHTML = html + '</tbody></table></div>';
  markSortableHeaders(box);
}}

function tierPill(t) {{
  if (t === '3D_Catalytic_or_Substrate_Pocket_Driver') return tagDot('dot-crimson', '3D pocket');
  if (t === 'Pathogenic_Fold_or_Interface_Missense') return tagDot('dot-amber', 'Pathogenic fold');
  if (t === 'Truncating_LoF') return tagDot('dot-slate', 'Truncating');
  if (t === 'Ambiguous_Missense_VUS') return tagDot('dot-slate', 'VUS');
  if (t === 'Likely_Benign_Passenger_Missense') return tagDot('dot-petrol', 'Benign');
  return tagDot('dot-slate', t);
}}
function mechPill(m) {{
  if (m === 'Fold_Preserving_Catalytic_or_Interface') return tagDot('dot-crimson', 'Active site');
  if (m === 'Thermodynamic_Fold_Destabilizing') return tagDot('dot-amber', 'Unfolding');
  if (m === 'Tolerated_Neutral') return tagDot('dot-petrol', 'Neutral');
  return '—';
}}

let currentFilteredVars = [];
function renderVariants() {{
  const g = document.getElementById('var-gene').value;
  const tier = document.getElementById('var-tier').value;
  const mech = document.getElementById('var-mech').value;
  const q = document.getElementById('var-q').value.trim().toUpperCase();
  currentFilteredVars = ATLAS.variants.filter(v => {{
    if (g !== 'ALL' && v.g !== g) return false;
    if (tier !== 'ALL' && v.tier !== tier) return false;
    if (mech !== 'ALL' && v.mech !== mech) return false;
    if (q && !(`${{v.g}} ${{v.p}} ${{v.cohorts}} ${{v.cv}}`.toUpperCase().includes(q))) return false;
    return true;
  }});
  document.getElementById('var-count').textContent = `${{currentFilteredVars.length}} unique variants (${{currentFilteredVars.reduce((a,b)=>a+b.n,0)}} calls)`;
  document.querySelector('#var-table tbody').innerHTML = currentFilteredVars.slice(0, 250).map(v => {{
    const cleanP = v.p.replace(/^p\\./i, '');
    const jumpArg = /^[A-Z]\\d+[A-Z]$/.test(cleanP) ? cleanP : (v.pos > 0 ? String(v.pos) : '');
    return `<tr>
      <td>${{jumpArg ? `<button class="btn-subtle" style="height:23px;padding:0 8px;font-size:11px;" onclick="openVariantIn3D('${{v.g}}','${{jumpArg}}')">View</button>` : '—'}}</td>
      <td><strong>${{v.g}}</strong></td><td><code>${{v.p}}</code></td><td>${{v.n}}</td><td>${{v.cv || '—'}}</td>
      <td>${{tierPill(v.tier)}}</td><td>${{mechPill(v.mech)}}</td><td><code>${{v.pdb || '—'}}</code></td>
      <td>${{v.dna !== null ? v.dna.toFixed(2) : '—'}}</td><td>${{v.dmet !== null ? v.dmet.toFixed(2) : '—'}}</td>
      <td>${{v.am !== null ? v.am.toFixed(3) : '—'}}</td><td>${{v.esm !== null ? v.esm.toFixed(2) : '—'}}</td>
      <td>${{v.esm1v !== null ? v.esm1v.toFixed(2) : '—'}}</td><td>${{v.if1 !== null ? v.if1.toFixed(2) : '—'}}</td>
      <td>${{v.cohorts}}</td>
    </tr>`;
  }}).join('');
  renderTcgaScatterPlot();
}}

function renderGtexBars() {{
  const g = document.getElementById('gtex-gene').value;
  const vals = ATLAS.gtex_tpm[g] || [];
  const pairs = ATLAS.gtex_tissues.map((t, i) => [t, vals[i] || 0]).sort((a,b) => b[1] - a[1]);
  const mx = Math.max(1, ...pairs.map(x => x[1]));
  const gBox = document.getElementById('gtex-bars');
  gBox.innerHTML = '<table><thead><tr><th>Adult Tissue (54 Sites)</th><th data-term="gtex_tpm">Median TPM</th><th>Relative Level</th></tr></thead><tbody>' +
    pairs.map(([t, v]) => `<tr><td>${{t.replace(/_/g, ' ')}}</td><td><strong>${{v.toFixed(2)}}</strong></td><td><div style="width:${{Math.max(2, (v/mx)*240).toFixed(0)}}px;height:7px;background:var(--accent);border-radius:3px;"></div></td></tr>`).join('') + '</tbody></table>';
  markSortableHeaders(gBox);
}}

/* Render Authentic KaTeX Formula Cards with Symbol Keys & Primary Literature Citations */
function renderFormulas() {{
  const cat = document.getElementById('formula-cat').value;
  const q = (document.getElementById('formula-q').value || '').trim().toLowerCase();
  const list = (ATLAS.formulas || []).filter(f => {{
    if (cat !== 'ALL' && f.cat !== cat) return false;
    const varTxt = (f.vars || []).map(v => v.join(' ')).join(' ');
    if (q && !(`${{f.id}} ${{f.title}} ${{f.summary}} ${{f.cat}} ${{f.citation || ''}} ${{varTxt}}`.toLowerCase().includes(q))) return false;
    return true;
  }});
  const wrap = document.getElementById('formula-cards-wrap');
  wrap.innerHTML = list.map((f, idx) => {{
    const refHtml = (f.refs && f.refs.length)
      ? `<div class="eq-cite"><strong>References:</strong> ${{f.refs.map(r => `<a href="${{r.url}}" target="_blank" rel="noopener">${{r.cite}} &#8599;</a>`).join(' &middot; ')}}</div>`
      : (f.citation ? `<div class="eq-cite"><strong>Reference:</strong> <a href="${{f.doi_url || '#'}}" target="_blank" rel="noopener">${{f.citation}} &#8599;</a></div>` : '');
    return `
    <div class="eq-card" id="${{f.id}}">
      <div>
        <div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:6px;">
          <span class="ver-pill" style="color:var(--accent);background:var(--accent-soft);font-weight:600;">${{f.id}}</span>
          <span class="meta-note">${{f.cat}}</span>
        </div>
        <div style="font-size:14px;font-weight:600;margin-bottom:10px;">${{f.title}}</div>
        <div class="eq-math-box" id="katex-eq-${{idx}}"></div>
        <div class="eq-vars" id="katex-eq-vars-${{idx}}"></div>
      </div>
      <div>
        <div style="font-size:12.5px;color:var(--ink-2);">${{f.summary}}</div>
        ${{refHtml}}
      </div>
    </div>
    `;
  }}).join('');
  list.forEach((f, idx) => {{
    renderLatex(f.latex, document.getElementById(`katex-eq-${{idx}}`), true);
    renderFormulaVars(f.vars, document.getElementById(`katex-eq-vars-${{idx}}`), 'Where (Symbols, Alphabets & Operators)');
  }});
}}

function renderDatasetsCatalogue() {{
  const q = (document.getElementById('ds-q').value || '').trim().toLowerCase();
  const list = (ATLAS.datasets || []).filter(d => !q || (`${{d.file}} ${{d.pk}} ${{d.desc}}`.toLowerCase().includes(q)));
  document.querySelector('#datasets-cat-table tbody').innerHTML = list.map(d => `
    <tr>
      <td><code>${{d.file}}</code></td>
      <td><strong>${{Number(d.rows).toLocaleString()}}</strong> &times; ${{d.cols}}</td>
      <td>${{d.size}}</td><td><code>${{d.pk}}</code></td>
      <td style="white-space:normal;min-width:280px;">${{d.desc}}</td>
    </tr>
  `).join('');
}}

function renderGlossaryCards() {{
  const q = (document.getElementById('gloss-q').value || '').trim().toLowerCase();
  const entries = Object.entries(ATLAS.glossary || {{}})
    .map(([k, v]) => ({{key: k, ...v}}))
    .sort((a, b) => a.title.localeCompare(b.title))
    .filter(g => {{
      const varTxt = (g.vars || []).map(v => v.join(' ')).join(' ');
      return !q || (`${{g.title}} ${{g.cat}} ${{g.meaning}} ${{g.thresholds}} ${{varTxt}}`.toLowerCase().includes(q));
    }});
  document.getElementById('gloss-count').textContent = `${{entries.length}} terms`;
  const wrap = document.getElementById('glossary-cards-wrap');
  wrap.innerHTML = entries.map((g, i) => {{
    const fRef = g.anchor ? FORMULA_BY_ID[g.anchor] : null;
    const citeRow = (fRef && fRef.refs && fRef.refs.length)
      ? `<div class="eq-cite"><span>Ref: ${{fRef.refs.slice(0, 2).map(r => `<a href="${{r.url}}" target="_blank" rel="noopener">${{r.cite}} &#8599;</a>`).join(' &middot; ')}}</span><a href="#eq=${{fRef.id}}" onclick="event.preventDefault();openFormulaTab('${{fRef.id}}');" style="margin-left:auto;">Eq. ${{fRef.id}} &rarr;</a></div>`
      : '';
    return `
    <div class="eq-card">
      <div>
        <div style="display:flex;justify-content:space-between;align-items:baseline;margin-bottom:4px;">
          <strong style="font-size:13.5px;">${{g.title}}</strong>
          <span class="meta-note">${{g.cat}}</span>
        </div>
        <div style="font-size:12.5px;color:var(--ink-2);margin-bottom:10px;">${{g.meaning}}</div>
        <div class="eq-math-box" style="min-height:44px;padding:8px 10px;" id="katex-gl-${{i}}"></div>
        <div class="eq-vars" id="katex-gl-vars-${{i}}"></div>
      </div>
      <div>
        <div class="meta-note">${{g.thresholds}}</div>
        ${{citeRow}}
      </div>
    </div>
    `;
  }}).join('');
  entries.forEach((g, i) => {{
    renderLatex(g.latex, document.getElementById(`katex-gl-${{i}}`), false);
    renderFormulaVars(g.vars, document.getElementById(`katex-gl-vars-${{i}}`), 'Symbols in Formula');
  }});
}}

function renderAllTables() {{
  document.querySelector('#cohort-burden-table tbody').innerHTML = (ATLAS.top_tumours || []).map(r => {{
    const n = Number(r.N), c10 = Number(r.patient_prop_core10_strict);
    return `<tr>
      <td>${{r.rank_core10_strict}}</td>
      <td><strong>${{r.tumour_acronym}}${{r.low_coverage_N_lt_100 === '1' ? '*' : ''}}</strong></td>
      <td>${{n.toLocaleString()}}</td>
      <td><strong>${{(c10 * 100).toFixed(1)}}%</strong> (${{Math.round(c10 * n)}})</td>
      <td>${{(Number(r.patient_prop_extended12_strict) * 100).toFixed(1)}}%</td>
      <td>${{(Number(r.patient_prop_panel14_strict) * 100).toFixed(1)}}%</td>
      <td>${{(Number(r.patient_prop_core10_any_alter) * 100).toFixed(1)}}%</td>
      <td>${{(Number(r.ago1_3_4_1p34_concordant_cna_prop) * 100).toFixed(1)}}%</td>
    </tr>`;
  }}).join('');

  document.querySelector('#study-decoder-table tbody').innerHTML = (ATLAS.study_summary || []).map(s => `
    <tr>
      <td><strong>${{s.tumour_acronym}}${{s.low_coverage_flag_N_lt_100 === '1' ? '*' : ''}}</strong></td>
      <td>${{s.studyName.replace(' (TCGA, PanCancer Atlas)', '')}}</td>
      <td><strong>${{Number(s.intersection_sequenced_cna_n).toLocaleString()}}</strong></td>
      <td>${{s.sampleCount_sequenced}}</td><td>${{s.sampleCount_cna}}</td>
      <td>${{s.sampleCount_mrna_matched_n}}</td><td>${{s.sampleCount_mirnaseq_matched_n}}</td>
      <td>${{s.hypermutated_samples_n}}</td><td>${{s.nonhypermutated_samples_n}}</td>
    </tr>
  `).join('');

  document.querySelector('#mir-bench-table tbody').innerHTML = ATLAS.mir_bench.map(b => `
    <tr>
      <td><strong>${{b.benchmark_id}}</strong></td><td><code>${{b.metric}}</code></td>
      <td>${{b.group_A}} (${{b.n_group_A}})</td><td>${{Number(b.median_group_A).toFixed(3)}}</td>
      <td>${{b.group_B}} (${{b.n_group_B}})</td><td>${{Number(b.median_group_B).toFixed(3)}}</td>
      <td><strong>${{(Number(b.median_shift_A_minus_B)>=0?'+':'') + Number(b.median_shift_A_minus_B).toFixed(3)}}</strong></td>
      <td>${{b.p_value_two_sided}}</td>
    </tr>
  `).join('');

  renderDicerMirTable();

  document.querySelector('#top-axes-table tbody').innerHTML = ATLAS.top_axes.map(ax => `
    <tr>
      <td>${{ax.rank}}</td><td><code>${{ax.matureMiRNA}}</code></td><td><strong>${{ax.targetGeneSymbol}}</strong></td>
      <td>${{ax.n_dual_tumours}}</td><td><strong>${{Number(ax.pearson_r_log2).toFixed(4)}}</strong></td><td>${{ax.t_statistic}}</td>
    </tr>
  `).join('');

  document.querySelector('#clinvar-roc-table tbody').innerHTML = ATLAS.clinvar_roc.map(r => `
    <tr>
      <td><code>${{r.benchmark_subset.replace('ClinVar_','')}}</code></td><td><strong>${{r.predictor}}</strong></td>
      <td>${{r.n_pos}}</td><td>${{r.n_neg}}</td>
      <td><strong>${{Number(r.roc_auc).toFixed(4)}}</strong> [${{Number(r.roc_ci95_low).toFixed(3)}}–${{Number(r.roc_ci95_high).toFixed(3)}}]</td>
      <td>${{Number(r.pr_auc).toFixed(4)}} (${{Number(r.pr_baseline).toFixed(3)}})</td><td>${{r.mann_whitney_p}}</td>
    </tr>
  `).join('');

  document.querySelector('#msk-rep-table tbody').innerHTML = ATLAS.msk_rep.map(m => `
    <tr>
      <td><strong>${{m.geneSymbol}}</strong></td><td>${{Number(m.msk_N_profiled).toLocaleString()}}</td>
      <td><strong>${{(Number(m.msk_mut_freq)*100).toFixed(2)}}%</strong> (${{m.msk_mut_samples_n}})</td>
      <td>${{(Number(m.tcga_mut_freq_N10195)*100).toFixed(2)}}%</td>
      <td>${{(Number(m.msk_nonhypermut_mut_freq)*100).toFixed(2)}}%</td>
      <td>${{(Number(m.msk_truncating_freq)*100).toFixed(2)}}%</td>
      <td><strong>${{(Number(m.msk_3dpocket_or_hotspot_freq)*100).toFixed(2)}}%</strong></td>
      <td>${{(Number(m.msk_primary_mut_freq)*100).toFixed(2)}}% / ${{(Number(m.msk_metastasis_mut_freq)*100).toFixed(2)}}%</td>
    </tr>
  `).join('');

  document.querySelector('#msk-dicer-table tbody').innerHTML = ATLAS.msk_dicer.map(d => `
    <tr>
      <td><strong>${{d.msk_cancer_type}}</strong></td><td>${{d.N_samples}}</td>
      <td>${{d.dicer1_mut_n}} (${{(Number(d.dicer1_mut_freq)*100).toFixed(2)}}%)</td>
      <td><strong>${{d.dicer1_rnase3b_hotspot_n}} (${{(Number(d.dicer1_rnase3b_hotspot_freq)*100).toFixed(2)}}%)</strong></td>
      <td>${{d.dicer1_truncating_n}} (${{(Number(d.dicer1_truncating_freq)*100).toFixed(2)}}%)</td>
    </tr>
  `).join('');

  document.querySelector('#gene-ref-table tbody').innerHTML = ATLAS.panel.map(p => `
    <tr>
      <td><strong>${{p.geneSymbol}}</strong></td>
      <td>${{p.gnomad_pLI !== '' ? Number(p.gnomad_pLI).toFixed(2) : '—'}}</td>
      <td><strong>${{p.gnomad_LOEUF !== '' ? Number(p.gnomad_LOEUF).toFixed(3) : '—'}}</strong></td>
      <td>${{p.gnomad_mis_z !== '' ? Number(p.gnomad_mis_z).toFixed(2) : '—'}}</td>
      <td>${{p.hpa_main_subcellular_location || '—'}}</td>
      <td>${{p.gtex_pan54_median_tpm !== '' ? Number(p.gtex_pan54_median_tpm).toFixed(1) : '—'}}</td>
      <td>${{p.gtex_top_tissue}} (${{Number(p.gtex_top_tissue_tpm||0).toFixed(1)}})</td>
      <td>${{p.gtex_tau_tissue_specificity}}</td>
      <td>${{p.opentargets_sm_tractable === '1' ? tagDot('dot-emerald','Ligandable') : '—'}}</td>
      <td>${{p.clinvar_pathogenic_or_likely_pathogenic_n}} / ${{p.clinvar_total_single_gene_n}}</td>
    </tr>
  `).join('');

  const cpMap = {{}}; ATLAS.cptac.forEach(c => {{ cpMap[c.geneSymbol] = c; }});
  const dmMap = {{}}; ATLAS.depmap.forEach(d => {{ dmMap[d.geneSymbol] = d; }});
  document.querySelector('#consortia-table tbody').innerHTML = ATLAS.panel.map(p => {{
    const g = p.geneSymbol, c = cpMap[g] || {{}}, d = dmMap[g] || {{}};
    return `<tr>
      <td><strong>${{g}}</strong></td><td>${{p.panelRole.replace(/_/g,' ')}}</td><td><code>${{p.pdbComplexIds}}</code></td>
      <td>${{c.spearman_CNA_to_mRNA || '—'}}</td><td>${{c.spearman_CNA_to_Protein || '—'}}</td>
      <td>${{c.post_transcriptional_CNA_attenuation || '—'}}</td>
      <td><strong>${{d.median_chronos_gene_effect}}</strong></td>
      <td>${{(Number(d.prop_dependent_le_m05)*100).toFixed(1)}}%</td>
      <td>${{p.depmapIsCommonEssential === '1' ? tagDot('dot-crimson','Essential') : tagDot('dot-petrol','Buffered')}}</td>
    </tr>`;
  }}).join('');

  document.querySelector('#collat-table tbody').innerHTML = (ATLAS.collateral || []).map(c => `
    <tr>
      <td><code>${{c.test_id.split('_')[0]}}</code></td><td><strong>${{c.crispr_target_gene}}</strong></td>
      <td style="white-space:normal;min-width:260px;">${{c.hypothesis}}</td>
      <td>${{c.n_altered_lines}} (${{Number(c.median_chronos_altered).toFixed(3)}})</td>
      <td>${{c.n_control_lines}} (${{Number(c.median_chronos_control).toFixed(3)}})</td>
      <td><strong>${{(Number(c.chronos_shift_altered_minus_control)>=0?'+':'') + Number(c.chronos_shift_altered_minus_control).toFixed(3)}}</strong></td>
      <td>${{c.p_value_two_sided}}</td>
    </tr>
  `).join('');

  document.querySelector('#surv-table tbody').innerHTML = ATLAS.surv_bench.map(s => `
    <tr style="cursor:pointer;" onclick="selectSurvBenchmark('${{s.test_id}}')" title="Click to plot Kaplan-Meier curve for ${{s.test_id}}">
      <td><strong>${{s.test_id.split('_').slice(0,2).join('_')}}</strong></td><td>${{s.cohort}}</td><td><code>${{s.endpoint}}</code></td>
      <td>${{s.events_altered}}/${{s.n_altered}}</td><td>${{s.events_control}}/${{s.n_control}}</td>
      <td><strong>${{Number(s.hazard_ratio_stratified).toFixed(2)}}</strong> [${{Number(s.hr_ci95_low).toFixed(2)}}–${{Number(s.hr_ci95_high).toFixed(2)}}]</td>
      <td>${{s.p_value_two_sided}}</td>
      <td>${{s.multivar_cox_hr ? '<strong>' + Number(s.multivar_cox_hr).toFixed(2) + '</strong> [' + Number(s.multivar_ci95_low).toFixed(2) + '–' + Number(s.multivar_ci95_high).toFixed(2) + ']' : '—'}}</td>
      <td>${{s.multivar_p_value || '—'}}</td>
    </tr>
  `).join('');

  document.querySelector('#imm-table tbody').innerHTML = ATLAS.imm_bench.map(i => `
    <tr>
      <td><strong>${{i.benchmark_id}}</strong></td><td><code>${{i.immune_or_instability_metric}}</code></td>
      <td>${{i.group_A}} (${{i.n_group_A}})</td><td>${{Number(i.median_group_A).toFixed(2)}}</td>
      <td>${{i.group_B}} (${{i.n_group_B}})</td><td>${{Number(i.median_group_B).toFixed(2)}}</td>
      <td><strong>${{(Number(i.median_shift_A_minus_B)>=0?'+':'') + Number(i.median_shift_A_minus_B).toFixed(2)}}</strong></td>
      <td>${{i.p_value_two_sided}}</td>
    </tr>
  `).join('');

  document.querySelector('#excluded-cands-table tbody').innerHTML = (ATLAS.excluded_cands || []).map(e => `
    <tr><td><strong>${{e.candidateGene}}</strong></td><td><code>${{e.cytoband}}</code></td><td>${{e.molecularFunction}}</td><td style="white-space:normal;">${{e.exclusionRationale}}</td></tr>
  `).join('');

  document.querySelector('#consortia-sources-table tbody').innerHTML = (ATLAS.consortia || []).map(c => `
    <tr><td><strong>${{c.consortium}}</strong></td><td>${{c.scale}}</td><td style="white-space:normal;">${{c.layers}}</td><td><code>${{c.join_key}}</code></td></tr>
  `).join('');

  renderKineticAndTdmdTables();
  renderPediatricAndDrugs();
}}

function renderKineticAndTdmdTables() {{
  const kinTb = document.querySelector('#kinetic-table tbody');
  if (kinTb && ATLAS.kinetic_bench) {{
    kinTb.innerHTML = ATLAS.kinetic_bench.map(k => {{
      const rDec = Number(k.pearson_r_lineage_cna_deconfounded);
      const rRaw = Number(k.pearson_r_raw_pancancer);
      const acc = Number(k.implied_decay_rate_change_pct);
      const isCtrl = k.benchmark_id.includes('Ctrl');
      const col = isCtrl ? '#5f6368' : (rDec < -0.05 ? '#00709b' : '#5f6368');
      return `<tr>
        <td><strong>${{k.benchmark_id.split('_').slice(0, 2).join('_')}}</strong></td>
        <td><code>${{k.matureMiRNA.replace('hsa-', '')}}</code> &rarr; <strong>${{k.targetGeneSymbol}}</strong></td>
        <td><strong>${{Number(k.basal_halflife_h).toFixed(2)}} h</strong></td>
        <td>${{k.targetscan_conserved_sites}}</td>
        <td>${{Number(k.cis_cna_slope_removed).toFixed(2)}}</td>
        <td>${{(rRaw >= 0 ? '+' : '') + rRaw.toFixed(3)}}</td>
        <td><strong style="color:${{col}};">${{(rDec >= 0 ? '+' : '') + rDec.toFixed(4)}}</strong></td>
        <td><strong>${{Number(k.implied_effective_halflife_high_mir_h).toFixed(2)}} h</strong></td>
        <td><strong style="color:${{acc > 5 && !isCtrl ? '#137333' : '#5f6368'}};">${{(acc >= 0 ? '+' : '') + acc.toFixed(1)}}%</strong></td>
        <td>${{k.deconfounded_corr_p}}</td>
      </tr>`;
    }}).join('');
  }}

  const tdTb = document.querySelector('#tdmd-table tbody');
  if (tdTb && ATLAS.tdmd_bench) {{
    tdTb.innerHTML = ATLAS.tdmd_bench.map(t => {{
      const sh = Number(t.guide_depletion_shift_log2);
      const isCtrl = t.tdmd_id.includes('CTRL');
      const col = isCtrl ? '#5f6368' : (sh < 0 ? '#c5221f' : '#00709b');
      return `<tr>
        <td><strong>${{t.tdmd_id.split('_').slice(0, 2).join('_')}}</strong></td>
        <td><strong>${{t.trigger_RNA}}</strong></td>
        <td><code>${{t.guide_miRNA.replace('hsa-', '')}}</code></td>
        <td><code>${{t.passenger_star_miRNA.replace(/hsa-/g, '')}}</code></td>
        <td>${{Number(t.median_guide_passenger_log2_active).toFixed(2)}} (${{t.n_high_trigger_ZSWIM8_intact}})</td>
        <td>${{Number(t.median_guide_passenger_log2_low_trigger).toFixed(2)}} (${{t.n_low_trigger_Q1}})</td>
        <td><strong style="color:${{col}};">${{(sh >= 0 ? '+' : '') + sh.toFixed(3)}}</strong></td>
        <td>${{t.median_in_high_trigger_ZSWIM8_depleted !== '' ? Number(t.median_in_high_trigger_ZSWIM8_depleted).toFixed(2) : '—'}}</td>
        <td>${{Number(t.pearson_r_lineage_deconfounded) !== 0 ? (Number(t.pearson_r_lineage_deconfounded) >= 0 ? '+' : '') + Number(t.pearson_r_lineage_deconfounded).toFixed(4) : '—'}}</td>
        <td><strong>${{t.p_value_two_sided}}</strong></td>
      </tr>`;
    }}).join('');
  }}
  renderHlCatalogTable();
}}

let currentFilteredHlCat = [];
function renderHlCatalogTable() {{
  const roleFlt = (document.getElementById('hl-role-filter') || {{}}).value || 'ALL';
  const q = ((document.getElementById('hl-q') || {{}}).value || '').trim().toLowerCase();
  const rows = (ATLAS.hl_catalog || []).filter(r => {{
    if (roleFlt !== 'ALL' && r.roleCategory !== roleFlt) return false;
    if (q && !(r.geneSymbol.toLowerCase().includes(q) || (r.key_mirna_seed_families || '').toLowerCase().includes(q) || r.roleCategory.toLowerCase().includes(q))) return false;
    return true;
  }});
  currentFilteredHlCat = rows;
  const tb = document.querySelector('#hl-cat-table tbody');
  if (!tb) return;
  tb.innerHTML = rows.map(r => `<tr>
    <td><strong>${{r.geneSymbol}}</strong></td>
    <td><span class="meta-note">${{r.roleCategory.replace(/_/g, ' ')}}</span></td>
    <td><strong>${{r.halflife_hours !== '' ? Number(r.halflife_hours).toFixed(2) + ' h' : '—'}}</strong></td>
    <td>${{r.basal_decay_rate_per_h !== '' ? Number(r.basal_decay_rate_per_h).toFixed(3) : '—'}}</td>
    <td>${{r.n_direct_4sU_assays}}</td>
    <td>${{r.utr3_len_nt !== '' && Number(r.utr3_len_nt) > 0 ? Number(r.utr3_len_nt).toLocaleString() : '—'}}</td>
    <td><strong>${{r.targetscan_conserved_sites}}</strong> (${{r.targetscan_8mer_sites}} / ${{r.targetscan_7mer_m8_sites}})</td>
    <td>${{Number(r.targetscan_best_context_pp) < 0 ? Number(r.targetscan_best_context_pp).toFixed(2) : '—'}}</td>
    <td style="white-space:normal;min-width:210px;font-size:11.5px;">${{escSvg(r.key_mirna_seed_families || '—')}}</td>
  </tr>`).join('');
}}
function exportHlCatalogCSV() {{ downloadCSV('miRBioGenAtlas_mRNA_HalfLife_Catalog.csv', currentFilteredHlCat); }}

function renderKineticDecayPlot() {{
  const box = document.getElementById('kinetic-hl-svg');
  if (!box || !ATLAS.kinetic_bench || !ATLAS.kinetic_bench.length) return;
  const rows = ATLAS.kinetic_bench;
  const catRows = (ATLAS.hl_catalog || []).filter(r => r.halflife_hours !== '' && Number(r.halflife_hours) > 0);
  const deconfMode = (document.getElementById('kin-deconf-mode') || {{}}).value || 'lineage_cna';
  const mirMult = parseFloat((document.getElementById('kin-mir-mult') || {{}}).value || '1.0') || 1.0;
  const bXAxis = (document.getElementById('kin-b-xaxis') || {{}}).value || 'sites';
  const multBadge = document.getElementById('kin-mir-mult-val');
  if (multBadge) multBadge.textContent = mirMult.toFixed(1) + '×';
  const W = 1040, H = 356;

  /* Left Panel A: Basal t1/2 -> Implied High-miRNA Effective t1/2 Dumbbell/Arrow Plot (log2 scale 0.5h..32h) */
  const pAL = 165, pAR = 495, pAT = 36, pAB = 42;
  const pwA = pAR - pAL, phA = H - pAT - pAB;
  const lgLo = Math.log2(0.5), lgHi = Math.log2(32.0);
  const sxA = h => pAL + ((Math.log2(Math.max(0.5, Math.min(32.0, h))) - lgLo) / (lgHi - lgLo)) * pwA;
  const rH = phA / rows.length;

  const modeTitle = deconfMode === 'raw' ? 'Raw Unadjusted (Confounded)'
    : (deconfMode === 'cna_only' ? 'cis-CNA Only (Uncentered)' : 'Lineage + CNA-Deconfounded');
  let svgA = `<text x="${{pAL - 140}}" y="20" font-size="11.5" font-weight="600" fill="#202124">A. ${{modeTitle}} Half-Life Shift (t&#8321;/&#8322;, h)</text>`;
  [0.5, 1, 2, 4, 8, 16, 32].forEach(h => {{
    const x = sxA(h);
    svgA += `<line x1="${{x.toFixed(1)}}" y1="${{pAT}}" x2="${{x.toFixed(1)}}" y2="${{pAT + phA}}" stroke="#eef1f5"/>`;
    svgA += `<text x="${{x.toFixed(1)}}" y="${{pAT + phA + 15}}" font-size="9.5" font-family="monospace" fill="#5f6368" text-anchor="middle">${{h}}h</text>`;
  }});

  rows.forEach((r, i) => {{
    const y = pAT + (i + 0.5) * rH;
    const t0 = Number(r.basal_halflife_h);
    const rVal = deconfMode === 'raw' ? Number(r.pearson_r_raw_pancancer)
      : (deconfMode === 'cna_only' ? Number(r.pearson_r_cna_only) : Number(r.pearson_r_lineage_cna_deconfounded));
    const baseDelta = deconfMode === 'lineage_cna'
      ? Number(r.delta_log2_deconfounded_q4_q1)
      : (deconfMode === 'cna_only' ? Number(r.delta_log2_pancancer_q4_q1) : Number(r.delta_log2_pancancer_q4_q1) + (rVal - Number(r.pearson_r_cna_only)) * 2.2);
    const scaledDelta = Math.max(-2.6, Math.min(1.8, baseDelta * mirMult));
    const t1 = t0 * Math.pow(2, scaledDelta);
    const accelPct = (Math.pow(2, -scaledDelta) - 1) * 100;
    const x0 = sxA(t0), x1 = sxA(t1);
    const isCtrl = r.benchmark_id.includes('Ctrl');
    const col = isCtrl ? '#94a3b8' : (rVal < -0.03 ? '#00709b' : '#d97706');
    const lbl = `${{r.matureMiRNA.replace('hsa-', '').replace('miR-', 'miR')}} → ${{r.targetGeneSymbol}}`;
    svgA += `<text x="${{pAL - 7}}" y="${{(y + 3.5).toFixed(1)}}" font-size="9.8" font-family="monospace" font-weight="600" fill="${{isCtrl ? '#5f6368' : '#202124'}}" text-anchor="end">${{escSvg(lbl)}}</text>`;
    svgA += `<line x1="${{x0.toFixed(1)}}" y1="${{y.toFixed(1)}}" x2="${{x1.toFixed(1)}}" y2="${{y.toFixed(1)}}" stroke="${{col}}" stroke-width="2.2"/>`;
    svgA += `<circle cx="${{x0.toFixed(1)}}" cy="${{y.toFixed(1)}}" r="4" fill="#ffffff" stroke="#64748b" stroke-width="1.6">
      <title>${{escSvg(lbl)}} · Basal 4sU/TimeLapse half-life t1/2 = ${{t0.toFixed(2)}} h (k_deg,0 = ${{r.basal_kdeg_per_h}}/h)</title>
    </circle>`;
    svgA += `<circle cx="${{x1.toFixed(1)}}" cy="${{y.toFixed(1)}}" r="4.6" fill="${{col}}">
      <title>${{escSvg(lbl)}} (${{modeTitle}}, Dose ${{mirMult.toFixed(1)}}x) · Implied t1/2 = ${{t1.toFixed(2)}} h (${{(accelPct>=0?'+':'')+accelPct.toFixed(1)}}% decay rate) · r = ${{rVal.toFixed(4)}} · Deconfounded p = ${{r.deconfounded_corr_p}}</title>
    </circle>`;
    svgA += `<text x="${{pAR + 7}}" y="${{(y + 3.5).toFixed(1)}}" font-size="9.2" font-family="monospace" font-weight="600" fill="${{col}}">r=${{(rVal>=0?'+':'') + rVal.toFixed(2)}}</text>`;
  }});
  svgA += `<rect x="${{pAL}}" y="${{pAT}}" width="${{pwA}}" height="${{phA}}" fill="none" stroke="#dadce0"/>`;
  svgA += `<text x="${{(pAL + pAR) / 2}}" y="${{H - 7}}" font-size="10.5" font-weight="600" fill="#202124" text-anchor="middle">mRNA Half-Life t&#8321;/&#8322; (h, log2 scale &middot; Open = Basal &rarr; Filled = High miRNA)</text>`;

  /* Right Panel B: 126-Gene Catalog Basal Half-Life vs Dynamically Selected X-Axis */
  const pBL = 605, pBR = 1016, pBT = 36, pBB = 42;
  const pwB = pBR - pBL, phB = H - pBT - pBB;
  const syB = h => pBT + phB - ((Math.log2(Math.max(0.8, Math.min(28.0, h))) - Math.log2(0.8)) / (Math.log2(28.0) - Math.log2(0.8))) * phB;

  let sxB, xTicksB, xTitleB;
  if (bXAxis === 'utr') {{
    sxB = u => pBL + ((Math.log10(Math.max(100, Math.min(35000, u || 100))) - 2.0) / 2.55) * pwB;
    xTicksB = [[100, '100nt'], [500, '500nt'], [2000, '2kb'], [10000, '10kb'], [30000, '30kb']];
    xTitleB = "3'UTR Length (nt, log10 scale · Blue=Biogenesis · Violet=ZSWIM8 · Red=Trigger · Green=Target)";
  }} else if (bXAxis === 'ctx') {{
    sxB = c => pBL + ((Math.max(-2.8, Math.min(0.0, c || 0)) + 2.8) / 2.8) * pwB;
    xTicksB = [[-2.5, '-2.5'], [-2.0, '-2.0'], [-1.5, '-1.5'], [-1.0, '-1.0'], [-0.5, '-0.5'], [0, '0.0']];
    xTitleB = "TargetScan v8.0 Best context++ Score (More Negative = Stronger 3'UTR Repression)";
  }} else {{
    sxB = c => pBL + (Math.min(85, Math.max(0, c || 0)) / 85) * pwB;
    xTicksB = [[0, '0'], [20, '20'], [40, '40'], [60, '60'], [80, '80']];
    xTitleB = "TargetScan v8.0 Conserved 3'UTR Seed Sites (Blue=Biogenesis · Violet=ZSWIM8 · Red=Trigger · Green=Target)";
  }}

  let svgB = `<text x="${{pBL}}" y="20" font-size="11.5" font-weight="600" fill="#202124">B. Human 4sU Half-Life vs 3&prime;UTR Regulatory Architecture (126 Genes)</text>`;
  xTicksB.forEach(([val, lbl]) => {{
    const x = sxB(val);
    svgB += `<line x1="${{x.toFixed(1)}}" y1="${{pBT}}" x2="${{x.toFixed(1)}}" y2="${{pBT + phB}}" stroke="#eef1f5"/>`;
    svgB += `<text x="${{x.toFixed(1)}}" y="${{pBT + phB + 15}}" font-size="9.5" font-family="monospace" fill="#5f6368" text-anchor="middle">${{lbl}}</text>`;
  }});
  [1, 2, 4, 8, 16, 26].forEach(h => {{
    const y = syB(h);
    svgB += `<line x1="${{pBL}}" y1="${{y.toFixed(1)}}" x2="${{pBR}}" y2="${{y.toFixed(1)}}" stroke="#eef1f5"/>`;
    svgB += `<text x="${{pBL - 6}}" y="${{(y + 3).toFixed(1)}}" font-size="9.5" font-family="monospace" fill="#5f6368" text-anchor="end">${{h}}h</text>`;
  }});

  const roleCols = {{
    Biogenesis_Machinery: '#00709b',
    TDMD_and_RISC_Decay_Effector: '#7c3aed',
    Endogenous_TDMD_Trigger_RNA: '#c5221f',
    Canonical_miRNA_Target_or_Control: '#137333',
    Top250_PanCancer_Repressed_Target: '#64748b'
  }};
  const calloutGenes = new Set(['MYC', 'ZEB2', 'ZEB1', 'DICER1', 'AGO2', 'ZSWIM8', 'HMGA2', 'PTEN', 'COL3A1', 'FN1', 'GAPDH', 'OIP5-AS1']);
  catRows.forEach(g => {{
    const rawX = bXAxis === 'utr' ? Number(g.utr3_len_nt || 120)
      : (bXAxis === 'ctx' ? Number(g.targetscan_best_context_pp || 0) : Number(g.targetscan_conserved_sites || 0));
    const x = sxB(rawX);
    const y = syB(Number(g.halflife_hours));
    const col = roleCols[g.roleCategory] || '#64748b';
    const isHi = calloutGenes.has(g.geneSymbol);
    svgB += `<circle cx="${{x.toFixed(1)}}" cy="${{y.toFixed(1)}}" r="${{isHi ? 4.9 : 3.5}}" fill="${{col}}" fill-opacity="${{isHi ? '0.92' : '0.60'}}" stroke="#ffffff" stroke-width="0.8" style="cursor:pointer" onclick="document.getElementById('hl-q').value='${{g.geneSymbol}}';renderHlCatalogTable();">
      <title>${{g.geneSymbol}} (${{g.roleCategory.replace(/_/g, ' ')}}) · Basal t1/2 = ${{Number(g.halflife_hours).toFixed(2)}} h · Conserved sites = ${{g.targetscan_conserved_sites}} · 3'UTR = ${{g.utr3_len_nt || '—'}} nt · Best ctx++ = ${{g.targetscan_best_context_pp}} · Click to filter catalog</title>
    </circle>`;
    if (isHi) {{
      const anc = x > pBR - 55 ? 'end' : 'start';
      svgB += `<text x="${{(anc === 'end' ? x - 6 : x + 6).toFixed(1)}}" y="${{(y + 3).toFixed(1)}}" font-size="9.2" font-weight="600" fill="${{col}}" text-anchor="${{anc}}">${{g.geneSymbol}}</text>`;
    }}
  }});
  svgB += `<rect x="${{pBL}}" y="${{pBT}}" width="${{pwB}}" height="${{phB}}" fill="none" stroke="#dadce0"/>`;
  svgB += `<text x="${{(pBL + pBR) / 2}}" y="${{H - 7}}" font-size="10.2" font-weight="600" fill="#202124" text-anchor="middle">${{escSvg(xTitleB)}}</text>`;
  svgB += `<text x="${{pBL - 36}}" y="${{pBT + phB / 2}}" font-size="10.5" font-weight="600" fill="#202124" text-anchor="middle" transform="rotate(-90 ${{pBL - 36}} ${{pBT + phB / 2}})">Basal mRNA Half-Life t&#8321;/&#8322; (h)</text>`;

  box.innerHTML = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${{W}} ${{H}}" width="100%" height="${{H}}">${{svgA}}${{svgB}}</svg>`;
}}

function renderTdmdZswim8Plot() {{
  const box = document.getElementById('tdmd-zswim8-svg');
  if (!box || !ATLAS.tdmd_bench || !ATLAS.tdmd_bench.length) return;
  const viewMode = (document.getElementById('tdmd-view-mode') || {{}}).value || 'shift';
  const showRescueEl = document.getElementById('tdmd-show-rescue');
  const showRescue = showRescueEl ? (showRescueEl.checked !== false) : true;
  const rows = viewMode === 'corr' ? ATLAS.tdmd_bench.filter(t => !t.tdmd_id.includes('Composite')) : ATLAS.tdmd_bench;
  const W = 1040, H = 290, padL = 265, padR = 205, padT = 36, padB = 42;
  const pw = W - padL - padR, ph = H - padT - padB;
  const xLo = viewMode === 'corr' ? -0.34 : -0.70;
  const xHi = viewMode === 'corr' ? 0.12 : 0.25;
  const sx = v => padL + ((Math.max(xLo, Math.min(xHi, v)) - xLo) / (xHi - xLo)) * pw;
  const xZero = sx(0);
  const rH = ph / rows.length;

  let svg = '';
  const ticks = viewMode === 'corr' ? [-0.3, -0.2, -0.1, 0.0, 0.1] : [-0.6, -0.4, -0.2, 0.0, 0.2];
  ticks.forEach(v => {{
    const x = sx(v);
    svg += `<line x1="${{x.toFixed(1)}}" y1="${{padT}}" x2="${{x.toFixed(1)}}" y2="${{padT + ph}}" stroke="${{v === 0 ? '#64748b' : '#eef1f5'}}" ${{v === 0 ? 'stroke-width="1.3" stroke-dasharray="4,3"' : ''}}/>`;
    svg += `<text x="${{x.toFixed(1)}}" y="${{padT + ph + 15}}" font-size="9.8" font-family="monospace" fill="#5f6368" text-anchor="middle">${{v > 0 ? '+' + v.toFixed(1) : v.toFixed(1)}}</text>`;
  }});

  rows.forEach((t, i) => {{
    const y = padT + i * rH + 4;
    const ym = y + (rH - 8) / 2;
    const isCtrl = t.tdmd_id.includes('CTRL');
    const lbl = `${{t.trigger_RNA}} → ${{t.guide_miRNA.replace('hsa-', '')}}`;
    svg += `<text x="${{padL - 9}}" y="${{(ym + 3.5).toFixed(1)}}" font-size="10.2" font-family="monospace" font-weight="600" fill="${{isCtrl ? '#5f6368' : '#202124'}}" text-anchor="end">${{escSvg(lbl)}}</text>`;

    if (viewMode === 'corr') {{
      const rWs = Number(t.pearson_r_lineage_deconfounded || 0);
      const rRaw = Number(t.pearson_r_pancancer_raw || 0);
      const bh = (rH - 10) / 2;
      const xW = sx(rWs), xR = sx(rRaw);
      svg += `<rect x="${{Math.min(xZero, xW).toFixed(1)}}" y="${{y.toFixed(1)}}" width="${{Math.max(2, Math.abs(xW - xZero)).toFixed(1)}}" height="${{bh.toFixed(1)}}" rx="2" fill="${{isCtrl ? '#00709b' : '#c5221f'}}" fill-opacity="0.86">
        <title>${{escSvg(lbl)}} · Lineage-Deconfounded Pearson r = ${{rWs.toFixed(4)}} (p = ${{t.deconfounded_corr_p}})</title>
      </rect>`;
      svg += `<rect x="${{Math.min(xZero, xR).toFixed(1)}}" y="${{(y + bh + 2).toFixed(1)}}" width="${{Math.max(2, Math.abs(xR - xZero)).toFixed(1)}}" height="${{bh.toFixed(1)}}" rx="2" fill="#94a3b8" fill-opacity="0.65">
        <title>${{escSvg(lbl)}} · Raw Unadjusted Pan-Cancer r = ${{rRaw.toFixed(4)}} (lineage-confounded)</title>
      </rect>`;
      svg += `<text x="${{(padL + pw + 8).toFixed(1)}}" y="${{(ym + 3.5).toFixed(1)}}" font-size="9.4" font-family="monospace" font-weight="600" fill="${{isCtrl ? '#00709b' : '#c5221f'}}">adj r=${{(rWs>=0?'+':'')+rWs.toFixed(3)}} (raw ${{(rRaw>=0?'+':'')+rRaw.toFixed(2)}})</text>`;
    }} else {{
      const sh = Number(t.guide_depletion_shift_log2);
      const col = isCtrl ? '#94a3b8' : '#c5221f';
      const x1 = sx(sh);
      const bx = Math.min(xZero, x1), bw = Math.max(2, Math.abs(x1 - xZero));
      svg += `<rect x="${{bx.toFixed(1)}}" y="${{y.toFixed(1)}}" width="${{bw.toFixed(1)}}" height="${{(rH - 8).toFixed(1)}}" rx="3" fill="${{col}}" fill-opacity="0.80">
        <title>${{escSvg(t.mechanism_note)}} · Active TDMD Guide:Passenger Shift = ${{sh.toFixed(3)}} log2 (p = ${{t.p_value_two_sided}})</title>
      </rect>`;
      if (showRescue && !isCtrl && t.median_in_high_trigger_ZSWIM8_depleted !== '' && !t.tdmd_id.includes('Composite')) {{
        const zDepShift = Number(t.median_in_high_trigger_ZSWIM8_depleted) - Number(t.median_guide_passenger_log2_low_trigger);
        const xz = sx(zDepShift);
        svg += `<polygon points="${{xz.toFixed(1)}},${{(ym - 5).toFixed(1)}} ${{(xz + 5).toFixed(1)}},${{ym.toFixed(1)}} ${{xz.toFixed(1)}},${{(ym + 5).toFixed(1)}} ${{(xz - 5).toFixed(1)}},${{ym.toFixed(1)}}" fill="#d97706" stroke="#ffffff" stroke-width="1">
          <title>10q22.2 ZSWIM8 Loss / Low-ZSWIM8 Rescue inside High-Trigger Tumours · Shift attenuates from ${{sh.toFixed(3)}} to ${{zDepShift.toFixed(3)}} log2</title>
        </polygon>`;
      }}
      svg += `<text x="${{(padL + pw + 8).toFixed(1)}}" y="${{(ym + 3.5).toFixed(1)}}" font-size="9.6" font-family="monospace" font-weight="600" fill="${{col}}">${{(sh >= 0 ? '+' : '') + sh.toFixed(3)}} &middot; p=${{t.p_value_two_sided}}</text>`;
    }}
  }});

  const topHeading = viewMode === 'corr'
    ? 'Lineage-Deconfounded (Crimson/Blue) vs Raw Unadjusted (Gray) Trigger-to-Guide:Passenger Correlation'
    : 'Within-Hairpin Guide : Passenger (*) Depletion Shift (&Delta;log2, Active TDMD vs Low Trigger &middot; Amber Diamond = ZSWIM8-Loss Rescue)';
  const botAxis = viewMode === 'corr'
    ? 'Pearson r Across N = 9,353 Tumours (Lineage Deconfounding Eliminates Brain Artifact in CYRANO -> let-7a Control)'
    : '&Delta;log2((Guide RPM + 1) / (Passenger* RPM + 1)) &middot; Negative = Selective Mature Guide Destruction (Eq. F21)';

  box.innerHTML = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${{W}} ${{H}}" width="100%" height="${{H}}">
    <text x="${{padL}}" y="20" font-size="11.5" font-weight="600" fill="#202124">${{topHeading}}</text>
    ${{svg}}
    <rect x="${{padL}}" y="${{padT}}" width="${{pw}}" height="${{ph}}" fill="none" stroke="#dadce0"/>
    <text x="${{padL + pw / 2}}" y="${{H - 7}}" font-size="10.5" font-weight="600" fill="#202124" text-anchor="middle">${{botAxis}}</text>
  </svg>`;
}}

function renderPediatricAndDrugs() {{
  const pedTb = document.querySelector('#ped-cohort-table tbody');
  if (pedTb) {{
    pedTb.innerHTML = (ATLAS.ped_cohorts || []).map(c => `<tr>
      <td><code>${{c.studyId}}</code></td>
      <td><strong>${{c.cohortName}}</strong></td>
      <td><strong>${{Number(c.n_sequenced).toLocaleString()}}</strong></td>
      <td>${{c.n_cna_profiled && Number(c.n_cna_profiled) > 0 ? Number(c.n_cna_profiled).toLocaleString() : '—'}}</td>
      <td><strong>${{Number(c.core10_mut_pct).toFixed(2)}}%</strong> (${{c.core10_mut_n}})</td>
      <td>${{Number(c.microprocessor_DROSHA_DGCR8_mut_n) > 0 ? '<strong>' + c.microprocessor_DROSHA_DGCR8_mut_n + '</strong>' : '0'}}</td>
      <td>${{c.dicer1_mut_n}}</td>
      <td><strong>${{c.core10_3d_pocket_mut_n}}</strong></td>
      <td>${{c.tp53_mut_n}}</td>
      <td>${{c.lin28b_6q_gain_pct !== '' ? c.lin28b_6q_gain_pct + '% (' + c.lin28b_6q_gain_n + ')' : '—'}}</td>
    </tr>`).join('');
  }}

  const pvTb = document.querySelector('#ped-var-table tbody');
  if (pvTb) {{
    pvTb.innerHTML = (ATLAS.ped_vars || []).map(v => {{
      const mPos = String(v.proteinChange || '').match(/^[A-Z](\\d+)[A-Z*]$/);
      const jumpTok = /^[A-Z]\\d+[A-Z]$/.test(v.proteinChange) ? v.proteinChange : (mPos ? mPos[1] : '');
      const cls = /PVS1/.test(v.clingenAcmg) ? 'acmg-pvs1' : (/PP3_Strong/.test(v.clingenAcmg) ? 'acmg-strong' : (/Mod|PM1/.test(v.clingenAcmg) ? 'acmg-mod' : (/BP4_Strong/.test(v.clingenAcmg) ? 'acmg-bstrong' : (/BP4/.test(v.clingenAcmg) ? 'acmg-bmod' : 'acmg-ind'))));
      return `<tr>
        <td>${{jumpTok ? `<button class="btn-subtle" style="height:23px;padding:0 8px;font-size:11px;" onclick="openVariantIn3D('${{v.geneSymbol}}','${{jumpTok}}')">View</button>` : '—'}}</td>
        <td><strong>${{v.geneSymbol}}</strong></td>
        <td><code>${{v.proteinChange}}</code></td>
        <td><strong>${{v.pediatricCount_N3511}}</strong></td>
        <td><span class="acmg-pill ${{cls}}">${{v.clingenAcmg}}</span></td>
        <td>${{mechPill(v.mechanismClass)}}</td>
        <td><code>${{v.pdbComplexId || '—'}}</code></td>
        <td>${{v.distRNA_A !== '' ? v.distRNA_A : '—'}}</td>
        <td>${{v.distMetal_A !== '' ? v.distMetal_A : '—'}}</td>
        <td>${{v.alphamissenseScore !== '' ? Number(v.alphamissenseScore).toFixed(3) : '—'}}</td>
        <td>${{v.esm_if1_3d_dlogp !== '' ? Number(v.esm_if1_3d_dlogp).toFixed(2) : '—'}}</td>
        <td>${{v.topHistologies}}</td>
      </tr>`;
    }}).join('');
  }}
  renderPharmacogenomicBars();
}}

function renderPharmacogenomicBars() {{
  const flt = (document.getElementById('pgx-filter') || {{}}).value || 'ALL';
  const allRows = ATLAS.pgx_bench || [];
  const rows = allRows.filter(r => {{
    if (flt === 'ALL') return r.benchmark_id !== 'PGX_CTRL_TP53_Mut_vs_WT';
    if (flt === 'CTRL') return true;
    return r.biomarker_stratum.includes(flt);
  }});
  const barBox = document.getElementById('pgx-bars-wrap');
  if (barBox) {{
    const sensRows = rows.filter(r => Number(r.fold_ic50_ratio) < 1.0).slice(0, 10);
    barBox.innerHTML = sensRows.map((r, i) => {{
      const foldSens = 1.0 / Math.max(0.08, Number(r.fold_ic50_ratio));
      const pct = Math.min(100, Math.max(16, (Math.log2(foldSens) / Math.log2(9.5)) * 100));
      const alpha = (0.28 - (i / 14) * 0.14).toFixed(2);
      return `<div class="enrichr-row" style="cursor:pointer;" onclick="selectPgxCompound('${{r.benchmark_id}}')" title="Click to plot cell-line IC50 distribution for ${{r.compound}}">
        <div class="enrichr-fill" style="width:${{pct.toFixed(1)}}%;background:linear-gradient(90deg, rgba(0,112,155,${{alpha}}) 0%, rgba(19,115,51,0.10) 100%);"></div>
        <span class="enrichr-lbl"><strong>${{r.compound}}</strong> &middot; <span style="color:var(--ink-2);">${{r.molecular_target}}</span> <span class="meta-note">[${{r.biomarker_stratum.split(' ')[0]}}]</span></span>
        <span class="enrichr-val" style="font-family:var(--mono);font-size:11.5px;"><strong>${{foldSens.toFixed(1)}}&times;</strong> lower IC50 &middot; adj p = <strong>${{r.lineage_adj_p_value}}</strong></span>
      </div>`;
    }}).join('');
  }}
  const tb = document.querySelector('#pgx-table tbody');
  if (tb) {{
    tb.innerHTML = rows.map(r => `<tr style="cursor:pointer;" onclick="selectPgxCompound('${{r.benchmark_id}}')" title="Click to plot cell-line IC50 distribution for ${{r.compound}}">
      <td><strong>${{r.biomarker_stratum}}</strong></td>
      <td><code>${{r.compound}}</code></td>
      <td>${{r.molecular_target}}</td>
      <td>${{r.n_altered}} (<strong>${{Number(r.median_ic50_uM_altered).toFixed(2)}}</strong>)</td>
      <td>${{r.n_control}} (${{Number(r.median_ic50_uM_control).toFixed(2)}})</td>
      <td><strong>${{Number(r.fold_ic50_ratio).toFixed(2)}}&times;</strong></td>
      <td>${{(Number(r.delta_auc)>=0?'+':'') + Number(r.delta_auc).toFixed(3)}}</td>
      <td>${{r.p_value_two_sided}}</td>
      <td><strong>${{r.lineage_adj_p_value}}</strong></td>
    </tr>`).join('');
  }}
  const selEl = document.getElementById('pgx-compound-sel');
  if (selEl && rows.length && !rows.some(r => r.benchmark_id === selEl.value)) {{
    selEl.value = rows[0].benchmark_id;
    renderPgxBoxPlot(rows[0].benchmark_id);
  }}
}}

/* Interactive Small-RNA DICER1 5p:3p Strand-Collapse SVG Strip Plot */
let selectedDicerSample = '';
function renderDicerMirTable(filterClass) {{
  const rows = [...ATLAS.dicer_pts]
    .filter(d => !filterClass || d.c === filterClass)
    .sort((a,b) => a.d53 - b.d53);
  document.querySelector('#dicer-mir-table tbody').innerHTML = rows.map(d => `
    <tr id="dicer-row-${{d.s}}" class="${{selectedDicerSample===d.s?'row-flash':''}}">
      <td><code>${{d.s}}</code></td><td><strong>${{d.t}}</strong></td>
      <td>${{d.c === 'DICER1_RNaseIIIb_3D_Catalytic_Pocket' ? tagDot('dot-crimson','RNase IIIb pocket') : d.c.replace('DICER1_','')}}</td>
      <td><strong>${{d.d53.toFixed(3)}}</strong></td>
      <td>${{d.f5 !== null ? d.f5.toFixed(3) : '—'}}</td>
      <td>${{d.l7z !== null && d.l7z !== undefined ? (d.l7z>=0?'+':'') + d.l7z.toFixed(2) : '—'}}</td>
    </tr>
  `).join('');
}}

function selectDicerDot(sampleId) {{
  selectedDicerSample = sampleId;
  document.getElementById('dicer-reset-btn').style.display = 'inline-block';
  renderDicerMirTable('');
  const rowEl = document.getElementById('dicer-row-' + sampleId);
  if (rowEl) rowEl.scrollIntoView({{behavior: 'smooth', block: 'center'}});
}}

function filterDicerByClass(cls) {{
  selectedDicerSample = '';
  document.getElementById('dicer-reset-btn').style.display = 'inline-block';
  renderDicerMirTable(cls);
}}

function resetDicerSelection() {{
  selectedDicerSample = '';
  document.getElementById('dicer-reset-btn').style.display = 'none';
  renderDicerMirTable('');
}}

function renderDicerStripPlot() {{
  const wrap = document.getElementById('dicer-svg-plot');
  if (!wrap || !ATLAS.dicer_pts || !ATLAS.dicer_pts.length) return;

  const groups = [
    {{ key: 'DICER1_RNaseIIIb_3D_Catalytic_Pocket', label: 'RNase IIIb 3D Pocket', color: '#c5221f' }},
    {{ key: 'DICER1_Truncating_LoF', label: 'Truncating LoF', color: '#4b5563' }},
    {{ key: 'DICER1_Other_Pathogenic_Missense', label: 'Pathogenic Fold / Interface', color: '#b06000' }},
    {{ key: 'DICER1_Ambiguous_or_Benign_Missense', label: 'Benign / Passenger VUS', color: '#00709b' }}
  ];
  const knownKeys = new Set(groups.map(g => g.key));
  const extraKeys = [...new Set(ATLAS.dicer_pts.map(d => d.c))].filter(k => !knownKeys.has(k));
  extraKeys.forEach(k => groups.push({{ key: k, label: k.replace(/^DICER1_/, '').replace(/_/g, ' '), color: '#00709b' }}));
  const activeGroups = groups.filter(g => ATLAS.dicer_pts.some(d => d.c === g.key));

  const W = 1360, rowH = 44, topPad = 32, botPad = 48, padL = 220, padR = 40;
  const H = topPad + activeGroups.length * rowH + botPad;
  const minX = -2.4, maxX = 1.6;
  const xOf = v => padL + ((Math.min(maxX, Math.max(minX, v)) - minX) / (maxX - minX)) * (W - padL - padR);
  const wtMed = 0.475;

  let svg = `<svg viewBox="0 0 ${{W}} ${{H}}" width="100%" height="${{H}}">`;
  [-2.0, -1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5].forEach(tk => {{
    const x = xOf(tk).toFixed(1);
    svg += `<line x1="${{x}}" y1="${{topPad - 8}}" x2="${{x}}" y2="${{H - botPad}}" stroke="${{tk === 0.0 ? '#cbd5e1' : '#ebeef2'}}" stroke-width="${{tk === 0.0 ? '1.3' : '1'}}"/>`;
    svg += `<text x="${{x}}" y="${{H - 26}}" font-size="10.5" fill="#80868b" text-anchor="middle">${{tk >= 0 ? '+' + tk.toFixed(1) : tk.toFixed(1)}}</text>`;
  }});
  svg += `<text x="${{xOf(-1.6).toFixed(1)}}" y="${{H - 8}}" font-size="10.5" font-weight="600" fill="#c5221f" text-anchor="middle">&larr; Selective 5p Cleavage Collapse (&lt; 0)</text>`;
  svg += `<text x="${{xOf(0.0).toFixed(1)}}" y="${{H - 8}}" font-size="10.5" fill="#5f6368" text-anchor="middle">Mean Duplex log&#8322;((RPM&#8325;&#8346;+1)/(RPM&#8323;&#8346;+1))</text>`;
  svg += `<text x="${{xOf(1.05).toFixed(1)}}" y="${{H - 8}}" font-size="10.5" font-weight="600" fill="#137333" text-anchor="middle">Canonical 5p Strand Dominance (&gt; 0) &rarr;</text>`;

  const xWt = xOf(wtMed).toFixed(1);
  svg += `<line x1="${{xWt}}" y1="${{topPad - 12}}" x2="${{xWt}}" y2="${{H - botPad}}" stroke="#137333" stroke-width="1.5" stroke-dasharray="4,3"/>`;
  svg += `<text x="${{xWt}}" y="16" font-size="10.5" font-weight="600" fill="#137333" text-anchor="middle">Wild-Type Median (+0.475, n = 9,129)</text>`;

  activeGroups.forEach((grp, idx) => {{
    const yMid = topPad + idx * rowH + rowH * 0.5;
    const pts = ATLAS.dicer_pts.filter(d => d.c === grp.key).sort((a,b) => a.d53 - b.d53);
    const med = pts.length ? pts[Math.floor(pts.length / 2)].d53 : 0;
    svg += `<line x1="${{padL}}" y1="${{yMid}}" x2="${{W - padR}}" y2="${{yMid}}" stroke="#f1f3f5" stroke-width="1"/>`;
    svg += `<text x="${{padL - 14}}" y="${{yMid + 4}}" font-size="12" font-weight="600" fill="#202124" text-anchor="end" style="cursor:pointer;" onclick="filterDicerByClass('${{grp.key}}')">${{grp.label}} (n=${{pts.length}})</text>`;
    const xm = xOf(med).toFixed(1);
    svg += `<line x1="${{xm}}" y1="${{yMid - 12}}" x2="${{xm}}" y2="${{yMid + 12}}" stroke="${{grp.color}}" stroke-width="2.6"/>`;
    pts.forEach((d, j) => {{
      const jitter = ((j % 5) - 2) * 3.4;
      const cx = xOf(d.d53).toFixed(1);
      const cy = (yMid + jitter).toFixed(1);
      svg += `<circle cx="${{cx}}" cy="${{cy}}" r="4.6" fill="${{grp.color}}" fill-opacity="0.78" stroke="#ffffff" stroke-width="0.9" style="cursor:pointer;" onclick="selectDicerDot('${{d.s}}')">
        <title>${{d.s}} (${{d.t}}) · ${{grp.label}} · log2(5p/3p) = ${{d.d53.toFixed(3)}}${{d.l7z!==null?' · let-7 Z = '+d.l7z.toFixed(2):''}}</title>
      </circle>`;
    }});
  }});
  svg += `</svg>
  <div class="plot-legend">
    <span class="leg-item"><i class="swatch" style="background:#c5221f;margin:0;"></i>Circle = 1 TCGA tumour (click dot to jump to sample row)</span>
    <span class="leg-item"><span style="font-weight:800;color:#202124;">&#9475;</span>Thick vertical bar = Class median</span>
    <span class="leg-item"><i class="leg-line" style="border-top:2px dashed #137333;height:0;width:14px;"></i>Pan-cancer wild-type median (+0.475, n = 9,129)</span>
    <span class="leg-item">Click any left-hand class label to filter table</span>
  </div>`;
  wrap.innerHTML = svg;
}}

/* Paste-a-List Batch Variant Triage + ClinGen ACMG Calibration + Two-Hit DICER1 Syndrome Detector */
let currentBatchRows = [];
function openBatchTriage() {{
  switchTab('tab-variants', document.getElementById('btn-tab-variants'));
  switchSub('exp-sub', 'exp-batch', document.getElementById('seg-exp-batch'));
  if (!document.getElementById('batch-input').value.trim()) loadBatchExample('twohit');
  document.getElementById('exp-batch').scrollIntoView({{behavior: 'smooth', block: 'start'}});
}}

function loadBatchExample(preset) {{
  if (preset === 'mendelian') {{
    document.getElementById('batch-input').value = [
      '##fileformat=VCFv4.2',
      '##reference=GRCh38',
      '##sample=DiseaseAgnostic_Mendelian_and_TwoHit_Demo',
      '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO',
      'chr8\t140544242\t.\tC\tT\t.\tPASS\tGENE=AGO2;CONTEXT=Mendelian_Lessel_Kreienkamp_Syndrome_p.Gly604Arg',
      'chr14\t95132572\t.\tG\tA\t.\tPASS\tGENE=DICER1;HGVSp=p.Gln84Ter;CONTEXT=Truncating_LoF_Hit1',
      'chr14\t95094139\trs121909225\tC\tT\t.\tPASS\tGENE=DICER1;HGVSp=p.Glu1705Lys;CONTEXT=RNaseIIIb_Pocket_Hit2',
      'chr5\t31409348\t.\tC\tT\t.\tPASS\tGENE=DROSHA;HGVSp=p.Glu1147Lys;CONTEXT=Microprocessor_Metal_Pocket',
      'chr14\t95108998\t.\tT\tC\t.\tPASS\tGENE=DICER1;HGVSp=p.Lys868Arg;CONTEXT=Benign_Polymorphism'
    ].join('\\n');
  }} else if (preset === 'pathway') {{
    document.getElementById('batch-input').value = [
      '##fileformat=VCFv4.2',
      '##reference=GRCh38',
      '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO',
      'chr14\t95094139\t.\tC\tT\t.\tPASS\tGENE=DICER1;HGVSp=p.Glu1705Lys',
      'chr14\t95090846\t.\tC\tA\t.\tPASS\tGENE=DICER1;HGVSp=p.Asp1810Tyr',
      'chr5\t31409348\t.\tC\tT\t.\tPASS\tGENE=DROSHA;HGVSp=p.Glu1147Lys',
      'chr17\t7675088\t.\tC\tT\t.\tPASS\tGENE=TP53;HGVSp=p.Arg175His',
      'chr14\t95108998\t.\tT\tC\t.\tPASS\tGENE=DICER1;HGVSp=p.Lys868Arg'
    ].join('\\n');
  }} else {{
    document.getElementById('batch-input').value = [
      '##fileformat=VCFv4.2',
      '##reference=GRCh38',
      '##sample=TwoHit_DICER1_Syndrome_Demo',
      '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO',
      'chr14\t95132572\t.\tG\tA\t.\tPASS\tGENE=DICER1;HGVSp=p.Gln84Ter;ORIGIN=Germline_LoF',
      'chr14\t95094139\t.\tC\tT\t.\tPASS\tGENE=DICER1;HGVSp=p.Glu1705Lys;ORIGIN=Somatic_RNaseIIIb',
      'chr5\t31409348\t.\tC\tT\t.\tPASS\tGENE=DROSHA;HGVSp=p.Glu1147Lys',
      'chr14\t95108998\t.\tT\tC\t.\tPASS\tGENE=DICER1;HGVSp=p.Lys868Arg;ORIGIN=Benign_Polymorphism'
    ].join('\\n');
  }}
  runBatchTriage();
}}

function handleBatchFileSelect(files) {{
  if (!files || !files.length) return;
  const f = files[0];
  if (!/\\.vcf$/i.test(f.name || '')) {{
    document.getElementById('batch-summary').textContent = 'Rejected: Only uncompressed .vcf files are accepted for file upload.';
    return;
  }}
  const reader = new FileReader();
  reader.onload = ev => {{
    const txt = String(ev.target.result || '');
    const lines = txt.split(/\\r?\\n/).filter(l => l.trim() && !l.startsWith('#'));
    const kept = [];
    for (let i = 0; i < lines.length && kept.length < 300; i++) {{
      const u = resolveUniversalVariantQuery(lines[i]);
      if (u && !u.skipVcfNonPanel) kept.push(lines[i]);
    }}
    document.getElementById('batch-input').value = kept.join('\\n');
    if (!kept.length) {{
      document.getElementById('batch-summary').textContent = `Parsed ${{f.name}}: 0 coding SNVs overlapped the 15-gene panel.`;
      return;
    }}
    runBatchTriage();
  }};
  reader.readAsText(f);
}}

function handleBatchFileDrop(ev) {{
  ev.preventDefault();
  if (ev.dataTransfer && ev.dataTransfer.files && ev.dataTransfer.files.length) {{
    handleBatchFileSelect(ev.dataTransfer.files);
  }}
}}

function clearBatchTriage() {{
  document.getElementById('batch-input').value = '';
  document.getElementById('batch-summary').textContent = '';
  const synEl = document.getElementById('vcf-syndrome-banner');
  if (synEl) {{ synEl.style.display = 'none'; synEl.innerHTML = ''; }}
  document.querySelector('#batch-table tbody').innerHTML = '';
  currentBatchRows = [];
}}

const DICER1_HOTSPOT_CODONS = new Set([1344, 1705, 1709, 1809, 1810, 1813]);
const MICROPROC_HOTSPOTS = {{ DROSHA: new Set([1147, 1151, 1187, 1217, 1220]), DGCR8: new Set([518]) }};

function renderVcfClinicalAlerts(rows) {{
  const box = document.getElementById('vcf-syndrome-banner');
  if (!box) return;
  const dicerRows = rows.filter(r => r.gene === 'DICER1' && r.variant);
  const dicerHotspots = dicerRows.filter(r =>
    r.alt !== '*' && (DICER1_HOTSPOT_CODONS.has(r.pos) || (r.in_pocket && r.acmg_pts >= 4 && (r.esm_if1_3d_dlogp === null || r.esm_if1_3d_dlogp > -1.5)))
  );
  const dicerSecondHits = dicerRows.filter(r =>
    !dicerHotspots.includes(r) && (r.alt === '*' || r.acmg_pts >= 4)
  );
  const microHits = rows.filter(r => MICROPROC_HOTSPOTS[r.gene] && MICROPROC_HOTSPOTS[r.gene].has(r.pos) && r.acmg_pts >= 2);
  const agoGermlineHits = rows.filter(r => (r.gene === 'AGO1' || r.gene === 'AGO2') && r.acmg_pts >= 4);

  const notes = [];
  let primaryAlert = false;
  if (dicerHotspots.length && dicerSecondHits.length) {{
    primaryAlert = true;
    notes.push(`<div><strong style="color:var(--crimson);">Two-Hit <em>DICER1</em> Tumour Syndrome Pattern Detected:</strong> Compound loss-of-function/second hit (<code>${{dicerSecondHits.map(x => 'DICER1 ' + x.variant).join(', ')}}</code>) paired with fold-preserving RNase IIIb/IIIa catalytic hotspot (<code>${{dicerHotspots.map(x => 'DICER1 ' + x.variant).join(', ')}}</code>). Retains 3p miRNA processing while abolishing 5p <em>let-7</em> cleavage (pleuropulmonary blastoma, Sertoli&ndash;Leydig, thyroid/pineal spectrum; <a href="https://doi.org/10.1126/science.1174334" target="_blank" rel="noopener" style="color:var(--accent);">Hill et al., Science 2009 &#8599;</a>).</div>`);
  }} else if (dicerHotspots.length) {{
    notes.push(`<div><strong>Single-Hit <em>DICER1</em> RNase IIIb Catalytic Hotspot Detected (<code>${{dicerHotspots.map(x => x.variant).join(', ')}}</code>):</strong> No second coding <em>DICER1</em> SNV found in this input; evaluate constitutional DNA and exon-level CNVs for an occult germline truncating allele or somatic mosaicism.</div>`);
  }}
  if (microHits.length) {{
    primaryAlert = true;
    notes.push(`<div><strong>Nuclear Microprocessor Catalytic Hotspot (<code>${{microHits.map(x => x.gene + ' ' + x.variant).join(', ')}}</code>):</strong> Active-site metal/dsRBD1 mutation in Cryo-EM complex <code>PDB 9ASM</code> impairing pri-miRNA cropping.</div>`);
  }}
  if (agoGermlineHits.length) {{
    notes.push(`<div><strong>Constrained Argonaute Variant (<code>${{agoGermlineHits.map(x => x.gene + ' ' + x.variant).join(', ')}}</code>):</strong> High-evidence allele in severely missense-depleted <em>AGO1/AGO2</em> (gnomAD Z = +7.15 / +7.97; Lessel&ndash;Kreienkamp neurodevelopmental locus).</div>`);
  }}

  if (!notes.length) {{
    box.style.display = 'none';
    box.innerHTML = '';
    return;
  }}
  box.className = 'syndrome-banner' + (primaryAlert ? '' : ' info-tone');
  box.style.display = 'block';
  box.innerHTML = notes.join('<div style="height:5px;"></div>');
}}

function parseBatchLines(rawText) {{
  const lines = (rawText || '').split(/\\r?\\n/);
  const tokens = [];
  lines.forEach(ln => {{
    const t = ln.trim();
    if (!t || t.startsWith('#')) return;
    if (t.includes('\\t')) tokens.push(t);
    else t.split(/[,;]+/).map(x => x.trim()).filter(Boolean).forEach(x => tokens.push(x));
  }});
  const resolved = [];
  for (let i = 0; i < tokens.length && resolved.length < 250; i++) {{
    const u = resolveUniversalVariantQuery(tokens[i]);
    if (u && !u.skipVcfNonPanel) resolved.push(u);
  }}
  return resolved;
}}

function runBatchTriage() {{
  const parsed = parseBatchLines(document.getElementById('batch-input').value);
  if (!parsed.length) return;
  const neededGenes = [...new Set(parsed.filter(p => p.gene && GENE_SET.has(p.gene)).map(p => p.gene))];
  document.getElementById('batch-summary').textContent = 'Scoring variants...';

  let pending = neededGenes.length;
  const finalize = () => {{
    let nScored = 0, nAct = 0, nUnf = 0, nNeu = 0, nLof = 0;
    currentBatchRows = [];
    const tbodyHtml = parsed.map(item => {{
      if (item.err) {{
        currentBatchRows.push({{ input: item.raw, status: item.err }});
        return `<tr><td>—</td><td><code>${{item.raw}}</code></td><td>${{item.gene || '—'}}</td><td colspan="10" style="color:var(--crimson);">${{item.err}}</td></tr>`;
      }}
      const gCache = window.SAT_CACHE ? window.SAT_CACHE[item.gene] : null;
      const entry = gCache ? gCache[String(item.pos)] : null;
      if (!entry) {{
        currentBatchRows.push({{ input: item.raw, gene: item.gene, status: `Codon ${{item.pos}} out of range` }});
        return `<tr><td>—</td><td><code>${{item.raw}}</code></td><td><strong>${{item.gene}}</strong></td><td colspan="10" style="color:var(--crimson);">Codon ${{item.pos}} outside canonical length</td></tr>`;
      }}
      const [trueWt, pdb, dna, dmet] = entry.m;
      const minPkt = [dna, dmet].filter(x => x !== null);
      const pktNum = minPkt.length ? Math.min(...minPkt) : null;
      const pktStr = pktNum !== null ? pktNum.toFixed(2) : '—';

      if (item.alt === '*') {{
        nScored++; nLof++;
        const acmg = computeClinGenAcmg(item.gene, trueWt, item.pos, '*', null, null, dna, dmet);
        const gRev = reverseMapVariantToGenomic(item.gene, item.pos, trueWt, '*');
        const cdnaTag = item.cdna || (gRev ? gRev.cdna : '');
        const vcfTag = item.vcf || (gRev ? gRev.snvVcf : '');
        currentBatchRows.push({{
          input: item.raw, grch38_vcf: vcfTag, cdna: cdnaTag, gene: item.gene, pos: item.pos, alt: '*',
          variant: `${{trueWt}}${{item.pos}}*`, clingen_acmg: acmg.code, acmg_pts: acmg.pts, clingen_lr_plus: acmg.lr,
          posterior_path: Number(acmg.post.toFixed(3)), mechanism: 'Truncating_LoF', in_pocket: pktNum !== null && pktNum <= 6.0
        }});
        return `<tr>
          <td><button class="btn-subtle" style="height:24px;padding:0 9px;font-size:11.5px;" onclick="openVariantIn3D('${{item.gene}}','${{item.pos}}')">View</button></td>
          <td><code>${{item.raw}}</code>${{item.assembly ? ` <span class="meta-note">[${{item.assembly}}]</span>` : ''}}</td>
          <td><strong>${{item.gene}}</strong></td>
          <td><code>${{trueWt}}${{item.pos}}*</code>${{cdnaTag ? ` <span class="meta-note">(${{cdnaTag}})</span>` : ''}}</td>
          <td title="${{acmg.summary}}"><span class="acmg-pill ${{acmg.cls}}">${{acmg.code}} (+${{acmg.pts}})</span></td>
          <td>${{tagDot('dot-slate','Truncating LoF')}}</td><td>—</td><td>—</td><td>—</td><td>—</td>
          <td>${{pktStr}}</td><td>—</td><td>—</td>
        </tr>`;
      }}
      const sub = entry.s.find(r => r[0] === item.alt);
      if (!sub) {{
        const msg = item.wt !== trueWt ? `Ref AA at ${{item.pos}} is ${{trueWt}} (not ${{item.wt}})` : 'Synonymous / wild-type';
        currentBatchRows.push({{ input: item.raw, gene: item.gene, status: msg }});
        return `<tr>
          <td><button class="btn-subtle" style="height:24px;padding:0 9px;font-size:11.5px;" onclick="openVariantIn3D('${{item.gene}}','${{trueWt}}${{item.pos}}${{trueWt}}')">View</button></td>
          <td><code>${{item.raw}}</code></td><td><strong>${{item.gene}}</strong></td><td><code>${{trueWt}}${{item.pos}}${{item.alt}}</code></td>
          <td colspan="9" style="color:var(--ink-2);">${{msg}}</td>
        </tr>`;
      }}
      const [alt, am, e2, e1v, if1, tn, cv] = sub;
      const gd = granthamDist(trueWt, alt);
      const acmg = computeClinGenAcmg(item.gene, trueWt, item.pos, alt, am, if1, dna, dmet);
      const cns = (am !== null && am >= 0.564) || (e2 !== null && e2 <= -5.0);
      let mechLbl = 'Neutral', mechHtml = tagDot('dot-petrol', 'Neutral');
      if (cns) {{
        if (if1 !== null && if1 > -1.5) {{ mechLbl = 'Fold-preserving active site'; mechHtml = tagDot('dot-crimson', 'Active site'); nAct++; }}
        else {{ mechLbl = 'Fold-destabilising'; mechHtml = tagDot('dot-amber', 'Unfolding'); nUnf++; }}
      }} else {{ nNeu++; }}
      nScored++;
      const gRev = reverseMapVariantToGenomic(item.gene, item.pos, trueWt, alt);
      const cdnaTag = item.cdna || (gRev ? gRev.cdna : '');
      const vcfTag = item.vcf || (gRev ? gRev.snvVcf : '');
      const wtWarn = item.wt !== trueWt ? ` <span style="color:var(--amber);font-size:11px;" title="Canonical WT residue is ${{trueWt}}">(WT=${{trueWt}})</span>` : '';
      currentBatchRows.push({{
        input: item.raw, grch38_vcf: vcfTag, cdna: cdnaTag, gene: item.gene, pos: item.pos, alt,
        variant: `${{trueWt}}${{item.pos}}${{alt}}`, clingen_acmg: acmg.code, acmg_pts: acmg.pts,
        clingen_lr_plus: acmg.lr, posterior_path: Number(acmg.post.toFixed(3)),
        mechanism: mechLbl, alphamissense: am, esm_if1_3d_dlogp: if1, esm2_3b_llr: e2,
        grantham_D: gd, min_pocket_A: pktStr, in_pocket: pktNum !== null && pktNum <= 6.0,
        pdb: pdb || 'AFDB_v6', tcga_n: tn, clinvar: cv || ''
      }});
      return `<tr>
        <td><button class="btn-subtle" style="height:24px;padding:0 9px;font-size:11.5px;" onclick="openVariantIn3D('${{item.gene}}','${{trueWt}}${{item.pos}}${{alt}}')">View</button></td>
        <td><code>${{item.raw}}</code>${{item.assembly ? ` <span class="meta-note">[${{item.assembly}}]</span>` : ''}}</td>
        <td><strong>${{item.gene}}</strong></td>
        <td><code>${{trueWt}}${{item.pos}}${{alt}}</code>${{cdnaTag ? ` <span class="meta-note">(${{cdnaTag}})</span>` : ''}}${{wtWarn}}</td>
        <td title="${{acmg.summary}}"><span class="acmg-pill ${{acmg.cls}}">${{acmg.code}} (${{acmg.pts>=0?'+'+acmg.pts:acmg.pts}})</span></td>
        <td>${{mechHtml}}</td>
        <td><strong>${{am !== null ? am.toFixed(3) : '—'}}</strong></td>
        <td>${{if1 !== null ? if1.toFixed(2) : '—'}}</td>
        <td>${{e2 !== null ? e2.toFixed(2) : '—'}}</td>
        <td>${{gd}}</td>
        <td>${{pktStr}}${{pdb ? ' ('+pdb.split(':')[0]+')' : ''}}</td>
        <td>${{tn > 0 ? '<strong>'+tn+'</strong>' : '0'}}</td>
        <td>${{cv || '—'}}</td>
      </tr>`;
    }}).join('');

    document.querySelector('#batch-table tbody').innerHTML = tbodyHtml;
    document.getElementById('batch-summary').textContent =
      `${{nScored}} / ${{parsed.length}} scored · ${{nLof ? nLof + ' LoF · ' : ''}}${{nAct}} active-site · ${{nUnf}} unfolding · ${{nNeu}} neutral`;
    renderVcfClinicalAlerts(currentBatchRows);
    markSortableHeaders(document.getElementById('batch-table'));
  }};

  if (!pending) {{ finalize(); return; }}
  neededGenes.forEach(g => ensureSatLoaded(g, () => {{
    pending--;
    if (pending <= 0) finalize();
  }}));
}}

function exportBatchTriageCSV() {{
  if (!currentBatchRows.length) return;
  downloadCSV('miRBioGenAtlas_batch_triage_results.csv', currentBatchRows);
}}

/* Ma'ayan Lab Ecosystem Style: Enrichr API Handoff, Ranked Bargraphs, Harmonizome Knowledge Graph & Appyter .ipynb Export */
function sendGenesToEnrichr(genes, desc) {{
  const clean = [...new Set((genes || []).map(g => String(g || '').trim().toUpperCase()).filter(Boolean))];
  if (!clean.length) return;
  const fd = new FormData();
  fd.append('list', clean.join('\\n'));
  fd.append('description', desc || 'miRBioGenAtlas_GeneSet');
  fetch('https://maayanlab.cloud/Enrichr/addList', {{ method: 'POST', body: fd }})
    .then(r => r.json())
    .then(d => {{
      if (d && d.shortId) {{
        window.open(`https://maayanlab.cloud/Enrichr/enrich?dataset=${{encodeURIComponent(d.shortId)}}`, '_blank', 'noopener');
      }} else {{
        throw new Error('No shortId');
      }}
    }})
    .catch(() => {{
      if (navigator.clipboard) navigator.clipboard.writeText(clean.join('\\n'));
      window.open('https://maayanlab.cloud/Enrichr/', '_blank', 'noopener');
    }});
}}

function sendPresetToEnrichr(kind) {{
  if (kind === 'let7') {{
    sendGenesToEnrichr(['HMGA2','IGF2BP1','IGF2BP2','IGF2BP3','LIN28B','MYCN','NRAS','CCND2','CDC25A','CDK6'], 'miRBioGenAtlas_5p_Let7_Oncofetal_Targets');
  }} else if (kind === 'mir200') {{
    sendGenesToEnrichr(['ZEB1','ZEB2','FN1','VIM','SNAI2','TWIST1'], 'miRBioGenAtlas_3p_miR200_EMT_Targets');
  }} else {{
    const flt = (document.getElementById('axes-mir-filter') || {{}}).value || 'ALL';
    const subset = filterTopAxesByFamily(flt);
    sendGenesToEnrichr(subset.map(a => a.targetGeneSymbol), `miRBioGenAtlas_Top_Repressed_Targets_${{flt}}`);
  }}
}}

function sendBatchGenesToEnrichr() {{
  if (!currentBatchRows.length) runBatchTriage();
  const genes = currentBatchRows.filter(r => r.gene && (r.acmg_pts === undefined || r.acmg_pts >= 0)).map(r => r.gene);
  sendGenesToEnrichr(genes.length ? genes : ['DICER1','DROSHA'], 'miRBioGenAtlas_VCF_Altered_Genes');
}}

function filterTopAxesByFamily(flt) {{
  const all = ATLAS.top_axes || [];
  if (flt === '200') return all.filter(a => /miR-(?:200|141|429)/i.test(a.matureMiRNA));
  if (flt === '205') return all.filter(a => /miR-205/i.test(a.matureMiRNA));
  if (flt === 'OTHER') return all.filter(a => !/miR-(?:200|141|429|205)/i.test(a.matureMiRNA));
  return all;
}}

function renderEnrichrAxesBars() {{
  const wrap = document.getElementById('enrichr-axes-bars');
  if (!wrap) return;
  const flt = (document.getElementById('axes-mir-filter') || {{}}).value || 'ALL';
  const subset = filterTopAxesByFamily(flt);
  const top12 = subset.slice(0, 12);
  const maxAbsR = Math.max(0.35, ...top12.map(a => Math.abs(Number(a.pearson_r_log2) || 0)));
  wrap.innerHTML = top12.map((ax, i) => {{
    const rVal = Number(ax.pearson_r_log2) || 0;
    const pct = Math.min(100, Math.max(14, (Math.abs(rVal) / maxAbsR) * 100));
    const alpha = (0.28 - (i / 18) * 0.16).toFixed(2);
    return `<div class="enrichr-row" onclick="document.querySelector('#top-axes-table tbody').innerHTML = filterTopAxesByFamily('${{flt}}').filter(x => x.matureMiRNA === '${{ax.matureMiRNA}}').map(x => '<tr><td>'+x.rank+'</td><td><code>'+x.matureMiRNA+'</code></td><td><strong>'+x.targetGeneSymbol+'</strong></td><td>'+x.n_dual_tumours+'</td><td><strong>'+Number(x.pearson_r_log2).toFixed(4)+'</strong></td><td>'+x.t_statistic+'</td></tr>').join('');" title="Click to filter table to ${{ax.matureMiRNA}}">
      <div class="enrichr-fill" style="width:${{pct.toFixed(1)}}%;background:linear-gradient(90deg, rgba(197,34,31,${{alpha}}) 0%, rgba(0,112,155,0.10) 100%);"></div>
      <span class="enrichr-lbl"><strong>#${{ax.rank}}</strong> &middot; <code>${{ax.matureMiRNA}}</code> &dashv; <strong>${{ax.targetGeneSymbol}}</strong></span>
      <span class="enrichr-val" style="font-family:var(--mono);font-size:11.5px;color:var(--ink-2);">r = <strong style="color:var(--crimson);">${{rVal.toFixed(4)}}</strong> (t = ${{Number(ax.t_statistic).toFixed(1)}})</span>
    </div>`;
  }}).join('');
  const tb = document.querySelector('#top-axes-table tbody');
  if (tb) {{
    tb.innerHTML = subset.map(ax => `<tr>
      <td>${{ax.rank}}</td><td><code>${{ax.matureMiRNA}}</code></td><td><strong>${{ax.targetGeneSymbol}}</strong></td>
      <td>${{ax.n_dual_tumours}}</td><td><strong>${{Number(ax.pearson_r_log2).toFixed(4)}}</strong></td><td>${{ax.t_statistic}}</td>
    </tr>`).join('');
  }}
}}

/* Harmonizome 3.0 Style Interactive Pathway-to-Phenotype Knowledge Graph & 8-Layer Gene Profile */
function renderHarmonizomeGraph() {{
  const svgBox = document.getElementById('hz-network-svg');
  const cardBox = document.getElementById('hz-gene-card');
  const selEl = document.getElementById('hz-gene-sel');
  if (!svgBox || !cardBox) return;
  const activeG = (selEl && selEl.value) ? selEl.value : 'DICER1';

  const geneNodes = [
    ['DROSHA', 62, 30, 0], ['DGCR8', 62, 56, 0],
    ['XPO5', 62, 92, 1],
    ['DICER1', 62, 128, 2], ['TARBP2', 62, 154, 2], ['PRKRA', 62, 180, 2],
    ['AGO2', 62, 216, 3], ['AGO1', 62, 240, 3], ['AGO3', 62, 264, 3], ['AGO4', 62, 288, 3],
    ['LIN28A', 62, 322, 4], ['LIN28B', 62, 346, 4], ['SMAD2', 62, 370, 4], ['SMAD4', 62, 394, 4], ['TP53', 62, 418, 4]
  ];
  const complexes = [
    ['Microprocessor (9ASM)', 295, 44, [0, 3]],
    ['Exportin-5 Pore (3A6P)', 295, 96, [0]],
    ['Dicing RLC (7XW2)', 295, 154, [0, 3]],
    ['Argonaute RISC (4W5N)', 295, 252, [1, 2]],
    ['Pri/Pre Regulators', 295, 368, [0, 4]]
  ];
  const phenotypes = [
    ['5p let-7 Derepression (p=1.5e-15)', 548, 66, '#c5221f'],
    ['1p34.3 → AGO2 Lethality (p=5.4e-4)', 548, 148, '#00709b'],
    ['8q24.3 HRD Score = 33 (p=1e-183)', 548, 228, '#b06000'],
    ['CPTAC Subunit Buffering (Δρ +0.30)', 548, 308, '#137333'],
    ['Adjusted Cox Survival (HR 1.36)', 548, 388, '#6d28d9']
  ];

  let edges = '', nodes = '';
  const activeNode = geneNodes.find(n => n[0] === activeG) || geneNodes[3];
  const activeCompIdx = activeNode[3];

  geneNodes.forEach(([g, gx, gy, ci]) => {{
    const [, cx, cy] = complexes[ci];
    const hi = g === activeG;
    edges += `<line x1="${{gx + 46}}" y1="${{gy}}" x2="${{cx - 68}}" y2="${{cy}}" stroke="${{hi ? '#00709b' : '#dfe3e8'}}" stroke-width="${{hi ? '2.2' : '1.1'}}"/>`;
  }});
  complexes.forEach(([, cx, cy, pList], ci) => {{
    pList.forEach(pi => {{
      const [, px, py, pcol] = phenotypes[pi];
      const hi = ci === activeCompIdx;
      edges += `<line x1="${{cx + 68}}" y1="${{cy}}" x2="${{px - 96}}" y2="${{py}}" stroke="${{hi ? pcol : '#e5e7eb'}}" stroke-width="${{hi ? '2.0' : '1.1'}}" stroke-dasharray="${{hi ? '' : '3,2'}}"/>`;
    }});
  }});

  geneNodes.forEach(([g, gx, gy]) => {{
    const hi = g === activeG;
    nodes += `<g style="cursor:pointer" onclick="document.getElementById('hz-gene-sel').value='${{g}}';renderHarmonizomeGraph();">
      <rect x="${{gx - 42}}" y="${{gy - 10}}" width="88" height="20" rx="10" fill="${{hi ? '#00709b' : '#f8fafc'}}" stroke="${{hi ? '#00709b' : '#cbd5e1'}}" stroke-width="1.2"/>
      <text x="${{gx + 2}}" y="${{gy + 3.5}}" font-size="10.5" font-weight="600" fill="${{hi ? '#ffffff' : '#202124'}}" text-anchor="middle">${{g}}</text>
    </g>`;
  }});
  complexes.forEach(([lbl, cx, cy], ci) => {{
    const hi = ci === activeCompIdx;
    nodes += `<g>
      <rect x="${{cx - 68}}" y="${{cy - 13}}" width="136" height="26" rx="7" fill="${{hi ? '#eef6fa' : '#ffffff'}}" stroke="${{hi ? '#00709b' : '#cbd5e1'}}" stroke-width="${{hi ? '1.6' : '1.1'}}"/>
      <text x="${{cx}}" y="${{cy + 3.5}}" font-size="10" font-weight="600" fill="#202124" text-anchor="middle">${{lbl}}</text>
    </g>`;
  }});
  phenotypes.forEach(([lbl, px, py, pcol], pi) => {{
    const hi = complexes[activeCompIdx][3].includes(pi);
    nodes += `<g>
      <rect x="${{px - 96}}" y="${{py - 13}}" width="196" height="26" rx="7" fill="${{hi ? pcol + '14' : '#ffffff'}}" stroke="${{hi ? pcol : '#dadce0'}}" stroke-width="${{hi ? '1.5' : '1'}}"/>
      <text x="${{px + 2}}" y="${{py + 3.5}}" font-size="9.8" font-weight="600" fill="${{hi ? pcol : '#5f6368'}}" text-anchor="middle">${{lbl}}</text>
    </g>`;
  }});

  svgBox.innerHTML = `<svg viewBox="0 0 760 442" width="100%" height="415" aria-label="Biogenesis pathway knowledge graph">${{edges}}${{nodes}}</svg>`;

  const p = PANEL_BY_GENE[activeG] || {{}};
  const cp = (ATLAS.cptac || []).find(x => x.geneSymbol === activeG) || {{}};
  const dm = (ATLAS.depmap || []).find(x => x.geneSymbol === activeG) || {{}};
  const gLong = (ATLAS.long || []).filter(r => r.g === activeG);
  const meanMut = gLong.length ? gLong.reduce((s, r) => s + r.mut, 0) / gLong.length : 0;
  const meanFcna = gLong.length ? gLong.reduce((s, r) => s + r.fcna, 0) / gLong.length : 0;
  const loeuf = p.gnomad_LOEUF !== '' ? Number(p.gnomad_LOEUF) : null;
  const misz = p.gnomad_mis_z !== '' ? Number(p.gnomad_mis_z) : null;
  const tau = p.gtex_tau_tissue_specificity !== '' ? Number(p.gtex_tau_tissue_specificity) : 0;
  const atten = cp.post_transcriptional_CNA_attenuation !== undefined && cp.post_transcriptional_CNA_attenuation !== '' ? Number(cp.post_transcriptional_CNA_attenuation) : null;
  const chron = dm.median_chronos_gene_effect !== undefined ? Number(dm.median_chronos_gene_effect) : 0;

  const attrs = [
    ['TCGA Somatic Mut %', `${{(meanMut * 100).toFixed(2)}}%`, Math.min(1, meanMut / 0.05), '#c5221f'],
    ['GISTIC2 Focal ±2 %', `${{(meanFcna * 100).toFixed(2)}}%`, Math.min(1, meanFcna / 0.08), '#b06000'],
    ['Germline Constraint (1−LOEUF)', loeuf !== null ? `LOEUF ${{loeuf.toFixed(3)}}` : '—', loeuf !== null ? Math.min(1, Math.max(0, 1 - loeuf)) : 0, '#00709b'],
    ['Missense Depletion Z', misz !== null ? `Z = +${{misz.toFixed(2)}}` : '—', misz !== null ? Math.min(1, Math.max(0, misz / 8.0)) : 0, '#00709b'],
    ['GTEx Tissue Specificity τ', `τ = ${{tau.toFixed(3)}}`, Math.min(1, Math.max(0, tau)), '#6d28d9'],
    ['CPTAC Subunit Buffering Δρ', atten !== null ? `${{atten >= 0 ? '+' : ''}}${{atten.toFixed(3)}}` : '—', atten !== null ? Math.min(1, Math.max(0, atten / 0.32)) : 0, '#137333'],
    ['DepMap CRISPR Dependency', `${{chron.toFixed(3)}}`, Math.min(1, Math.max(0, -chron / 0.85)), '#c5221f'],
    ['ClinVar P/LP Variants', `${{p.clinvar_pathogenic_or_likely_pathogenic_n || 0}}`, Math.min(1, Math.log10(1 + Number(p.clinvar_pathogenic_or_likely_pathogenic_n || 0)) / 3.1), '#202124']
  ];

  cardBox.innerHTML = `
    <div style="display:flex;justify-content:space-between;align-items:baseline;margin-bottom:6px;">
      <div>
        <strong style="font-size:15px;">${{activeG}}</strong>
        <span class="meta-note"> &middot; ${{p.uniprotAccession || ''}} &middot; ${{p.cytoband || ''}}</span>
      </div>
      <span class="ver-pill" style="color:var(--accent);background:var(--accent-soft);font-weight:600;">PDB ${{(p.pdbComplexIds || 'AFDB').split(';')[0]}}</span>
    </div>
    <div style="font-size:12px;color:var(--ink-2);margin-bottom:10px;">${{(p.panelRole || '').replace(/_/g, ' ')}} &middot; Compartment: <strong>${{p.hpa_main_subcellular_location || '—'}}</strong></div>
    <div>
      ${{attrs.map(([lbl, valTxt, frac, col]) => `
        <div class="hz-attr-row">
          <span style="color:var(--ink-2);font-size:11.5px;">${{lbl}}</span>
          <div style="height:8px;background:#e9ecef;border-radius:999px;overflow:hidden;">
            <div style="width:${{Math.max(3, frac * 100).toFixed(1)}}%;height:100%;background:${{col}};border-radius:999px;"></div>
          </div>
          <span style="font-family:var(--mono);font-size:11px;text-align:right;font-weight:600;">${{valTxt}}</span>
        </div>
      `).join('')}}
    </div>
  `;
}}

/* Appyter-Style Executable Jupyter Notebook (.ipynb) Generator */
function downloadAnalysisNotebook(mode) {{
  const gene = mode === 'gene'
    ? ((document.getElementById('api-gene-sel') || {{}}).value || 'DICER1')
    : (active3DState.gene || 'DICER1');
  const varLabel = `${{active3DState.wt || 'E'}}${{active3DState.pos || 1705}}${{active3DState.mut || 'K'}}`;
  const batchJson = JSON.stringify(currentBatchRows.slice(0, 50), null, 2);

  const nb = {{
    nbformat: 4,
    nbformat_minor: 5,
    metadata: {{
      kernelspec: {{ display_name: 'Python 3', language: 'python', name: 'python3' }},
      language_info: {{ name: 'python', version: '3.10' }}
    }},
    cells: [
      {{
        cell_type: 'markdown',
        metadata: {{}},
        source: [
          `# miRBioGenAtlas (v2.0.2) — Reproducible Variant & Pathway Notebook\\n`,
          `- **Target Gene / Variant:** \\`${{gene}}\\` (\\`${{varLabel}}\\`)\\n`,
          `- **Resource URL:** https://siddugayam.github.io/miRBioGenAtlas/\\n`,
          `- **Zenodo DOI:** https://doi.org/10.5281/zenodo.24455067`
        ]
      }},
      {{
        cell_type: 'code',
        execution_count: null,
        metadata: {{}},
        outputs: [],
        source: [
          `import json, urllib.request\\n`,
          `import pandas as pd\\n`,
          `import matplotlib.pyplot as plt\\n\\n`,
          `BASE = "https://siddugayam.github.io/miRBioGenAtlas/api/v2"\\n`,
          `gene_data = json.load(urllib.request.urlopen(f"{{BASE}}/genes/${{gene}}.json"))\\n`,
          `print(f"Loaded {{gene_data['geneSymbol']}} ({{len(gene_data['residue_track'])}} aa; {{len(gene_data['tcga_somatic_variants'])}} unique TCGA variants)")`
        ]
      }},
      {{
        cell_type: 'code',
        execution_count: null,
        metadata: {{}},
        outputs: [],
        source: [
          `# Inspect residue-level 3D pocket proximity, AlphaMissense, and ESM-IF1 stability\\n`,
          `cols = gene_data["residue_track_columns"]\\n`,
          `df_res = pd.DataFrame(gene_data["residue_track"], columns=cols)\\n`,
          `fig, ax = plt.subplots(figsize=(10, 3.2))\\n`,
          `ax.plot(df_res["codonPos"], df_res["mean_alphamissense"], lw=1.1, color="#00709b", label="Mean AlphaMissense")\\n`,
          `pkt = df_res[df_res["is3dPocket_le6A"] == 1]\\n`,
          `ax.scatter(pkt["codonPos"], pkt["mean_alphamissense"], s=14, color="#c5221f", zorder=3, label="3D Pocket (<= 6 A)")\\n`,
          `ax.axhline(0.564, ls="--", lw=0.9, color="#5f6368")\\n`,
          `ax.set_title("${{gene}} Saturation Pathogenicity & Cryo-EM/X-ray Active Pockets")\\n`,
          `ax.set_xlabel("Codon Position"); ax.set_ylabel("Mean AlphaMissense"); ax.legend()\\n`,
          `plt.tight_layout(); plt.show()`
        ]
      }},
      {{
        cell_type: 'code',
        execution_count: null,
        metadata: {{}},
        outputs: [],
        source: [
          `# Exported .VCF + ClinGen ACMG Triage Snapshot from Browser Session\\n`,
          `vcf_triage_rows = ${{batchJson}}\\n`,
          `pd.DataFrame(vcf_triage_rows)`
        ]
      }}
    ]
  }};

  const a = document.createElement('a');
  a.href = URL.createObjectURL(new Blob([JSON.stringify(nb, null, 2)], {{ type: 'application/x-ipynb+json' }}));
  a.download = mode === 'batch' ? 'miRBioGenAtlas_VCF_ACMG_Triage.ipynb' : `miRBioGenAtlas_${{gene}}_Analysis.ipynb`;
  a.click();
}}

/* Universal One-Click Table Column Sorting */
const NUM_HEAD_RE = /^[+-]?\\d+(?:\\.\\d+)?(?:e[+-]?\\d+)?(?:\\s*(?:%|Å|Å³|e\\b|\\(|\\[|\\/|\\$))?/i;
function parseCellNumeric(raw) {{
  const s = (raw || '').trim().replace(/\\u2212/g, '-').replace(/,/g, '');
  if (!s || s === '—' || s === 'N/A') return null;
  if (!/^[+-]?\\d+(?:\\.\\d+)?(?:e[+-]?\\d+)?(?:\\s*(?:%|Å|Å³|e\\b|\\(|\\[|\\/|$))/i.test(s)) return NaN;
  const m = s.match(/^[+-]?\\d+(?:\\.\\d+)?(?:e[+-]?\\d+)?/i);
  return m ? parseFloat(m[0]) : NaN;
}}

function markSortableHeaders(rootEl) {{
  (rootEl || document).querySelectorAll('table:not(.no-auto-sort) thead th').forEach(th => {{
    const txt = th.textContent.trim();
    if (!txt || txt === '3D' || txt === 'Relative Level') return;
    th.classList.add('sortable');
  }});
}}

function sortTableByTh(th) {{
  const table = th.closest('table');
  const tbody = table ? table.querySelector('tbody') : null;
  if (!tbody) return;
  const ths = Array.from(th.parentElement.children);
  const colIdx = ths.indexOf(th);
  if (colIdx < 0) return;
  const rows = Array.from(tbody.querySelectorAll('tr'));
  if (rows.length < 2 || rows.some(r => r.children.length <= colIdx)) return;

  const curDir = th.classList.contains('sort-asc') ? 'asc' : (th.classList.contains('sort-desc') ? 'desc' : '');
  let numValid = 0, nonBlank = 0;
  const parsed = rows.map((row, idx) => {{
    const txt = (row.children[colIdx] ? row.children[colIdx].textContent : '').trim();
    const nv = parseCellNumeric(txt);
    if (nv !== null) {{
      nonBlank++;
      if (!Number.isNaN(nv)) numValid++;
    }}
    return {{ row, idx, txt, nv }};
  }});
  const isNumeric = nonBlank > 0 && (numValid / nonBlank) >= 0.6;
  const hdrLow = th.textContent.toLowerCase();
  const preferAsc = !isNumeric || /(rank|gene|code|study|variant|sample|subset|rna|metal|pocket|loeuf|\\bp\\b|two-sided p|cox p)/i.test(hdrLow);
  const nextDir = curDir ? (curDir === 'asc' ? 'desc' : 'asc') : (preferAsc ? 'asc' : 'desc');

  ths.forEach(h => h.classList.remove('sort-asc', 'sort-desc'));
  th.classList.add(nextDir === 'asc' ? 'sort-asc' : 'sort-desc');

  const sign = nextDir === 'asc' ? 1 : -1;
  parsed.sort((a, b) => {{
    const aBlank = (a.nv === null || a.txt === '' || a.txt === '—');
    const bBlank = (b.nv === null || b.txt === '' || b.txt === '—');
    if (aBlank && bBlank) return a.idx - b.idx;
    if (aBlank) return 1;
    if (bBlank) return -1;
    if (isNumeric && !Number.isNaN(a.nv) && !Number.isNaN(b.nv)) {{
      if (a.nv !== b.nv) return (a.nv - b.nv) * sign;
      return a.idx - b.idx;
    }}
    const cmp = a.txt.localeCompare(b.txt, undefined, {{ numeric: true, sensitivity: 'base' }});
    return cmp !== 0 ? cmp * sign : (a.idx - b.idx);
  }});
  const frag = document.createDocumentFragment();
  parsed.forEach(p => frag.appendChild(p.row));
  tbody.appendChild(frag);
}}

function initUniversalTableSorting() {{
  markSortableHeaders(document);
  document.addEventListener('click', e => {{
    const th = e.target.closest('th.sortable');
    if (th) sortTableByTh(th);
  }});
}}

/* Deep-Link URL Hash & Query Parameter State Restoration */
function applyUrlState() {{
  suppressHashSync = true;
  try {{
    const params = new URLSearchParams(window.location.search || '');
    const qParam = params.get('q');
    if (qParam) {{
      document.getElementById('global-search').value = qParam;
      runGlobalSearch(qParam);
      return;
    }}
    const rawHash = decodeURIComponent((window.location.hash || '').replace(/^#/, '').trim());
    if (!rawHash) return;
    if (rawHash === 'about-atlas') {{
      const ab = document.getElementById('about-atlas');
      if (ab) ab.scrollIntoView({{behavior: 'smooth'}});
      return;
    }}
    const kv = {{}};
    rawHash.split('&').forEach(pair => {{
      const eq = pair.indexOf('=');
      if (eq > 0) kv[pair.slice(0, eq).toLowerCase()] = pair.slice(eq + 1);
    }});
    if (kv.variant) {{
      const parts = kv.variant.split(/[:\\s]+/);
      if (parts[0] && GENE_SET.has(parts[0].toUpperCase())) {{
        loadPresetMutation(parts[0].toUpperCase(), parts[1] || '');
        return;
      }}
    }}
    if (kv.gene && GENE_SET.has(kv.gene.toUpperCase())) {{
      loadPresetMutation(kv.gene.toUpperCase(), '');
      return;
    }}
    if (kv.eq) {{
      openFormulaTab(kv.eq.toUpperCase());
      return;
    }}
    if (kv.example) {{
      const ex = kv.example.toLowerCase();
      if (ex === 'vcf' || ex === 'mendelian') {{
        switchTab('tab-variants', document.getElementById('btn-tab-variants'), true);
        switchSub('exp-sub', 'exp-batch', document.getElementById('seg-exp-batch'));
        loadBatchExample(ex === 'mendelian' ? 'mendelian' : 'twohit');
        setTimeout(() => document.getElementById('exp-batch').scrollIntoView({{behavior: 'smooth', block: 'start'}}), 80);
        return;
      }}
      if (ex === 'deconfound') {{
        switchTab('tab-heatmap', document.getElementById('btn-tab-heatmap'), true);
        switchSub('pc-sub', 'pc-custom', document.getElementById('seg-pc-custom'));
        loadCustomCohortDemo();
        setTimeout(() => document.getElementById('pc-custom').scrollIntoView({{behavior: 'smooth', block: 'start'}}), 80);
        return;
      }}
      if (ex === 'mirna' || ex === 'tdmd') {{
        switchTab('tab-mirna', document.getElementById('btn-tab-mirna'), true);
        switchSub('mir-sub', 'mir-custom', document.getElementById('seg-mir-custom'));
        loadCustomMirnaDemo(ex === 'tdmd' ? 'tdmd' : 'dicer');
        setTimeout(() => document.getElementById('mir-custom').scrollIntoView({{behavior: 'smooth', block: 'start'}}), 80);
        return;
      }}
      if (ex === 'ora') {{
        switchTab('tab-mirna', document.getElementById('btn-tab-mirna'), true);
        switchSub('mir-sub', 'mir-custom', document.getElementById('seg-mir-custom'));
        loadOraPreset('let7');
        setTimeout(() => document.getElementById('user-ora-input').scrollIntoView({{behavior: 'smooth', block: 'start'}}), 80);
        return;
      }}
      if (ex === 'preclinical' || ex === 'multiomics') {{
        switchTab('tab-clinical', document.getElementById('btn-tab-clinical'), true);
        switchSub('clin-sub', 'clin-mtb', document.getElementById('seg-clin-mtb'));
        loadMtbPreset('wilms');
        setTimeout(() => document.getElementById('clin-mtb').scrollIntoView({{behavior: 'smooth', block: 'start'}}), 80);
        return;
      }}
    }}
    if (kv.job && kv.payload) {{
      try {{
        const decoded = decodeURIComponent(escape(atob(kv.payload)));
        const jm = kv.job.toLowerCase();
        if (jm === 'vcf') {{
          switchTab('tab-variants', document.getElementById('btn-tab-variants'), true);
          switchSub('exp-sub', 'exp-batch', document.getElementById('seg-exp-batch'));
          document.getElementById('batch-input').value = decoded;
          runBatchTriage();
          return;
        }}
        if (jm === 'deconfound') {{
          switchTab('tab-heatmap', document.getElementById('btn-tab-heatmap'), true);
          switchSub('pc-sub', 'pc-custom', document.getElementById('seg-pc-custom'));
          document.getElementById('user-cohort-input').value = decoded;
          runUserCohortDeconfounder();
          return;
        }}
        if (jm === 'mirna') {{
          switchTab('tab-mirna', document.getElementById('btn-tab-mirna'), true);
          switchSub('mir-sub', 'mir-custom', document.getElementById('seg-mir-custom'));
          document.getElementById('user-mirna-input').value = decoded;
          runUserMirnaScorer();
          return;
        }}
        if (jm === 'ora') {{
          switchTab('tab-mirna', document.getElementById('btn-tab-mirna'), true);
          switchSub('mir-sub', 'mir-custom', document.getElementById('seg-mir-custom'));
          document.getElementById('user-ora-input').value = decoded;
          runStandaloneOraBrowser();
          return;
        }}
      }} catch (err) {{}}
    }}
    if (kv.tab) {{
      const tMap = {{
        explorer: ['tab-variants', 'btn-tab-variants'],
        pancancer: ['tab-heatmap', 'btn-tab-heatmap'],
        mirna: ['tab-mirna', 'btn-tab-mirna'],
        clinical: ['tab-clinical', 'btn-tab-clinical'],
        docs: ['tab-docs', 'btn-tab-docs']
      }};
      const hit = tMap[kv.tab.toLowerCase()];
      if (hit) switchTab(hit[0], document.getElementById(hit[1]), true);
      if (kv.tab.toLowerCase() === 'batch') openBatchTriage();
      if (kv.tab.toLowerCase() === 'dms') openDmsLandscape();
      if (kv.tab.toLowerCase() === 'api') openApiDocs();
    }}
  }} finally {{
    setTimeout(() => {{ suppressHashSync = false; }}, 120);
  }}
}}

function openApiDocs() {{
  switchTab('tab-docs', document.getElementById('btn-tab-docs'), true);
  switchSub('doc-sub', 'doc-api', document.getElementById('seg-api'));
  renderApiSnippet();
  syncUrlHash('#tab=api');
}}

function copyCalculatorPermalink(mode, btn) {{
  let hashStr = '#example=' + mode;
  const boxMap = {{ vcf: 'batch-input', deconfound: 'user-cohort-input', mirna: 'user-mirna-input', ora: 'user-ora-input' }};
  const boxId = boxMap[mode];
  if (boxId) {{
    const el = document.getElementById(boxId);
    const txt = (el && el.value) ? el.value.trim() : '';
    if (txt && txt.length <= 2800) {{
      try {{
        const b64 = btoa(unescape(encodeURIComponent(txt)));
        hashStr = '#job=' + mode + '&payload=' + encodeURIComponent(b64);
      }} catch (err) {{}}
    }}
  }}
  syncUrlHash(hashStr);
  const fullUrl = window.location.origin + window.location.pathname + hashStr;
  if (navigator.clipboard) {{
    const orig = btn ? btn.textContent : '';
    navigator.clipboard.writeText(fullUrl).then(() => {{
      if (btn) {{
        btn.textContent = 'Link Copied ✓';
        setTimeout(() => {{ btn.textContent = orig; }}, 1500);
      }}
    }});
  }}
}}

function renderApiSnippet() {{
  const sel = document.getElementById('api-gene-sel');
  const g = (sel && sel.value) ? sel.value : 'DICER1';
  const baseUrl = 'https://siddugayam.github.io/miRBioGenAtlas';
  const relPath = `api/v2/genes/${{g}}.json`;
  const pathEl = document.getElementById('api-gene-path');
  const openBtn = document.getElementById('api-open-link');
  const rowLnk = document.getElementById('api-gene-row-link');
  if (pathEl) pathEl.textContent = relPath;
  if (openBtn) openBtn.href = relPath;
  if (rowLnk) rowLnk.href = relPath;
  const codeBox = document.getElementById('api-code-box');
  if (!codeBox) return;
  codeBox.textContent = [
    `# 1. Fetch ${{g}} JSON profile (metadata, GRCh38/37 CDS exons, TCGA variants, ClinVar & 3D track)`,
    `curl -sL ${{baseUrl}}/${{relPath}} | jq '.metadata.gnomad_LOEUF, .tcga_somatic_variants[:2]'`,
    ``,
    `# 2. Python (urllib / requests) — zero dependencies`,
    `import json, urllib.request`,
    `data = json.load(urllib.request.urlopen("${{baseUrl}}/${{relPath}}"))`,
    `print(data["geneSymbol"], len(data["tcga_somatic_variants"]), "observed TCGA variants")`,
    ``,
    `# 3. Standalone Offline CLI — variant query, cohort deconfounder, 5p:3p miRNA scorer & local ORA`,
    `python3 scripts/query_variant.py DICER1 E1705K`,
    `python3 scripts/query_variant.py chr14:95094139:C>T --json`,
    `python3 scripts/standalone_profiler.py deconfound --input my_cohort.tsv`,
    `python3 scripts/standalone_profiler.py mirna --input my_smallrna_rpm.tsv`,
    `python3 scripts/standalone_profiler.py enrich --genes HMGA2,IGF2BP1,IGF2BP2,MYCN,LIN28B`
  ].join('\\n');
}}

function copyApiCode() {{
  const box = document.getElementById('api-code-box');
  const btn = document.getElementById('btn-copy-api');
  if (!box || !navigator.clipboard) return;
  const orig = btn.textContent;
  navigator.clipboard.writeText(box.textContent).then(() => {{
    btn.textContent = 'Copied ✓';
    setTimeout(() => {{ btn.textContent = orig; }}, 1500);
  }});
}}

/* MaveDB / dms-viz Style 2D Deep Mutational Scanning Heatmap Synced to 3D */
const DMS_AA_ORDER = ['G','A','V','L','I','M','F','Y','W','P','S','T','C','N','Q','H','K','R','D','E'];
function openDmsLandscape() {{
  switchTab('tab-variants', document.getElementById('btn-tab-variants'));
  switchSub('exp-sub', 'exp-dms', document.getElementById('seg-exp-dms'));
  renderDmsHeatmap();
  document.getElementById('exp-dms').scrollIntoView({{behavior: 'smooth', block: 'start'}});
}}

function stepDmsWindow(delta) {{
  const gene = document.getElementById('lol-gene').value;
  const gCache = window.SAT_CACHE ? window.SAT_CACHE[gene] : null;
  if (!gCache) return;
  const L = Object.keys(gCache).length;
  dmsCenterPos = Math.min(L, Math.max(1, (dmsCenterPos || active3DState.pos || 1) + delta));
  renderDmsHeatmap();
}}

function jumpDmsToDomain(val) {{
  if (!val) return;
  const [s, e] = val.split('-').map(Number);
  if (s && e) {{
    dmsCenterPos = Math.round((s + e) / 2);
    renderDmsHeatmap();
  }}
}}

function dmsScoreColor(metric, val) {{
  if (val === null || val === undefined) return '#eef1f4';
  if (metric === 'am') {{
    if (val <= 0.45) {{
      const t = Math.max(0, val / 0.45);
      return `rgb(${{Math.round(35 + t*215)}},${{Math.round(118 + t*132)}},${{Math.round(178 + t*72)}})`;
    }}
    const t = Math.min(1, (val - 0.45) / 0.55);
    return `rgb(${{Math.round(250 - t*53)}},${{Math.round(245 - t*211)}},${{Math.round(245 - t*214)}})`;
  }}
  if (metric === 'if1') {{
    const t = Math.min(1, Math.max(0, -val / 4.2));
    return `rgb(${{Math.round(244 - t*68)}},${{Math.round(247 - t*151)}},${{Math.round(250 - t*240)}})`;
  }}
  const t = Math.min(1, Math.max(0, -val / 11.0));
  return `rgb(${{Math.round(244 - t*47)}},${{Math.round(247 - t*213)}},${{Math.round(250 - t*219)}})`;
}}

function renderDmsHeatmap() {{
  const wrap = document.getElementById('dms-svg-wrap');
  if (!wrap) return;
  const gene = document.getElementById('lol-gene').value;
  const gCache = window.SAT_CACHE ? window.SAT_CACHE[gene] : null;
  if (!gCache) {{ ensureSatLoaded(gene, renderDmsHeatmap); return; }}

  const L = Object.keys(gCache).length;
  const half = parseInt(document.getElementById('dms-span').value || '25', 10);
  const metric = document.getElementById('dms-metric').value || 'am';
  const dmsLeg = document.getElementById('dms-legend-bar');
  if (dmsLeg) {{
    let scaleHtml = '';
    if (metric === 'am') {{
      scaleHtml = `<span class="leg-item"><strong>AlphaMissense:</strong> <code>0.0</code> Benign <span style="display:inline-block;width:96px;height:8px;border-radius:999px;border:1px solid var(--line);background:linear-gradient(90deg,rgb(35,118,178) 0%,rgb(250,250,250) 45%,rgb(197,34,31) 100%);"></span> <code>1.0</code> Pathogenic (&ge;0.564 cutoff)</span>`;
    }} else if (metric === 'if1') {{
      scaleHtml = `<span class="leg-item"><strong>ESM-IF1 3D &Delta;logP:</strong> <code>0.0</code> Fold Intact <span style="display:inline-block;width:96px;height:8px;border-radius:999px;border:1px solid var(--line);background:linear-gradient(90deg,rgb(244,247,250) 0%,rgb(176,96,10) 100%);"></span> <code>&le;&minus;4.2</code> Unfolding (&le;&minus;1.5 cutoff)</span>`;
    }} else {{
      scaleHtml = `<span class="leg-item"><strong>ESM-2 &Delta;&ell;:</strong> <code>0.0</code> Tolerated <span style="display:inline-block;width:96px;height:8px;border-radius:999px;border:1px solid var(--line);background:linear-gradient(90deg,rgb(244,247,250) 0%,rgb(197,34,31) 100%);"></span> <code>&le;&minus;11.0</code> Constrained (&le;&minus;5.0 cutoff)</span>`;
    }}
    dmsLeg.innerHTML = `${{scaleHtml}}<span class="meta-note"><code>&bull;</code> Wild-type AA &middot; <span style="display:inline-block;width:9px;height:9px;border:1.3px solid #202124;border-radius:2px;vertical-align:-1px;"></span> Observed in TCGA / ClinVar P/LP &middot; Column box = Active 3D codon &middot; Top bar = UniProt domain</span>`;
  }}
  const center = Math.min(L, Math.max(1, dmsCenterPos || active3DState.pos || 1));
  let startP = Math.max(1, center - half);
  let endP = Math.min(L, startP + half * 2);
  startP = Math.max(1, endP - half * 2);
  const nCols = endP - startP + 1;

  const cw = half > 30 ? 16 : 24, ch = 18, padL = 42, padT = 32, padB = 26, padR = 16;
  const W = padL + nCols * cw + padR, H = padT + 20 * ch + padB;

  let cells = '', colHdrs = '';
  for (let p = startP; p <= endP; p++) {{
    const entry = gCache[String(p)];
    if (!entry) continue;
    const x = padL + (p - startP) * cw;
    const wt = entry.m[0];
    const dm = domainAtPos(gene, p);
    colHdrs += `<rect x="${{x}}" y="8" width="${{cw - 1}}" height="5" fill="${{dm ? dm.color : '#dfe3e8'}}"><title>${{dm ? dm.name : 'Inter-domain'}} · aa ${{p}}</title></rect>`;
    if (p === active3DState.pos) {{
      colHdrs += `<rect x="${{x - 0.5}}" y="${{padT - 1}}" width="${{cw}}" height="${{20 * ch + 2}}" fill="none" stroke="#202124" stroke-width="1.5"/>`;
    }}
    if (p === startP || p === endP || p % 5 === 0) {{
      colHdrs += `<text x="${{(x + cw/2).toFixed(1)}}" y="25" font-size="9.5" font-family="monospace" fill="${{p===active3DState.pos?'#c5221f':'#5f6368'}}" font-weight="${{p===active3DState.pos?'700':'400'}}" text-anchor="middle">${{p}}</text>`;
    }}
    const subMap = {{}};
    entry.s.forEach(r => {{ subMap[r[0]] = r; }});
    DMS_AA_ORDER.forEach((aa, ri) => {{
      const y = padT + ri * ch;
      if (aa === wt) {{
        cells += `<g style="cursor:pointer" onclick="selectMutAA(${{p}},'${{wt}}','${{wt}}')">
          <rect x="${{x}}" y="${{y}}" width="${{cw - 1}}" height="${{ch - 1}}" fill="#f8f9fa"/>
          <circle cx="${{(x + (cw-1)/2).toFixed(1)}}" cy="${{(y + (ch-1)/2).toFixed(1)}}" r="2.1" fill="#5f6368"/>
          <title>${{gene}} ${{wt}}${{p}} (Wild-type)</title>
        </g>`;
        return;
      }}
      const sr = subMap[aa];
      const val = sr ? (metric === 'am' ? sr[1] : (metric === 'if1' ? sr[4] : sr[2])) : null;
      const bg = dmsScoreColor(metric, val);
      const hasObs = sr && (sr[5] > 0 || (sr[6] && sr[6].toLowerCase().includes('pathogenic')));
      const strokeAttr = (p === active3DState.pos && aa === active3DState.mut)
        ? 'stroke="#111315" stroke-width="1.8"'
        : (hasObs ? 'stroke="#202124" stroke-width="1.1"' : '');
      cells += `<rect x="${{x}}" y="${{y}}" width="${{cw - 1}}" height="${{ch - 1}}" rx="1.5" fill="${{bg}}" ${{strokeAttr}} style="cursor:pointer" onclick="selectMutAA(${{p}},'${{wt}}','${{aa}}')">
        <title>${{gene}} ${{wt}}${{p}}${{aa}} · AM=${{sr&&sr[1]!==null?sr[1].toFixed(3):'—'}} · IF1=${{sr&&sr[4]!==null?sr[4].toFixed(2):'—'}} · ESM2=${{sr&&sr[2]!==null?sr[2].toFixed(2):'—'}}${{sr&&sr[5]>0?' · TCGA n='+sr[5]:''}}${{sr&&sr[6]?' · ClinVar: '+sr[6]:''}}</title>
      </rect>`;
    }});
  }}

  const rowLbls = DMS_AA_ORDER.map((aa, ri) =>
    `<text x="${{padL - 8}}" y="${{padT + ri * ch + 13}}" font-size="10.5" font-family="monospace" font-weight="600" fill="#202124" text-anchor="end">${{aa}}</text>`
  ).join('');

  wrap.innerHTML = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${{W}} ${{H}}" width="100%" height="${{H}}">
    ${{rowLbls}}${{cells}}${{colHdrs}}
    <text x="${{padL}}" y="${{H - 7}}" font-size="10.5" fill="#80868b">${{gene}} codons ${{startP}}–${{endP}} of ${{L}} aa</text>
  </svg>`;
}}

/* ==========================================================================
   Direct Interactive SVG Plots & Vector Exports Across Analytical Sub-Tabs
   ========================================================================== */
function escSvg(s) {{
  return String(s ?? '').replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');
}}

function prepareCleanSvgClone(box) {{
  const svgEl = box ? box.querySelector('svg') : null;
  if (!svgEl) return null;
  const clone = svgEl.cloneNode(true);
  clone.querySelectorAll('.svg-crosshair-overlay').forEach(n => n.remove());
  clone.querySelectorAll('.svg-hover-active').forEach(n => n.classList.remove('svg-hover-active'));
  const origVb = svgEl.getAttribute('data-orig-vb') || svgEl.getAttribute('viewBox') || '0 0 1040 360';
  clone.setAttribute('viewBox', origVb);
  clone.setAttribute('xmlns', 'http://www.w3.org/2000/svg');
  const vb = origVb.split(/\\s+/);
  const bg = document.createElementNS('http://www.w3.org/2000/svg', 'rect');
  bg.setAttribute('x', vb[0] || '0');
  bg.setAttribute('y', vb[1] || '0');
  bg.setAttribute('width', vb[2] || '1040');
  bg.setAttribute('height', vb[3] || '360');
  bg.setAttribute('fill', '#ffffff');
  clone.insertBefore(bg, clone.firstChild);
  return {{ clone, w: parseFloat(vb[2] || '1040'), h: parseFloat(vb[3] || '360') }};
}}

function downloadContainerSVG(elId, filename) {{
  const prep = prepareCleanSvgClone(document.getElementById(elId));
  if (!prep) return;
  const xml = '<?xml version="1.0" encoding="UTF-8"?>\\n' + new XMLSerializer().serializeToString(prep.clone);
  const a = document.createElement('a');
  a.href = URL.createObjectURL(new Blob([xml], {{type: 'image/svg+xml;charset=utf-8'}}));
  a.download = filename || 'miRBioGenAtlas_plot.svg';
  a.click();
}}

function downloadContainerPNG(elId, filename) {{
  const prep = prepareCleanSvgClone(document.getElementById(elId));
  if (!prep || typeof Image === 'undefined') return;
  const scale = 2.0;
  const xml = new XMLSerializer().serializeToString(prep.clone);
  const url = URL.createObjectURL(new Blob([xml], {{type: 'image/svg+xml;charset=utf-8'}}));
  const img = new Image();
  img.onload = () => {{
    const canvas = document.createElement('canvas');
    canvas.width = Math.round(prep.w * scale);
    canvas.height = Math.round(prep.h * scale);
    const ctx = canvas.getContext('2d');
    ctx.fillStyle = '#ffffff';
    ctx.fillRect(0, 0, canvas.width, canvas.height);
    ctx.drawImage(img, 0, 0, canvas.width, canvas.height);
    URL.revokeObjectURL(url);
    const a = document.createElement('a');
    a.href = canvas.toDataURL('image/png');
    a.download = filename || ((elId || 'miRBioGenAtlas_plot') + '_2x.png');
    a.click();
  }};
  img.src = url;
}}

function ensureSvgOrigVb(svgEl) {{
  if (!svgEl) return [0, 0, 1040, 360];
  if (!svgEl.getAttribute('data-orig-vb')) {{
    svgEl.setAttribute('data-orig-vb', svgEl.getAttribute('viewBox') || '0 0 1040 360');
  }}
  return (svgEl.getAttribute('data-orig-vb') || '0 0 1040 360').split(/\\s+/).map(Number);
}}

function zoomSvgBox(elId, factor, cxFrac, cyFrac) {{
  const box = document.getElementById(elId);
  const svgEl = box ? box.querySelector('svg') : null;
  if (!svgEl) return;
  const [ox, oy, ow, oh] = ensureSvgOrigVb(svgEl);
  const cur = (svgEl.getAttribute('viewBox') || `${{ox}} ${{oy}} ${{ow}} ${{oh}}`).split(/\\s+/).map(Number);
  const nw = Math.min(ow, Math.max(ow / 8, cur[2] / factor));
  const nh = Math.min(oh, Math.max(oh / 8, cur[3] / factor));
  const fx = cxFrac !== undefined ? cxFrac : 0.5;
  const fy = cyFrac !== undefined ? cyFrac : 0.5;
  let nx = cur[0] + (cur[2] - nw) * fx;
  let ny = cur[1] + (cur[3] - nh) * fy;
  nx = Math.max(ox, Math.min(ox + ow - nw, nx));
  ny = Math.max(oy, Math.min(oy + oh - nh, ny));
  svgEl.setAttribute('viewBox', `${{nx.toFixed(1)}} ${{ny.toFixed(1)}} ${{nw.toFixed(1)}} ${{nh.toFixed(1)}}`);
  if (box.classList) box.classList.toggle('is-zoomed', nw < ow - 1);
}}

function resetSvgZoom(elId) {{
  const box = document.getElementById(elId);
  const svgEl = box ? box.querySelector('svg') : null;
  if (!svgEl) return;
  const [ox, oy, ow, oh] = ensureSvgOrigVb(svgEl);
  svgEl.setAttribute('viewBox', `${{ox}} ${{oy}} ${{ow}} ${{oh}}`);
  if (box.classList) box.classList.remove('is-zoomed');
}}

function openPlotLightbox(elId) {{
  const srcBox = document.getElementById(elId);
  const modal = document.getElementById('plot-lightbox-modal');
  const stage = document.getElementById('lightbox-svg-stage');
  if (!srcBox || !modal || !stage) return;
  const svgEl = srcBox.querySelector('svg');
  if (!svgEl) return;
  const clone = svgEl.cloneNode(true);
  const origVb = svgEl.getAttribute('data-orig-vb') || svgEl.getAttribute('viewBox') || '0 0 1040 360';
  clone.setAttribute('viewBox', origVb);
  clone.setAttribute('data-orig-vb', origVb);
  clone.setAttribute('height', Math.max(460, Number(clone.getAttribute('height') || 360) * 1.28));
  stage.innerHTML = '';
  stage.appendChild(clone);
  const card = srcBox.closest ? srcBox.closest('.card') : null;
  const h2 = card ? card.querySelector('h2') : null;
  const tEl = document.getElementById('lightbox-title');
  if (tEl) tEl.textContent = h2 ? h2.textContent : 'Interactive Plot Inspector';
  modal.classList.add('open');
}}

function closePlotLightbox() {{
  const modal = document.getElementById('plot-lightbox-modal');
  if (modal) modal.classList.remove('open');
}}

function decorateSvgTrackToolbar(track) {{
  if (!track || !track.id || track.id === 'lightbox-svg-stage' || !track.querySelector) return;
  const svgEl = track.querySelector('svg');
  if (!svgEl) return;
  ensureSvgOrigVb(svgEl);
  if (track.querySelector('.plot-hud-bar')) return;
  const bar = document.createElement('div');
  bar.className = 'plot-hud-bar no-print';
  const id = track.id;
  bar.innerHTML = `
    <button type="button" class="plot-hud-btn" title="Zoom in (or Shift + Scroll)" onclick="zoomSvgBox('${{id}}',1.35)">+</button>
    <button type="button" class="plot-hud-btn" title="Zoom out" onclick="zoomSvgBox('${{id}}',0.74)">&minus;</button>
    <button type="button" class="plot-hud-btn" title="Reset 1:1 view" onclick="resetSvgZoom('${{id}}')">1:1</button>
    <button type="button" class="plot-hud-btn" title="Export 2x Retina PNG" onclick="downloadContainerPNG('${{id}}','miRBioGenAtlas_${{id}}.png')">PNG</button>
    <button type="button" class="plot-hud-btn" title="Export Vector SVG" onclick="downloadContainerSVG('${{id}}','miRBioGenAtlas_${{id}}.svg')">SVG</button>
    <button type="button" class="plot-hud-btn" title="Expand fullscreen interactive plot" onclick="openPlotLightbox('${{id}}')">&#10530;</button>
  `;
  track.appendChild(bar);
}}

function initUniversalDynamicPlots() {{
  if (typeof MutationObserver === 'undefined' || !document.body) return;
  const tip = document.getElementById('dyn-plot-tip');
  let activeEl = null;
  let panState = null;

  document.querySelectorAll('.svg-track').forEach(decorateSvgTrackToolbar);
  const obs = new MutationObserver(muts => {{
    muts.forEach(m => {{
      const t = m.target && m.target.classList && m.target.classList.contains('svg-track')
        ? m.target
        : (m.target && m.target.closest ? m.target.closest('.svg-track') : null);
      if (t) decorateSvgTrackToolbar(t);
    }});
  }});
  obs.observe(document.body, {{ childList: true, subtree: true }});

  function formatTipHtml(raw) {{
    const parts = String(raw || '').split(/\\s*(?:·|\\|)\\s*/).filter(Boolean);
    if (!parts.length) return '';
    const head = `<div class="dt-head">${{escSvg(parts[0])}}</div>`;
    const rest = parts.slice(1).map(p => `<div class="dt-row">&bull; ${{escSvg(p)}}</div>`).join('');
    return head + rest;
  }}

  function positionTip(ev) {{
    if (!tip || tip.style.display === 'none') return;
    const pad = 14;
    let x = ev.clientX + pad, y = ev.clientY + pad;
    const w = tip.offsetWidth || 280, h = tip.offsetHeight || 72;
    if (x + w + 10 > window.innerWidth) x = Math.max(8, ev.clientX - w - pad);
    if (y + h + 10 > window.innerHeight) y = Math.max(8, ev.clientY - h - pad);
    tip.style.left = x + 'px';
    tip.style.top = y + 'px';
  }}

  document.addEventListener('pointerover', ev => {{
    const t = ev.target;
    if (!t || !t.closest) return;
    const svg = t.closest('.svg-track svg');
    if (!svg) return;
    let node = t;
    while (node && node !== svg) {{
      if (!node.dataset.tip) {{
        const titleNode = node.querySelector ? node.querySelector(':scope > title') : null;
        if (titleNode && titleNode.textContent) {{
          node.dataset.tip = titleNode.textContent.trim();
          titleNode.remove();
        }}
      }}
      if (node.dataset && node.dataset.tip) break;
      node = node.parentElement;
    }}
    if (node && node !== svg && node.dataset && node.dataset.tip) {{
      if (activeEl && activeEl !== node) activeEl.classList.remove('svg-hover-active');
      activeEl = node;
      activeEl.classList.add('svg-hover-active');
      if (tip) {{
        tip.innerHTML = formatTipHtml(node.dataset.tip);
        tip.style.display = 'block';
        positionTip(ev);
      }}
    }}
  }});

  document.addEventListener('pointermove', ev => {{
    if (panState) {{
      const {{ svg, track, startX, startY, vb0, ox, oy, ow, oh }} = panState;
      const rect = svg.getBoundingClientRect();
      if (rect.width > 0 && rect.height > 0) {{
        const dx = ((ev.clientX - startX) / rect.width) * vb0[2];
        const dy = ((ev.clientY - startY) / rect.height) * vb0[3];
        const nx = Math.max(ox, Math.min(ox + ow - vb0[2], vb0[0] - dx));
        const ny = Math.max(oy, Math.min(oy + oh - vb0[3], vb0[1] - dy));
        svg.setAttribute('viewBox', `${{nx.toFixed(1)}} ${{ny.toFixed(1)}} ${{vb0[2].toFixed(1)}} ${{vb0[3].toFixed(1)}}`);
      }}
      return;
    }}
    if (tip && tip.style.display === 'block') positionTip(ev);
  }});

  document.addEventListener('pointerout', ev => {{
    if (!activeEl) return;
    const rel = ev.relatedTarget;
    if (rel && activeEl.contains && activeEl.contains(rel)) return;
    activeEl.classList.remove('svg-hover-active');
    activeEl = null;
    if (tip) tip.style.display = 'none';
  }});

  document.addEventListener('wheel', ev => {{
    if (!ev.shiftKey && !ev.ctrlKey && !ev.metaKey) return;
    const track = ev.target && ev.target.closest ? ev.target.closest('.svg-track') : null;
    if (!track || !track.id) return;
    const svg = track.querySelector('svg');
    if (!svg) return;
    ev.preventDefault();
    const rect = svg.getBoundingClientRect();
    const fx = rect.width > 0 ? (ev.clientX - rect.left) / rect.width : 0.5;
    const fy = rect.height > 0 ? (ev.clientY - rect.top) / rect.height : 0.5;
    zoomSvgBox(track.id, ev.deltaY < 0 ? 1.24 : 0.80, fx, fy);
  }}, {{ passive: false }});

  document.addEventListener('pointerdown', ev => {{
    const track = ev.target && ev.target.closest ? ev.target.closest('.svg-track') : null;
    if (!track || ev.target.closest('.plot-hud-bar')) return;
    const svg = track.querySelector('svg');
    if (!svg) return;
    const [ox, oy, ow, oh] = ensureSvgOrigVb(svg);
    const vb0 = (svg.getAttribute('viewBox') || `${{ox}} ${{oy}} ${{ow}} ${{oh}}`).split(/\\s+/).map(Number);
    if (vb0[2] >= ow - 1) return;
    panState = {{ svg, track, startX: ev.clientX, startY: ev.clientY, vb0, ox, oy, ow, oh }};
    track.classList.add('is-panning');
  }});

  window.addEventListener('pointerup', () => {{
    if (panState) {{
      panState.track.classList.remove('is-panning');
      panState = null;
    }}
  }});

  document.addEventListener('keydown', ev => {{
    if (ev.key === 'Escape') closePlotLightbox();
  }});
}}

/* 1. Observed TCGA Variants: Live Multi-Axis & Threshold-Recomputing 3D Scatter */
function renderTcgaScatterPlot() {{
  const wrap = document.getElementById('tcga-plm-if1-plot');
  if (!wrap) return;
  const xMode = (document.getElementById('tcga-x-axis') || {{}}).value || 'esm';
  const if1Cut = parseFloat((document.getElementById('tcga-if1-cut') || {{}}).value || '-1.5');
  const evoCut = parseFloat((document.getElementById('tcga-evo-cut') || {{}}).value || '-5.0');
  const colMode = (document.getElementById('tcga-col-mode') || {{}}).value || 'live_mech';

  const if1Badge = document.getElementById('tcga-if1-val');
  if (if1Badge) if1Badge.textContent = (if1Cut >= 0 ? '+' : '') + if1Cut.toFixed(1);
  const evoBadge = document.getElementById('tcga-evo-val');
  if (evoBadge) evoBadge.textContent = evoCut.toFixed(1);
  const evoWrap = document.getElementById('tcga-evo-wrap');
  if (evoWrap && evoWrap.style) evoWrap.style.display = (xMode === 'esm' || xMode === 'esm1v') ? 'inline-flex' : 'none';

  const getX = v => {{
    if (xMode === 'esm1v') return v.esm1v;
    if (xMode === 'am') return v.am;
    if (xMode === 'dpocket') {{
      const ds = [v.dna, v.dmet].filter(d => d !== null && d !== undefined);
      return ds.length ? Math.min(...ds) : null;
    }}
    return v.esm;
  }};

  const pts = (currentFilteredVars || []).filter(v => getX(v) !== null && getX(v) !== undefined && v.if1 !== null);
  if (!pts.length) {{
    wrap.innerHTML = '<div style="padding:18px;text-align:center;color:var(--ink-3);font-size:12.5px;">No missense variants with paired coordinates match the current filter (truncating variants lack missense fold scores).</div>';
    return;
  }}
  const W = 1040, H = 295, padL = 64, padR = 28, padT = 28, padB = 42;
  const pw = W - padL - padR, ph = H - padT - padB;
  const yMin = -12.5, yMax = 4.0;
  let xMin = -16.5, xMax = 2.0, xTicks = [-15, -12, -9, -6, -3, 0], xAxisLbl = 'ESM-2 Evolutionary Sequence Log-Likelihood Ratio (Δℓ · more negative = stronger evolutionary constraint)', xCutVal = evoCut;
  if (xMode === 'esm1v') {{
    xAxisLbl = 'ESM-1v (650M) Zero-Shot Log-Likelihood Ratio (Δℓ · more negative = stronger evolutionary constraint)';
    xCutVal = evoCut;
  }} else if (xMode === 'am') {{
    xMin = 0.0; xMax = 1.02; xTicks = [0, 0.2, 0.4, 0.564, 0.8, 1.0];
    xAxisLbl = 'AlphaMissense Pathogenicity Probability (0–1 · ≥ 0.564 Pathogenic)';
    xCutVal = 0.564;
  }} else if (xMode === 'dpocket') {{
    xMin = 0.0; xMax = 35.0; xTicks = [0, 6, 12, 18, 25, 32];
    xAxisLbl = 'Minimum Heavy-Atom Distance to Bound RNA / Catalytic Metal in Cryo-EM PDB (Å · ≤ 6.0 Å Active Pocket)';
    xCutVal = 6.0;
  }}
  const sx = x => padL + ((Math.max(xMin, Math.min(xMax, x)) - xMin) / (xMax - xMin)) * pw;
  const sy = y => padT + (1 - (Math.max(yMin, Math.min(yMax, y)) - yMin) / (yMax - yMin)) * ph;

  const xThr = sx(xCutVal), yThr = sy(if1Cut);
  let grid = '';
  xTicks.forEach(xv => {{
    const x = sx(xv);
    grid += `<line x1="${{x.toFixed(1)}}" y1="${{padT}}" x2="${{x.toFixed(1)}}" y2="${{padT + ph}}" stroke="#eef1f5" stroke-width="1"/>`;
    grid += `<text x="${{x.toFixed(1)}}" y="${{padT + ph + 15}}" font-size="10.5" font-family="monospace" fill="#5f6368" text-anchor="middle">${{xv}}</text>`;
  }});
  [-12, -9, -6, -3, 0, 3].forEach(yv => {{
    const y = sy(yv);
    grid += `<line x1="${{padL}}" y1="${{y.toFixed(1)}}" x2="${{padL + pw}}" y2="${{y.toFixed(1)}}" stroke="#eef1f5" stroke-width="1"/>`;
    grid += `<text x="${{padL - 8}}" y="${{(y + 3.5).toFixed(1)}}" font-size="10.5" font-family="monospace" fill="#5f6368" text-anchor="end">${{yv > 0 ? '+' + yv : yv}}</text>`;
  }});

  const isConstrainedLive = v => {{
    const xv = getX(v);
    if (xMode === 'am') return xv >= 0.564;
    if (xMode === 'dpocket') return xv <= 6.0 && (v.am === null || v.am >= 0.564 || (v.esm !== null && v.esm <= -5.0));
    return xv <= evoCut || (v.am !== null && v.am >= 0.564);
  }};

  let nAct = 0, nUnf = 0, nNeu = 0;
  pts.forEach(v => {{
    if (isConstrainedLive(v)) {{
      if (v.if1 > if1Cut) nAct++; else nUnf++;
    }} else {{
      nNeu++;
    }}
  }});

  const genePalette = {{ DICER1: '#c5221f', DROSHA: '#00709b', DGCR8: '#0284c7', AGO2: '#7c3aed', AGO1: '#8b5cf6', SMAD4: '#137333', TP53: '#d97706' }};
  const sortedPts = (pts.length > 850
    ? [...pts.filter(v => v.n >= 2 || isConstrainedLive(v) || v.cv), ...pts.filter(v => v.n < 2 && !isConstrainedLive(v) && !v.cv).filter((_, i) => i % 2 === 0)]
    : [...pts]
  ).sort((a, b) => a.n - b.n);

  let dots = '';
  sortedPts.forEach(v => {{
    const xv = getX(v);
    const x = sx(xv), y = sy(v.if1);
    const r = (2.8 + Math.min(5.8, Math.log2(v.n + 1) * 1.15)).toFixed(1);
    const cns = isConstrainedLive(v);
    const liveCls = cns ? (v.if1 > if1Cut ? 'Fold-Preserving Active/Interface' : 'Thermodynamic Unfolding') : 'Tolerated / Neutral';
    let col = cns ? (v.if1 > if1Cut ? '#c5221f' : '#d97706') : '#00709b';
    if (colMode === 'clinvar') {{
      col = /Pathogenic/i.test(v.cv) ? '#c5221f' : (/Benign/i.test(v.cv) ? '#137333' : '#94a3b8');
    }} else if (colMode === 'gene') {{
      col = genePalette[v.g] || '#64748b';
    }}
    const op = v.n >= 3 ? '0.88' : '0.64';
    const cleanP = v.p.replace(/^p\\./i, '');
    const jumpArg = /^[A-Z]\\d+[A-Z]$/.test(cleanP) ? cleanP : (v.pos > 0 ? String(v.pos) : '');
    const clickAttr = jumpArg ? `style="cursor:pointer" onclick="openVariantIn3D('${{v.g}}','${{jumpArg}}')"` : '';
    dots += `<circle cx="${{x.toFixed(1)}}" cy="${{y.toFixed(1)}}" r="${{r}}" fill="${{col}}" fill-opacity="${{op}}" stroke="#ffffff" stroke-width="0.7" ${{clickAttr}}>
      <title>${{escSvg(v.g + ' ' + v.p)}} (TCGA n=${{v.n}}) · ${{liveCls}} · ESM-2=${{v.esm !== null ? v.esm.toFixed(2) : '—'}} · ESM-IF1 ΔlogP=${{v.if1.toFixed(2)}} · AM=${{v.am !== null ? v.am.toFixed(3) : '—'}} · Click to view in 3D</title>
    </circle>`;
  }});

  const topHot = [...pts].sort((a, b) => (b.n - a.n) || ((b.am || 0) - (a.am || 0))).slice(0, 8);
  const placed = [];
  let lbls = '';
  topHot.forEach(v => {{
    const x = sx(getX(v)), y = sy(v.if1);
    let ly = y - 8;
    for (let k = 0; k < placed.length; k++) {{
      if (Math.abs(placed[k][0] - x) < 78 && Math.abs(placed[k][1] - ly) < 13) ly += 14;
    }}
    ly = Math.max(padT + 11, Math.min(padT + ph - 6, ly));
    placed.push([x, ly]);
    const anchor = x > padL + pw - 115 ? 'end' : 'start';
    const lx = anchor === 'end' ? x - 7 : x + 7;
    lbls += `<text x="${{lx.toFixed(1)}}" y="${{ly.toFixed(1)}}" font-size="10" font-family="monospace" font-weight="600" fill="#202124" text-anchor="${{anchor}}">${{escSvg(v.g + ' ' + v.p.replace(/^p\\./i, ''))}} (n=${{v.n}})</text>`;
  }});

  const qX0 = xMode === 'am' ? xThr : padL;
  const qW = xMode === 'am' ? (padL + pw - xThr) : (xThr - padL);
  wrap.innerHTML = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${{W}} ${{H}}" width="100%" height="${{H}}">
    <rect x="${{qX0.toFixed(1)}}" y="${{padT}}" width="${{Math.max(0, qW).toFixed(1)}}" height="${{Math.max(0, yThr - padT).toFixed(1)}}" fill="rgba(197,34,31,0.048)"/>
    <rect x="${{qX0.toFixed(1)}}" y="${{yThr.toFixed(1)}}" width="${{Math.max(0, qW).toFixed(1)}}" height="${{Math.max(0, padT + ph - yThr).toFixed(1)}}" fill="rgba(217,119,6,0.048)"/>
    ${{grid}}
    <line x1="${{xThr.toFixed(1)}}" y1="${{padT}}" x2="${{xThr.toFixed(1)}}" y2="${{padT + ph}}" stroke="#64748b" stroke-width="1.3" stroke-dasharray="4,3"/>
    <line x1="${{padL}}" y1="${{yThr.toFixed(1)}}" x2="${{padL + pw}}" y2="${{yThr.toFixed(1)}}" stroke="#c5221f" stroke-width="1.4" stroke-dasharray="5,3"/>
    <rect x="${{padL}}" y="${{padT}}" width="${{pw}}" height="${{ph}}" fill="none" stroke="#dadce0" stroke-width="1"/>
    <text x="${{padL + 8}}" y="${{padT + 14}}" font-size="10.5" font-weight="600" fill="#c5221f">Fold-Preserving Active-Site / Interface (&Delta;logP &gt; ${{if1Cut.toFixed(1)}}, n = ${{nAct}})</text>
    <text x="${{padL + 8}}" y="${{padT + ph - 8}}" font-size="10.5" font-weight="600" fill="#b06000">Thermodynamic Core-Unfolding (&Delta;logP &le; ${{if1Cut.toFixed(1)}}, n = ${{nUnf}})</text>
    <text x="${{padL + pw - 8}}" y="${{padT + 14}}" font-size="10.5" fill="#00709b" text-anchor="end">Tolerated / Neutral (n = ${{nNeu}})</text>
    ${{dots}}${{lbls}}
    <text x="${{padL + pw / 2}}" y="${{H - 7}}" font-size="11.5" font-weight="600" fill="#202124" text-anchor="middle">${{escSvg(xAxisLbl)}}</text>
    <text x="16" y="${{padT + ph / 2}}" font-size="11.5" font-weight="600" fill="#202124" text-anchor="middle" transform="rotate(-90 16 ${{padT + ph / 2}})">ESM-IF1 3D Fold &Delta;logP</text>
  </svg>
  <div class="plot-legend">
    <span class="leg-item"><i class="dot dot-crimson"></i>Fold-preserving catalytic / interface (${{nAct}})</span>
    <span class="leg-item"><i class="dot dot-amber"></i>Thermodynamic core-unfolding (${{nUnf}})</span>
    <span class="leg-item"><i class="dot dot-petrol"></i>Tolerated / passenger (${{nNeu}})</span>
    <span class="meta-note" style="margin-left:auto;">Drag sliders above to recompute quadrant counts live &middot; Click any dot for 3D rotamer</span>
  </div>`;
}}

let selectedBurdenStudy = '';
function highlightCohortRow(acronym) {{
  selectedBurdenStudy = selectedBurdenStudy === acronym ? '' : acronym;
  renderPathwayBurdenPlot();
  const tb = document.querySelector('#cohort-burden-table tbody');
  if (!tb) return;
  Array.from(tb.querySelectorAll('tr') || []).forEach(tr => {{
    const match = selectedBurdenStudy && tr.textContent.includes(selectedBurdenStudy);
    tr.classList.toggle('row-flash', Boolean(match));
    if (match && tr.scrollIntoView) tr.scrollIntoView({{ behavior: 'smooth', block: 'nearest' }});
  }});
}}

/* 2. 32-Study Pan-Cancer Pathway Burden Dumbbell Plot (Dynamic Sort & Layer Toggles) */
function renderPathwayBurdenPlot() {{
  const wrap = document.getElementById('pc-burden-plot');
  if (!wrap || !ATLAS.top_tumours || !ATLAS.top_tumours.length) return;
  const sortBy = (document.getElementById('pc-sort-by') || {{}}).value || 'c10';
  const ck = id => {{ const el = document.getElementById(id); return el ? (el.checked !== false) : true; }};
  const shC10 = ck('pc-sh-c10'), shE12 = ck('pc-sh-e12'), shP14 = ck('pc-sh-p14'), shBrd = ck('pc-sh-brd');
  const hideLowN = Boolean((document.getElementById('pc-hide-lown') || {{}}).checked);

  let rows = [...ATLAS.top_tumours];
  if (hideLowN) rows = rows.filter(r => r.low_coverage_N_lt_100 !== '1');
  rows.sort((a, b) => {{
    if (sortBy === 'e12') return Number(b.patient_prop_extended12_strict) - Number(a.patient_prop_extended12_strict);
    if (sortBy === 'p14') return Number(b.patient_prop_panel14_strict) - Number(a.patient_prop_panel14_strict);
    if (sortBy === 'brd') return Number(b.patient_prop_core10_any_alter) - Number(a.patient_prop_core10_any_alter);
    if (sortBy === 'infl') return (Number(b.patient_prop_core10_any_alter) - Number(b.patient_prop_core10_strict)) - (Number(a.patient_prop_core10_any_alter) - Number(a.patient_prop_core10_strict));
    if (sortBy === 'n') return Number(b.N) - Number(a.N);
    return Number(b.patient_prop_core10_strict) - Number(a.patient_prop_core10_strict);
  }});

  const rowH = 19.5, padL = 78, padR = 54, padT = 30, padB = 38;
  const W = 1040, H = Math.round(padT + rows.length * rowH + padB);
  const pw = W - padL - padR, ph = rows.length * rowH;
  const sx = pct => padL + (Math.max(0, Math.min(100, pct)) / 100) * pw;

  let grid = '';
  [0, 20, 40, 60, 80, 100].forEach(tk => {{
    const x = sx(tk);
    grid += `<line x1="${{x.toFixed(1)}}" y1="${{padT}}" x2="${{x.toFixed(1)}}" y2="${{(padT + ph).toFixed(1)}}" stroke="#eef1f5" stroke-width="1"/>`;
    grid += `<text x="${{x.toFixed(1)}}" y="${{(padT + ph + 15).toFixed(1)}}" font-size="10.5" font-family="monospace" fill="#5f6368" text-anchor="middle">${{tk}}%</text>`;
  }});

  let items = '';
  rows.forEach((r, idx) => {{
    const y = padT + idx * rowH + rowH * 0.52;
    const c10 = Number(r.patient_prop_core10_strict) * 100;
    const e12 = Number(r.patient_prop_extended12_strict) * 100;
    const p14 = Number(r.patient_prop_panel14_strict) * 100;
    const brd = Number(r.patient_prop_core10_any_alter) * 100;
    const x10 = sx(c10), x12 = sx(e12), x14 = sx(p14), xBrd = sx(brd);
    const lowFlag = r.low_coverage_N_lt_100 === '1' ? '*' : '';
    const isSel = selectedBurdenStudy === r.tumour_acronym;
    if (isSel) {{
      items += `<rect x="${{padL - 70}}" y="${{(padT + idx * rowH).toFixed(1)}}" width="${{pw + 115}}" height="${{rowH}}" fill="rgba(0,112,155,0.10)"/>`;
    }} else if (idx % 2 === 1) {{
      items += `<rect x="${{padL}}" y="${{(padT + idx * rowH).toFixed(1)}}" width="${{pw}}" height="${{rowH}}" fill="#fafbfc"/>`;
    }}
    items += `<g style="cursor:pointer" onclick="highlightCohortRow('${{r.tumour_acronym}}')">`;
    if (shC10 && shBrd) items += `<line x1="${{x10.toFixed(1)}}" y1="${{y.toFixed(1)}}" x2="${{xBrd.toFixed(1)}}" y2="${{y.toFixed(1)}}" stroke="#cbd5e1" stroke-width="2"/>`;
    if (shC10 && shP14) items += `<line x1="${{x10.toFixed(1)}}" y1="${{y.toFixed(1)}}" x2="${{x14.toFixed(1)}}" y2="${{y.toFixed(1)}}" stroke="#00709b" stroke-width="2" stroke-opacity="0.55"/>`;
    if (shBrd) items += `<circle cx="${{xBrd.toFixed(1)}}" cy="${{y.toFixed(1)}}" r="3.6" fill="#ffffff" stroke="#64748b" stroke-width="1.6"><title>${{r.tumour_acronym}} (N=${{r.N}}) · Core-10 Broad (GISTIC2≠0 + Mut): ${{brd.toFixed(1)}}% · Arm inflation removed = ${{(brd - c10).toFixed(1)}}%</title></circle>`;
    if (shP14) items += `<circle cx="${{x14.toFixed(1)}}" cy="${{y.toFixed(1)}}" r="3.5" fill="#00709b"><title>${{r.tumour_acronym}} (N=${{r.N}}) · Panel-14 Strict (+SMAD2/4): ${{p14.toFixed(1)}}%</title></circle>`;
    if (shE12) items += `<circle cx="${{x12.toFixed(1)}}" cy="${{y.toFixed(1)}}" r="3.1" fill="#d97706"><title>${{r.tumour_acronym}} (N=${{r.N}}) · Extended-12 Strict (+LIN28A/B): ${{e12.toFixed(1)}}%</title></circle>`;
    if (shC10) items += `<circle cx="${{x10.toFixed(1)}}" cy="${{y.toFixed(1)}}" r="4.3" fill="#c5221f" stroke="#ffffff" stroke-width="0.9"><title>${{r.tumour_acronym}} (N=${{r.N}}) · Core-10 Strict (Mut or Focal ±2): ${{c10.toFixed(1)}}% · Click row to highlight in table</title></circle>`;
    items += `<text x="${{padL - 8}}" y="${{(y + 3.5).toFixed(1)}}" font-size="10.5" font-family="monospace" font-weight="${{isSel ? '700' : '600'}}" fill="${{isSel ? '#00709b' : '#202124'}}" text-anchor="end">${{r.tumour_acronym}}${{lowFlag}}</text>`;
    const rightMost = Math.max(shBrd ? xBrd : padL, shP14 ? x14 : padL, shE12 ? x12 : padL, shC10 ? x10 : padL);
    items += `<text x="${{(rightMost + 6).toFixed(1)}}" y="${{(y + 3.5).toFixed(1)}}" font-size="9.5" font-family="monospace" fill="#5f6368">${{c10.toFixed(1)}}%</text></g>`;
  }});

  wrap.innerHTML = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${{W}} ${{H}}" width="100%" height="${{H}}">
    <text x="${{padL}}" y="18" font-size="11.5" font-weight="600" fill="#202124">${{rows.length}} TCGA Cohorts &middot; Synteny-Aware Pathway Burden vs Arm-Level CNA Inflation</text>
    ${{grid}}${{items}}
    <rect x="${{padL}}" y="${{padT}}" width="${{pw}}" height="${{ph.toFixed(1)}}" fill="none" stroke="#dadce0" stroke-width="1"/>
    <text x="${{padL + pw / 2}}" y="${{H - 7}}" font-size="11.5" font-weight="600" fill="#202124" text-anchor="middle">Percentage of Sequenced + CNA-Profiled Patients Altered (%)</text>
  </svg>
  <div class="plot-legend">
    <span class="leg-item"><i class="dot dot-crimson"></i>Core-10 Strict (Mut or Focal &plusmn;2)</span>
    <span class="leg-item"><i class="dot dot-amber"></i>Extended-12 Strict (+LIN28A/B)</span>
    <span class="leg-item"><i class="dot dot-petrol"></i>Panel-14 Strict (+SMAD2/4)</span>
    <span class="leg-item"><span style="display:inline-block;width:9px;height:9px;border-radius:50%;border:1.6px solid #64748b;background:#fff;"></span>Core-10 Broad (any GISTIC2 &ne; 0)</span>
    <span class="meta-note" style="margin-left:auto;">Click any study row to highlight in table &middot; Toggle layers or sort order above</span>
  </div>`;
}}

/* 3. Small-RNA & RISC Target Benchmarks: Rank-Biserial Forest + Median-Shift Dumbbell */
function renderMirBenchPlot() {{
  const wrap = document.getElementById('mir-bench-plot');
  if (!wrap || !ATLAS.mir_bench || !ATLAS.mir_bench.length) return;
  const rows = ATLAS.mir_bench;
  const W = 1040, H = 338, padT = 34, padB = 38;
  const L_x0 = 188, L_x1 = 528, L_w = L_x1 - L_x0;
  const rowH = (H - padT - padB) / rows.length;
  const sxR = r => L_x0 + ((Math.max(-1, Math.min(1, r)) + 1) / 2) * L_w;
  const xZeroL = sxR(0);

  const shortNames = {{
    B1: 'B1 · DICER1 IIIb vs WT (5p:3p)',
    B2: 'B2 · DICER1 IIIb vs VUS (5p:3p)',
    B3: 'B3 · Benign VUS vs WT [Ctrl]',
    B4: 'B4 · DICER1 IIIb 5p Linear Frac',
    B5: 'B5 · AGO2 miR-451a Bypass [Ctrl]',
    B6: 'B6 · LIN28A/B vs Silent (let-7)',
    B7: 'B7 · TP53 Mut vs WT (miR-34)',
    B8: 'B8 · AGO2 +2 vs Del Global RPM',
    B9: 'B9 · DICER1 IIIb let-7 Target Z',
    B10: 'B10 · DICER1 IIIb miR-200 3p [Ctrl]',
    B11: 'B11 · LIN28A/B let-7 Target Z',
    B12: 'B12 · miR-200 Q1 vs Q4 EMT Z'
  }};

  let leftSvg = '';
  [-1.0, -0.5, 0.0, 0.5, 1.0].forEach(v => {{
    const x = sxR(v);
    leftSvg += `<line x1="${{x.toFixed(1)}}" y1="${{padT}}" x2="${{x.toFixed(1)}}" y2="${{H - padB}}" stroke="${{v===0?'#94a3b8':'#eef1f5'}}" stroke-width="${{v===0?1.3:1}}" ${{v===0?'stroke-dasharray="3,2"':''}}/>`;
    leftSvg += `<text x="${{x.toFixed(1)}}" y="${{H - padB + 15}}" font-size="10" font-family="monospace" fill="#5f6368" text-anchor="middle">${{v > 0 ? '+' + v.toFixed(1) : v.toFixed(1)}}</text>`;
  }});

  rows.forEach((b, i) => {{
    const code = b.benchmark_id.split('_')[0];
    const rb = Number(b.rank_biserial_r || 0);
    const pNum = parseFloat(b.p_value_two_sided);
    const y = padT + (i + 0.5) * rowH;
    const x = sxR(rb);
    const sig = pNum < 0.01;
    const col = !sig ? '#94a3b8' : (rb < 0 ? '#c5221f' : '#00709b');
    const bx = Math.min(xZeroL, x), bw = Math.max(1.5, Math.abs(x - xZeroL));
    leftSvg += `<rect x="${{bx.toFixed(1)}}" y="${{(y - 4.5).toFixed(1)}}" width="${{bw.toFixed(1)}}" height="9" rx="2" fill="${{col}}" fill-opacity="0.24"/>`;
    leftSvg += `<line x1="${{xZeroL.toFixed(1)}}" y1="${{y.toFixed(1)}}" x2="${{x.toFixed(1)}}" y2="${{y.toFixed(1)}}" stroke="${{col}}" stroke-width="2.2"/>`;
    leftSvg += `<circle cx="${{x.toFixed(1)}}" cy="${{y.toFixed(1)}}" r="4" fill="${{col}}">
      <title>${{escSvg(b.benchmark_id)}} · r_rb=${{rb.toFixed(3)}} · Shift=${{Number(b.median_shift_A_minus_B).toFixed(3)}} · p=${{b.p_value_two_sided}}</title>
    </circle>`;
    leftSvg += `<text x="${{L_x0 - 8}}" y="${{(y + 3.5).toFixed(1)}}" font-size="10" font-family="monospace" font-weight="${{sig?'600':'400'}}" fill="#202124" text-anchor="end">${{shortNames[code] || code}}</text>`;
    const pTxt = pNum < 0.001 ? b.p_value_two_sided : pNum.toFixed(2);
    leftSvg += `<text x="${{L_x1 + 6}}" y="${{(y + 3.5).toFixed(1)}}" font-size="9.5" font-family="monospace" fill="${{sig?'#202124':'#80868b'}}">p=${{pTxt}}</text>`;
  }});

  const subCodes = ['B1', 'B2', 'B3', 'B9', 'B10', 'B11', 'B12'];
  const subRows = rows.filter(b => subCodes.includes(b.benchmark_id.split('_')[0]));
  const R_x0 = 678, R_x1 = 1008, R_w = R_x1 - R_x0;
  const rRowH = (H - padT - padB) / subRows.length;
  const sxM = v => R_x0 + ((Math.max(-0.45, Math.min(0.60, v)) + 0.45) / 1.05) * R_w;

  let rightSvg = '';
  [-0.4, -0.2, 0.0, 0.2, 0.4, 0.6].forEach(v => {{
    const x = sxM(v);
    rightSvg += `<line x1="${{x.toFixed(1)}}" y1="${{padT}}" x2="${{x.toFixed(1)}}" y2="${{H - padB}}" stroke="${{Math.abs(v)<1e-6?'#94a3b8':'#eef1f5'}}" stroke-width="${{Math.abs(v)<1e-6?1.3:1}}" ${{Math.abs(v)<1e-6?'stroke-dasharray="3,2"':''}}/>`;
    rightSvg += `<text x="${{x.toFixed(1)}}" y="${{H - padB + 15}}" font-size="10" font-family="monospace" fill="#5f6368" text-anchor="middle">${{v > 0 ? '+' + v.toFixed(1) : v.toFixed(1)}}</text>`;
  }});

  subRows.forEach((b, i) => {{
    const code = b.benchmark_id.split('_')[0];
    const mA = Number(b.median_group_A), mB = Number(b.median_group_B);
    const sh = Number(b.median_shift_A_minus_B);
    const pNum = parseFloat(b.p_value_two_sided);
    const y = padT + (i + 0.5) * rRowH;
    const xA = sxM(mA), xB = sxM(mB);
    const col = pNum >= 0.01 ? '#94a3b8' : (sh < 0 ? '#c5221f' : '#00709b');
    rightSvg += `<line x1="${{xB.toFixed(1)}}" y1="${{y.toFixed(1)}}" x2="${{xA.toFixed(1)}}" y2="${{y.toFixed(1)}}" stroke="${{col}}" stroke-width="2.4"/>`;
    rightSvg += `<circle cx="${{xB.toFixed(1)}}" cy="${{y.toFixed(1)}}" r="4.2" fill="#ffffff" stroke="#64748b" stroke-width="1.8"><title>${{code}} Control (${{b.group_B}}, n=${{b.n_group_B}}): Median = ${{mB.toFixed(3)}}</title></circle>`;
    rightSvg += `<circle cx="${{xA.toFixed(1)}}" cy="${{y.toFixed(1)}}" r="4.6" fill="${{col}}"><title>${{code}} Altered (${{b.group_A}}, n=${{b.n_group_A}}): Median = ${{mA.toFixed(3)}} (Δ = ${{sh>=0?'+':''}}${{sh.toFixed(3)}})</title></circle>`;
    rightSvg += `<text x="${{R_x0 - 8}}" y="${{(y + 3.5).toFixed(1)}}" font-size="10" font-family="monospace" font-weight="600" fill="#202124" text-anchor="end">${{code}}</text>`;
  }});

  wrap.innerHTML = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${{W}} ${{H}}" width="100%" height="${{H}}">
    <text x="${{L_x0}}" y="20" font-size="11.5" font-weight="600" fill="#202124">A. Effect Size Across All 12 Benchmarks (Rank-Biserial r)</text>
    <text x="${{R_x0}}" y="20" font-size="11.5" font-weight="600" fill="#202124">B. Group-B Control &rarr; Group-A Altered Median Shift (5p:3p &amp; Target Z)</text>
    ${{leftSvg}}${{rightSvg}}
    <rect x="${{L_x0}}" y="${{padT}}" width="${{L_w}}" height="${{H - padT - padB}}" fill="none" stroke="#dadce0"/>
    <rect x="${{R_x0}}" y="${{padT}}" width="${{R_w}}" height="${{H - padT - padB}}" fill="none" stroke="#dadce0"/>
    <text x="${{L_x0 + L_w / 2}}" y="${{H - 6}}" font-size="11" font-weight="600" fill="#202124" text-anchor="middle">Rank-Biserial Correlation (r_rb)</text>
    <text x="${{R_x0 + R_w / 2}}" y="${{H - 6}}" font-size="11" font-weight="600" fill="#202124" text-anchor="middle">Group Median (Duplex log2 5p:3p or Target mRNA Z)</text>
  </svg>
  <div class="plot-legend">
    <span class="leg-item"><i class="dot dot-crimson"></i>Significant loss / 5p strand collapse (p &lt; 0.01)</span>
    <span class="leg-item"><i class="dot dot-petrol"></i>Significant target mRNA derepression (p &lt; 0.01)</span>
    <span class="leg-item"><span style="display:inline-block;width:9px;height:9px;border-radius:50%;background:#94a3b8;"></span>Specificity / negative control (NS)</span>
    <span class="leg-item"><span style="display:inline-block;width:9px;height:9px;border-radius:50%;border:1.8px solid #64748b;background:#fff;"></span>Group B control median</span>
  </div>`;
}}

/* 4. ClinVar Empirical Multi-Predictor ROC Curves + Live Operating Point & AUC Forest */
function renderClinvarRocPlot() {{
  const wrap = document.getElementById('clinvar-roc-plot');
  if (!wrap || !ATLAS.plots || !ATLAS.plots.roc) return;
  const subKey = (document.getElementById('roc-sub-sel') || {{}}).value || 'All15_Missense_AllStars';
  const focusKey = (document.getElementById('roc-pred-focus') || {{}}).value || 'AlphaMissense';
  const targetSpec = parseFloat((document.getElementById('roc-spec-slider') || {{}}).value || '0.95');
  const specBadge = document.getElementById('roc-spec-val');
  if (specBadge) specBadge.textContent = Math.round(targetSpec * 100) + '%';
  const rocObj = ATLAS.plots.roc[subKey];
  if (!rocObj) return;

  const W = 1040, H = 352, padT = 34, padB = 42;
  const sq = 276, x0 = 64, y0 = padT;
  const sx = fpr => x0 + fpr * sq;
  const sy = tpr => y0 + (1 - tpr) * sq;

  const preds = [
    {{ curveKey: 'AlphaMissense', csvName: 'AlphaMissense', label: 'AlphaMissense', col: '#c5221f', dash: '', sw: 2.6 }},
    {{ curveKey: 'Joint_Composite', csvName: 'Joint_Evolutionary_3D_Composite', label: 'Joint Evo+3D Composite', col: '#00709b', dash: '6,3', sw: 2.3 }},
    {{ curveKey: 'ESM1v_650M', csvName: 'neg_ESM1v_650M_LLR', label: '−ESM-1v (650M)', col: '#137333', dash: '', sw: 2.0 }},
    {{ curveKey: 'ESM2_3B', csvName: 'neg_ESM2_3B_LLR', label: '−ESM-2 (3B)', col: '#d97706', dash: '', sw: 1.9 }},
    {{ curveKey: 'ESM_IF1_3D', csvName: 'neg_ESM_IF1_3D_LLR', label: '−ESM-IF1 (3D Fold Only)', col: '#6366f1', dash: '3,2.5', sw: 1.9 }}
  ];

  let grid = '';
  [0, 0.25, 0.5, 0.75, 1.0].forEach(v => {{
    const gx = sx(v), gy = sy(v);
    grid += `<line x1="${{gx.toFixed(1)}}" y1="${{y0}}" x2="${{gx.toFixed(1)}}" y2="${{y0 + sq}}" stroke="#eef1f5"/>`;
    grid += `<line x1="${{x0}}" y1="${{gy.toFixed(1)}}" x2="${{x0 + sq}}" y2="${{gy.toFixed(1)}}" stroke="#eef1f5"/>`;
    grid += `<text x="${{gx.toFixed(1)}}" y="${{y0 + sq + 15}}" font-size="10" font-family="monospace" fill="#5f6368" text-anchor="middle">${{v.toFixed(2)}}</text>`;
    grid += `<text x="${{x0 - 8}}" y="${{(gy + 3.5).toFixed(1)}}" font-size="10" font-family="monospace" fill="#5f6368" text-anchor="end">${{v.toFixed(2)}}</text>`;
  }});

  let paths = `<line x1="${{x0}}" y1="${{y0 + sq}}" x2="${{x0 + sq}}" y2="${{y0}}" stroke="#94a3b8" stroke-width="1.2" stroke-dasharray="4,4"/>`;
  preds.slice().reverse().forEach(pr => {{
    const pts = rocObj[pr.curveKey] || [];
    if (!pts.length) return;
    const isFocus = pr.curveKey === focusKey;
    const d = pts.map((pt, i) => `${{i === 0 ? 'M' : 'L'}}${{sx(pt[0]).toFixed(1)}},${{sy(pt[1]).toFixed(1)}}`).join(' ');
    paths += `<path d="${{d}}" fill="none" stroke="${{pr.col}}" stroke-width="${{isFocus ? pr.sw + 0.9 : pr.sw}}" stroke-opacity="${{isFocus ? '1.0' : '0.68'}}" ${{pr.dash ? `stroke-dasharray="${{pr.dash}}"` : ''}}>
      <title>${{pr.label}} empirical ROC curve (${{rocObj.n_pos}} Pathogenic vs ${{rocObj.n_neg}} Benign)</title>
    </path>`;
  }});

  /* Interpolate exact empirical operating point at targetFpr = 1 - targetSpec */
  const targetFpr = Math.max(0.01, 1.0 - targetSpec);
  const fPred = preds.find(p => p.curveKey === focusKey) || preds[0];
  const fPts = rocObj[fPred.curveKey] || [];
  let opTpr = 0.0;
  for (let i = 0; i < fPts.length; i++) {{
    if (fPts[i][0] <= targetFpr + 1e-6) opTpr = Math.max(opTpr, fPts[i][1]);
    else if (i > 0 && fPts[i - 1][0] < targetFpr) {{
      const span = Math.max(1e-6, fPts[i][0] - fPts[i - 1][0]);
      opTpr = Math.max(opTpr, fPts[i - 1][1] + ((targetFpr - fPts[i - 1][0]) / span) * (fPts[i][1] - fPts[i - 1][1]));
      break;
    }}
  }}
  const lrPlus = opTpr / Math.max(0.005, targetFpr);
  const acmgStrength = lrPlus >= 18.70 ? 'PP3_Strong (+4 pts)' : (lrPlus >= 4.33 ? 'PP3_Moderate (+2 pts)' : (lrPlus >= 2.08 ? 'PP3_Supporting (+1 pt)' : 'Below PP3'));
  const ox = sx(targetFpr), oy = sy(opTpr);
  paths += `<line x1="${{ox.toFixed(1)}}" y1="${{y0}}" x2="${{ox.toFixed(1)}}" y2="${{y0 + sq}}" stroke="${{fPred.col}}" stroke-width="1.1" stroke-dasharray="3,3" stroke-opacity="0.7"/>`;
  paths += `<line x1="${{x0}}" y1="${{oy.toFixed(1)}}" x2="${{x0 + sq}}" y2="${{oy.toFixed(1)}}" stroke="${{fPred.col}}" stroke-width="1.1" stroke-dasharray="3,3" stroke-opacity="0.7"/>`;
  paths += `<circle cx="${{ox.toFixed(1)}}" cy="${{oy.toFixed(1)}}" r="6.2" fill="${{fPred.col}}" stroke="#ffffff" stroke-width="1.8">
    <title>${{fPred.label}} Operating Point · Sensitivity = ${{(opTpr*100).toFixed(1)}}% · Specificity = ${{(targetSpec*100).toFixed(0)}}% · Empirical LR+ = ${{lrPlus.toFixed(1)}} (${{acmgStrength}})</title>
  </circle>`;
  const roEl = document.getElementById('roc-live-readout');
  if (roEl) roEl.innerHTML = `Sens = <strong>${{(opTpr*100).toFixed(1)}}%</strong> &middot; LR+ = <strong>${{lrPlus.toFixed(1)}}</strong> &rarr; <span style="color:${{fPred.col}};font-weight:700;">${{acmgStrength}}</span>`;

  const csvSub = 'ClinVar_' + subKey;
  const subStats = (ATLAS.clinvar_roc || []).filter(r => r.benchmark_subset === csvSub);
  const fx0 = 560, fx1 = 915, fw = fx1 - fx0;
  const sxA = a => fx0 + ((Math.max(0.45, Math.min(1.0, a)) - 0.45) / 0.55) * fw;
  let forest = '';
  [0.5, 0.6, 0.7, 0.8, 0.9, 1.0].forEach(v => {{
    const x = sxA(v);
    forest += `<line x1="${{x.toFixed(1)}}" y1="${{y0}}" x2="${{x.toFixed(1)}}" y2="${{y0 + sq}}" stroke="${{v===0.5?'#94a3b8':'#eef1f5'}}" stroke-width="1" ${{v===0.5?'stroke-dasharray="3,3"':''}}/>`;
    forest += `<text x="${{x.toFixed(1)}}" y="${{y0 + sq + 15}}" font-size="10" font-family="monospace" fill="#5f6368" text-anchor="middle">${{v.toFixed(2)}}</text>`;
  }});

  const fRowH = sq / preds.length;
  preds.forEach((pr, idx) => {{
    const st = subStats.find(r => r.predictor === pr.csvName);
    if (!st) return;
    const auc = Number(st.roc_auc), lo = Number(st.roc_ci95_low), hi = Number(st.roc_ci95_high), prAuc = Number(st.pr_auc);
    const y = y0 + (idx + 0.5) * fRowH;
    forest += `<text x="${{fx0 - 10}}" y="${{(y + 4).toFixed(1)}}" font-size="10.5" font-weight="600" fill="#202124" text-anchor="end">${{pr.label}}</text>`;
    forest += `<line x1="${{sxA(lo).toFixed(1)}}" y1="${{(y - 5).toFixed(1)}}" x2="${{sxA(hi).toFixed(1)}}" y2="${{(y - 5).toFixed(1)}}" stroke="${{pr.col}}" stroke-width="2.4"/>`;
    forest += `<line x1="${{sxA(lo).toFixed(1)}}" y1="${{(y - 9).toFixed(1)}}" x2="${{sxA(lo).toFixed(1)}}" y2="${{(y - 1).toFixed(1)}}" stroke="${{pr.col}}" stroke-width="1.6"/>`;
    forest += `<line x1="${{sxA(hi).toFixed(1)}}" y1="${{(y - 9).toFixed(1)}}" x2="${{sxA(hi).toFixed(1)}}" y2="${{(y - 1).toFixed(1)}}" stroke="${{pr.col}}" stroke-width="1.6"/>`;
    forest += `<circle cx="${{sxA(auc).toFixed(1)}}" cy="${{(y - 5).toFixed(1)}}" r="4.8" fill="${{pr.col}}">
      <title>${{pr.label}} · ROC-AUC = ${{auc.toFixed(4)}} [${{lo.toFixed(3)}}–${{hi.toFixed(3)}}] · p = ${{st.mann_whitney_p}}</title>
    </circle>`;
    forest += `<rect x="${{fx0}}" y="${{(y + 4).toFixed(1)}}" width="${{Math.max(2, sxA(prAuc) - fx0).toFixed(1)}}" height="6" rx="3" fill="${{pr.col}}" fill-opacity="0.28">
      <title>${{pr.label}} · PR-AUC = ${{prAuc.toFixed(4)}} (baseline = ${{Number(st.pr_baseline).toFixed(3)}})</title>
    </rect>`;
    forest += `<text x="${{fx1 + 8}}" y="${{(y - 1).toFixed(1)}}" font-size="10" font-family="monospace" font-weight="600" fill="#202124">${{auc.toFixed(3)}} [${{lo.toFixed(2)}}–${{hi.toFixed(2)}}]</text>`;
    forest += `<text x="${{fx1 + 8}}" y="${{(y + 11).toFixed(1)}}" font-size="9.5" font-family="monospace" fill="#5f6368">PR-AUC ${{prAuc.toFixed(3)}}</text>`;
  }});

  wrap.innerHTML = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${{W}} ${{H}}" width="100%" height="${{H}}">
    <text x="${{x0}}" y="20" font-size="11.5" font-weight="600" fill="#202124">A. Empirical ROC Curves (${{rocObj.n_pos}} Pathogenic vs ${{rocObj.n_neg}} Benign)</text>
    <text x="${{fx0}}" y="20" font-size="11.5" font-weight="600" fill="#202124">B. ROC-AUC (95% CI Whiskers) &amp; PR-AUC Bars</text>
    ${{grid}}${{paths}}
    <rect x="${{x0}}" y="${{y0}}" width="${{sq}}" height="${{sq}}" fill="none" stroke="#dadce0"/>
    ${{forest}}
    <rect x="${{fx0}}" y="${{y0}}" width="${{fw}}" height="${{sq}}" fill="none" stroke="#dadce0"/>
    <text x="${{x0 + sq / 2}}" y="${{H - 7}}" font-size="11" font-weight="600" fill="#202124" text-anchor="middle">False Positive Rate (1 &minus; Specificity)</text>
    <text x="18" y="${{y0 + sq / 2}}" font-size="11" font-weight="600" fill="#202124" text-anchor="middle" transform="rotate(-90 18 ${{y0 + sq / 2}})">True Positive Rate (Sensitivity)</text>
    <text x="${{fx0 + fw / 2}}" y="${{H - 7}}" font-size="11" font-weight="600" fill="#202124" text-anchor="middle">Discrimination Area (ROC-AUC Circle &amp; 95% CI / Translucent PR-AUC Bar)</text>
  </svg>
  <div class="plot-legend">
    <span class="leg-item"><span class="leg-line" style="background:#c5221f;"></span>AlphaMissense</span>
    <span class="leg-item"><span class="leg-line" style="background:#00709b;"></span>Joint Evo+3D Composite</span>
    <span class="leg-item"><span class="leg-line" style="background:#137333;"></span>&minus;ESM-1v (650M)</span>
    <span class="leg-item"><span class="leg-line" style="background:#d97706;"></span>&minus;ESM-2 (3B)</span>
    <span class="leg-item"><span class="leg-line" style="background:#6366f1;"></span>&minus;ESM-IF1 (3D Fold Only &mdash; lower on active-site drivers because fold stays intact)</span>
  </div>`;
}}

/* 5. MSK-IMPACT (N = 10,945) vs TCGA (N = 10,195) Clinical Replication & DICER1 Hotspots */
function renderMskPlot() {{
  const wrap = document.getElementById('msk-rep-plot');
  if (!wrap || !ATLAS.msk_rep || !ATLAS.msk_rep.length) return;
  const W = 1040, H = 346, padT = 34, padB = 40;
  const nonTp53 = ATLAS.msk_rep.filter(m => m.geneSymbol !== 'TP53');
  const tp53Row = ATLAS.msk_rep.find(m => m.geneSymbol === 'TP53');

  const L_x0 = 78, L_x1 = 492, L_w = L_x1 - L_x0;
  const maxFreq = Math.max(4.8, Math.max(0, ...nonTp53.map(m => Math.max(Number(m.msk_mut_freq) * 100, Number(m.tcga_mut_freq_N10195) * 100))) * 1.12);
  const sxL = pct => L_x0 + (pct / maxFreq) * L_w;
  const rH = (H - padT - padB) / nonTp53.length;

  let left = '';
  [0, 1, 2, 3, 4, 5].filter(v => v <= maxFreq).forEach(v => {{
    const x = sxL(v);
    left += `<line x1="${{x.toFixed(1)}}" y1="${{padT}}" x2="${{x.toFixed(1)}}" y2="${{H - padB}}" stroke="#eef1f5"/>`;
    left += `<text x="${{x.toFixed(1)}}" y="${{H - padB + 15}}" font-size="10" font-family="monospace" fill="#5f6368" text-anchor="middle">${{v}}%</text>`;
  }});

  nonTp53.forEach((m, i) => {{
    const yTop = padT + i * rH;
    const mskP = Number(m.msk_mut_freq) * 100;
    const tcgaP = Number(m.tcga_mut_freq_N10195) * 100;
    const pktP = Number(m.msk_3dpocket_or_hotspot_freq) * 100;
    const profN = Number(m.msk_N_profiled);
    left += `<text x="${{L_x0 - 7}}" y="${{(yTop + rH * 0.66).toFixed(1)}}" font-size="10" font-family="monospace" font-weight="600" fill="${{profN > 0 ? '#202124' : '#9aa0a6'}}" text-anchor="end">${{m.geneSymbol}}</text>`;
    if (profN > 0) {{
      left += `<rect x="${{L_x0}}" y="${{(yTop + 2).toFixed(1)}}" width="${{Math.max(1.5, sxL(mskP) - L_x0).toFixed(1)}}" height="${{(rH * 0.40).toFixed(1)}}" rx="1.5" fill="#00709b">
        <title>${{m.geneSymbol}} · MSK-IMPACT (N=${{profN.toLocaleString()}}): ${{mskP.toFixed(2)}}% (${{m.msk_mut_samples_n}} tumours)</title>
      </rect>`;
      if (pktP > 0) {{
        left += `<rect x="${{L_x0}}" y="${{(yTop + 2).toFixed(1)}}" width="${{Math.max(1.5, sxL(pktP) - L_x0).toFixed(1)}}" height="${{(rH * 0.40).toFixed(1)}}" rx="1.5" fill="#c5221f">
          <title>${{m.geneSymbol}} · MSK 3D Active-Pocket (≤6 Å) Mutations: ${{pktP.toFixed(2)}}%</title>
        </rect>`;
      }}
    }}
    left += `<rect x="${{L_x0}}" y="${{(yTop + 2 + rH * 0.44).toFixed(1)}}" width="${{Math.max(1.5, sxL(tcgaP) - L_x0).toFixed(1)}}" height="${{(rH * 0.36).toFixed(1)}}" rx="1.5" fill="#94a3b8">
      <title>${{m.geneSymbol}} · TCGA PanCancer Atlas (N=10,195): ${{tcgaP.toFixed(2)}}%</title>
    </rect>`;
  }});

  const topDicer = (ATLAS.msk_dicer || []).slice(0, 10);
  const R_x0 = 678, R_x1 = 1006, R_w = R_x1 - R_x0;
  const maxD = Math.max(5.0, Math.max(0, ...topDicer.map(d => Number(d.dicer1_mut_freq) * 100)) * 1.15);
  const sxR = pct => R_x0 + (pct / maxD) * R_w;
  const dH = (H - padT - padB) / Math.max(1, topDicer.length);

  let right = '';
  const stepD = maxD > 12 ? 5 : 2;
  for (let v = 0; v <= maxD; v += stepD) {{
    const x = sxR(v);
    right += `<line x1="${{x.toFixed(1)}}" y1="${{padT}}" x2="${{x.toFixed(1)}}" y2="${{H - padB}}" stroke="#eef1f5"/>`;
    right += `<text x="${{x.toFixed(1)}}" y="${{H - padB + 15}}" font-size="10" font-family="monospace" fill="#5f6368" text-anchor="middle">${{v}}%</text>`;
  }}

  topDicer.forEach((d, i) => {{
    const y = padT + (i + 0.5) * dH;
    const totP = Number(d.dicer1_mut_freq) * 100;
    const hotP = Number(d.dicer1_rnase3b_hotspot_freq) * 100;
    const lbl = d.msk_cancer_type.length > 24 ? d.msk_cancer_type.slice(0, 23) + '…' : d.msk_cancer_type;
    right += `<text x="${{R_x0 - 8}}" y="${{(y + 3.5).toFixed(1)}}" font-size="10" fill="#202124" text-anchor="end">${{escSvg(lbl)}}</text>`;
    right += `<rect x="${{R_x0}}" y="${{(y - 6).toFixed(1)}}" width="${{Math.max(2, sxR(totP) - R_x0).toFixed(1)}}" height="12" rx="2.5" fill="#cbd5e1">
      <title>${{escSvg(d.msk_cancer_type)}} (N=${{d.N_samples}}) · Total DICER1 Mut: ${{d.dicer1_mut_n}} (${{totP.toFixed(2)}}%)</title>
    </rect>`;
    if (hotP > 0) {{
      right += `<rect x="${{R_x0}}" y="${{(y - 6).toFixed(1)}}" width="${{Math.max(2, sxR(hotP) - R_x0).toFixed(1)}}" height="12" rx="2.5" fill="#c5221f">
        <title>${{escSvg(d.msk_cancer_type)}} · RNase IIIb Catalytic Hotspot (E1705/D1709/G1809/D1810/E1813): ${{d.dicer1_rnase3b_hotspot_n}} (${{hotP.toFixed(2)}}%)</title>
      </rect>`;
    }}
    right += `<text x="${{(sxR(totP) + 5).toFixed(1)}}" y="${{(y + 3.5).toFixed(1)}}" font-size="9.5" font-family="monospace" fill="#5f6368">${{totP.toFixed(1)}}% (${{d.dicer1_rnase3b_hotspot_n}} IIIb)</text>`;
  }});

  const tp53Note = tp53Row ? `TP53 positive control: MSK ${{(Number(tp53Row.msk_mut_freq)*100).toFixed(1)}}% vs TCGA ${{(Number(tp53Row.tcga_mut_freq_N10195)*100).toFixed(1)}}%` : '';

  wrap.innerHTML = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${{W}} ${{H}}" width="100%" height="${{H}}">
    <text x="${{L_x0}}" y="20" font-size="11.5" font-weight="600" fill="#202124">A. 14-Gene Biogenesis Somatic Mutation % (MSK vs TCGA)</text>
    <text x="${{R_x0}}" y="20" font-size="11.5" font-weight="600" fill="#202124">B. MSK-IMPACT Cancer Types Enriched for DICER1 &amp; RNase IIIb</text>
    ${{left}}${{right}}
    <rect x="${{L_x0}}" y="${{padT}}" width="${{L_w}}" height="${{H - padT - padB}}" fill="none" stroke="#dadce0"/>
    <rect x="${{R_x0}}" y="${{padT}}" width="${{R_w}}" height="${{H - padT - padB}}" fill="none" stroke="#dadce0"/>
    <text x="${{L_x0 + L_w / 2}}" y="${{H - 7}}" font-size="11" font-weight="600" fill="#202124" text-anchor="middle">Mutated Patients (%)</text>
    <text x="${{R_x0 + R_w / 2}}" y="${{H - 7}}" font-size="11" font-weight="600" fill="#202124" text-anchor="middle">DICER1 Mutated Patients (%)</text>
  </svg>
  <div class="plot-legend">
    <span class="leg-item"><span class="leg-box" style="background:#00709b;"></span>MSK-IMPACT total mut %</span>
    <span class="leg-item"><span class="leg-box" style="background:#c5221f;"></span>MSK 3D active-pocket / RNase IIIb hotspot %</span>
    <span class="leg-item"><span class="leg-box" style="background:#94a3b8;"></span>TCGA PanCancer mut %</span>
    <span class="meta-note" style="margin-left:auto;">${{tp53Note}}</span>
  </div>`;
}}

/* 6. gnomAD v4 Germline Constraint Scatter + GTEx v10 Specificity (Tau) Lollipop */
function renderGnomadScatterPlot() {{
  const wrap = document.getElementById('gnomad-scatter-plot');
  if (!wrap || !ATLAS.panel || !ATLAS.panel.length) return;
  const W = 1040, H = 328, padT = 34, padB = 42;
  const L_x0 = 66, L_x1 = 562, L_w = L_x1 - L_x0, ph = H - padT - padB;
  const xMax = 1.05, yMin = -0.8, yMax = 7.2;
  const sx = v => L_x0 + (Math.max(0, Math.min(xMax, v)) / xMax) * L_w;
  const sy = v => padT + (1 - (Math.max(yMin, Math.min(yMax, v)) - yMin) / (yMax - yMin)) * ph;

  let left = `<rect x="${{L_x0}}" y="${{padT}}" width="${{(sx(0.35) - L_x0).toFixed(1)}}" height="${{ph}}" fill="rgba(197,34,31,0.05)"/>`;
  [0, 0.2, 0.35, 0.6, 0.8, 1.0].forEach(v => {{
    const x = sx(v);
    left += `<line x1="${{x.toFixed(1)}}" y1="${{padT}}" x2="${{x.toFixed(1)}}" y2="${{padT + ph}}" stroke="${{v===0.35?'#c5221f':'#eef1f5'}}" stroke-width="${{v===0.35?1.2:1}}" ${{v===0.35?'stroke-dasharray="4,3"':''}}/>`;
    left += `<text x="${{x.toFixed(1)}}" y="${{padT + ph + 15}}" font-size="10" font-family="monospace" fill="${{v===0.35?'#c5221f':'#5f6368'}}" text-anchor="middle">${{v.toFixed(2)}}</text>`;
  }});
  [0, 2, 3.09, 5, 7].forEach(v => {{
    const y = sy(v);
    left += `<line x1="${{L_x0}}" y1="${{y.toFixed(1)}}" x2="${{L_x1}}" y2="${{y.toFixed(1)}}" stroke="${{v===3.09?'#00709b':'#eef1f5'}}" stroke-width="${{v===3.09?1.2:1}}" ${{v===3.09?'stroke-dasharray="4,3"':''}}/>`;
    left += `<text x="${{L_x0 - 8}}" y="${{(y + 3.5).toFixed(1)}}" font-size="10" font-family="monospace" fill="${{v===3.09?'#00709b':'#5f6368'}}" text-anchor="end">${{v}}</text>`;
  }});

  const placed = [];
  ATLAS.panel.forEach(p => {{
    if (p.gnomad_LOEUF === '' || p.gnomad_mis_z === '') return;
    const loeuf = Number(p.gnomad_LOEUF), mz = Number(p.gnomad_mis_z), pli = Number(p.gnomad_pLI || 0);
    const x = sx(loeuf), y = sy(mz);
    const r = (4.2 + pli * 3.0).toFixed(1);
    const col = loeuf < 0.35 ? '#c5221f' : (mz >= 3.09 ? '#00709b' : '#64748b');
    left += `<circle cx="${{x.toFixed(1)}}" cy="${{y.toFixed(1)}}" r="${{r}}" fill="${{col}}" fill-opacity="0.86" stroke="#ffffff" stroke-width="1" style="cursor:pointer" onclick="document.getElementById('gtex-gene').value='${{p.geneSymbol}}';renderGtexBars();">
      <title>${{p.geneSymbol}} · LOEUF=${{loeuf.toFixed(3)}} · pLI=${{pli.toFixed(2)}} · Missense Z=${{mz.toFixed(2)}} · Click to load 54-tissue GTEx profile below</title>
    </circle>`;
    let ly = y - 7;
    for (let k = 0; k < placed.length; k++) {{
      if (Math.abs(placed[k][0] - x) < 52 && Math.abs(placed[k][1] - ly) < 12) ly += 13;
    }}
    placed.push([x, ly]);
    left += `<text x="${{(x + 7).toFixed(1)}}" y="${{ly.toFixed(1)}}" font-size="10" font-family="monospace" font-weight="600" fill="#202124">${{p.geneSymbol}}</text>`;
  }});

  const R_x0 = 654, R_x1 = 1006, R_w = R_x1 - R_x0;
  const sxT = t => R_x0 + Math.max(0, Math.min(1, t)) * R_w;
  const sortedTau = [...ATLAS.panel].sort((a, b) => Number(b.gtex_tau_tissue_specificity) - Number(a.gtex_tau_tissue_specificity));
  const rH = ph / sortedTau.length;

  let right = '';
  [0, 0.25, 0.5, 0.75, 1.0].forEach(v => {{
    const x = sxT(v);
    right += `<line x1="${{x.toFixed(1)}}" y1="${{padT}}" x2="${{x.toFixed(1)}}" y2="${{padT + ph}}" stroke="#eef1f5"/>`;
    right += `<text x="${{x.toFixed(1)}}" y="${{padT + ph + 15}}" font-size="10" font-family="monospace" fill="#5f6368" text-anchor="middle">${{v.toFixed(2)}}</text>`;
  }});

  sortedTau.forEach((p, i) => {{
    const tau = Number(p.gtex_tau_tissue_specificity || 0);
    const y = padT + (i + 0.5) * rH;
    const x = sxT(tau);
    const col = tau > 0.8 ? '#c5221f' : '#00709b';
    right += `<line x1="${{R_x0}}" y1="${{y.toFixed(1)}}" x2="${{x.toFixed(1)}}" y2="${{y.toFixed(1)}}" stroke="${{col}}" stroke-width="2.2" style="cursor:pointer" onclick="document.getElementById('gtex-gene').value='${{p.geneSymbol}}';renderGtexBars();"/>`;
    right += `<circle cx="${{x.toFixed(1)}}" cy="${{y.toFixed(1)}}" r="4" fill="${{col}}" style="cursor:pointer" onclick="document.getElementById('gtex-gene').value='${{p.geneSymbol}}';renderGtexBars();">
      <title>${{p.geneSymbol}} · GTEx Specificity τ = ${{tau.toFixed(3)}} · Peak: ${{p.gtex_top_tissue}} (${{p.gtex_top_tissue_tpm}} TPM)</title>
    </circle>`;
    right += `<text x="${{R_x0 - 8}}" y="${{(y + 3.5).toFixed(1)}}" font-size="10" font-family="monospace" font-weight="600" fill="#202124" text-anchor="end">${{p.geneSymbol}}</text>`;
    right += `<text x="${{(x + 6).toFixed(1)}}" y="${{(y + 3.5).toFixed(1)}}" font-size="9.5" font-family="monospace" fill="#5f6368">${{tau.toFixed(2)}}</text>`;
  }});

  wrap.innerHTML = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${{W}} ${{H}}" width="100%" height="${{H}}">
    <text x="${{L_x0}}" y="20" font-size="11.5" font-weight="600" fill="#202124">A. Human Germline Constraint (gnomAD v4 LOEUF vs Missense Z)</text>
    <text x="${{R_x0}}" y="20" font-size="11.5" font-weight="600" fill="#202124">B. Adult Tissue Specificity (&tau; Across 54 GTEx Tissues)</text>
    ${{left}}${{right}}
    <rect x="${{L_x0}}" y="${{padT}}" width="${{L_w}}" height="${{ph}}" fill="none" stroke="#dadce0"/>
    <rect x="${{R_x0}}" y="${{padT}}" width="${{R_w}}" height="${{ph}}" fill="none" stroke="#dadce0"/>
    <text x="${{L_x0 + L_w / 2}}" y="${{H - 7}}" font-size="11" font-weight="600" fill="#202124" text-anchor="middle">gnomAD v4 LOEUF (&lt;0.35 = Severe Germline LoF Intolerance)</text>
    <text x="18" y="${{padT + ph / 2}}" font-size="11" font-weight="600" fill="#202124" text-anchor="middle" transform="rotate(-90 18 ${{padT + ph / 2}})">Missense Z-Score (&ge;3.09 Depleted)</text>
    <text x="${{R_x0 + R_w / 2}}" y="${{H - 7}}" font-size="11" font-weight="600" fill="#202124" text-anchor="middle">Yanai Tissue Specificity Index (&tau;: 0 Ubiquitous &rarr; 1 Restricted)</text>
  </svg>
  <div class="plot-legend">
    <span class="leg-item"><i class="dot dot-crimson"></i>Severe LoF intolerance (LOEUF &lt; 0.35) / Oncofetal restricted (&tau; &gt; 0.97)</span>
    <span class="leg-item"><i class="dot dot-petrol"></i>Missense-constrained / Ubiquitous housekeeping</span>
    <span class="meta-note" style="margin-left:auto;">Click any gene dot to switch the 54-tissue GTEx expression chart below</span>
  </div>`;
}}

/* 7. CPTAC Stoichiometric Buffering Dumbbell + Broad DepMap CRISPR Chronos Lollipop */
function renderCptacDepmapPlot() {{
  const wrap = document.getElementById('cptac-depmap-plot');
  if (!wrap || !ATLAS.cptac || !ATLAS.depmap) return;
  const W = 1040, H = 360, padT = 34, padB = 42, ph = H - padT - padB;
  const cpMap = {{}}; ATLAS.cptac.forEach(c => {{ cpMap[c.geneSymbol] = c; }});
  const dmMap = {{}}; ATLAS.depmap.forEach(d => {{ dmMap[d.geneSymbol] = d; }});
  const genes = ATLAS.panel.map(p => p.geneSymbol);
  const rH = ph / genes.length;

  const L_x0 = 76, L_x1 = 485, L_w = L_x1 - L_x0;
  const sxC = v => L_x0 + ((Math.max(-0.20, Math.min(0.55, v)) + 0.20) / 0.75) * L_w;

  let left = '';
  [-0.2, 0.0, 0.2, 0.4].forEach(v => {{
    const x = sxC(v);
    left += `<line x1="${{x.toFixed(1)}}" y1="${{padT}}" x2="${{x.toFixed(1)}}" y2="${{padT + ph}}" stroke="${{Math.abs(v)<1e-6?'#94a3b8':'#eef1f5'}}" ${{Math.abs(v)<1e-6?'stroke-dasharray="3,2"':''}}/>`;
    left += `<text x="${{x.toFixed(1)}}" y="${{padT + ph + 15}}" font-size="10" font-family="monospace" fill="#5f6368" text-anchor="middle">${{v > 0 ? '+' + v.toFixed(1) : v.toFixed(1)}}</text>`;
  }});

  genes.forEach((g, i) => {{
    const c = cpMap[g] || {{}};
    const y = padT + (i + 0.5) * rH;
    const rM = Number(c.spearman_CNA_to_mRNA || 0);
    const rP = Number(c.spearman_CNA_to_Protein || 0);
    const att = Number(c.post_transcriptional_CNA_attenuation || 0);
    const nPair = Number(c.n_cptac_cna_protein_paired || 0);
    const xM = sxC(rM), xP = sxC(rP);
    const lowN = nPair < 30;
    left += `<text x="${{L_x0 - 8}}" y="${{(y + 3.5).toFixed(1)}}" font-size="10" font-family="monospace" font-weight="600" fill="#202124" text-anchor="end">${{g}}</text>`;
    left += `<line x1="${{xM.toFixed(1)}}" y1="${{y.toFixed(1)}}" x2="${{xP.toFixed(1)}}" y2="${{y.toFixed(1)}}" stroke="${{att >= 0.15 && !lowN ? '#c5221f' : '#94a3b8'}}" stroke-width="2.2" ${{lowN ? 'stroke-dasharray="2,2"' : ''}}/>`;
    left += `<circle cx="${{xM.toFixed(1)}}" cy="${{y.toFixed(1)}}" r="4" fill="${{lowN ? '#ffffff' : '#00709b'}}" stroke="#00709b" stroke-width="1.5"><title>${{g}} (CPTAC n=${{nPair}}) · Spearman ρ(CNA→mRNA) = ${{rM.toFixed(3)}}</title></circle>`;
    left += `<circle cx="${{xP.toFixed(1)}}" cy="${{y.toFixed(1)}}" r="4.2" fill="${{lowN ? '#ffffff' : '#c5221f'}}" stroke="#c5221f" stroke-width="1.5"><title>${{g}} (CPTAC n=${{nPair}}) · Spearman ρ(CNA→Protein) = ${{rP.toFixed(3)}} · Buffering Δρ = ${{att.toFixed(3)}}</title></circle>`;
  }});

  const R_x0 = 602, R_x1 = 998, R_w = R_x1 - R_x0;
  const sxD = v => R_x0 + ((Math.max(-1.15, Math.min(0.50, v)) + 1.15) / 1.65) * R_w;
  const xZeroD = sxD(0);

  let right = `<rect x="${{R_x0}}" y="${{padT}}" width="${{(sxD(-0.5) - R_x0).toFixed(1)}}" height="${{ph}}" fill="rgba(197,34,31,0.045)"/>`;
  [-1.0, -0.5, 0.0, 0.4].forEach(v => {{
    const x = sxD(v);
    const strokeCol = v === -0.5 ? '#c5221f' : (v === 0 ? '#94a3b8' : '#eef1f5');
    right += `<line x1="${{x.toFixed(1)}}" y1="${{padT}}" x2="${{x.toFixed(1)}}" y2="${{padT + ph}}" stroke="${{strokeCol}}" stroke-width="${{v===-0.5||v===0?1.2:1}}" ${{v===-0.5||v===0?'stroke-dasharray="4,3"':''}}/>`;
    right += `<text x="${{x.toFixed(1)}}" y="${{padT + ph + 15}}" font-size="10" font-family="monospace" fill="${{v===-0.5?'#c5221f':'#5f6368'}}" text-anchor="middle">${{v > 0 ? '+' + v.toFixed(1) : v.toFixed(1)}}</text>`;
  }});

  genes.forEach((g, i) => {{
    const d = dmMap[g] || {{}};
    const med = Number(d.median_chronos_gene_effect || 0);
    const iqr = Number(d.iqr_chronos_gene_effect || 0);
    const depPct = (Number(d.prop_dependent_le_m05 || 0) * 100).toFixed(1);
    const y = padT + (i + 0.5) * rH;
    const xm = sxD(med), xLo = sxD(med - iqr / 2), xHi = sxD(med + iqr / 2);
    const isEss = med <= -0.40;
    const col = isEss ? '#c5221f' : (med > 0.1 ? '#137333' : '#00709b');
    right += `<text x="${{R_x0 - 8}}" y="${{(y + 3.5).toFixed(1)}}" font-size="10" font-family="monospace" font-weight="600" fill="#202124" text-anchor="end">${{g}}</text>`;
    right += `<line x1="${{xZeroD.toFixed(1)}}" y1="${{y.toFixed(1)}}" x2="${{xm.toFixed(1)}}" y2="${{y.toFixed(1)}}" stroke="${{col}}" stroke-width="1.6" stroke-opacity="0.45"/>`;
    right += `<line x1="${{xLo.toFixed(1)}}" y1="${{y.toFixed(1)}}" x2="${{xHi.toFixed(1)}}" y2="${{y.toFixed(1)}}" stroke="${{col}}" stroke-width="3.2" stroke-opacity="0.32"/>`;
    right += `<circle cx="${{xm.toFixed(1)}}" cy="${{y.toFixed(1)}}" r="4.3" fill="${{col}}">
      <title>${{g}} (1,208 DepMap CRISPR lines) · Median Chronos = ${{med.toFixed(3)}} (IQR ${{iqr.toFixed(3)}}) · ${{depPct}}% cell lines dependent (≤−0.5)</title>
    </circle>`;
  }});

  wrap.innerHTML = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${{W}} ${{H}}" width="100%" height="${{H}}">
    <text x="${{L_x0}}" y="20" font-size="11.5" font-weight="600" fill="#202124">A. CPTAC CNA&rarr;mRNA vs CNA&rarr;Protein Buffering (N = 1,002)</text>
    <text x="${{R_x0}}" y="20" font-size="11.5" font-weight="600" fill="#202124">B. Broad DepMap CRISPR-Cas9 Chronos Gene Effect (N = 1,208)</text>
    ${{left}}${{right}}
    <rect x="${{L_x0}}" y="${{padT}}" width="${{L_w}}" height="${{ph}}" fill="none" stroke="#dadce0"/>
    <rect x="${{R_x0}}" y="${{padT}}" width="${{R_w}}" height="${{ph}}" fill="none" stroke="#dadce0"/>
    <text x="${{L_x0 + L_w / 2}}" y="${{H - 7}}" font-size="11" font-weight="600" fill="#202124" text-anchor="middle">Spearman Rank Correlation (&rho;)</text>
    <text x="${{R_x0 + R_w / 2}}" y="${{H - 7}}" font-size="11" font-weight="600" fill="#202124" text-anchor="middle">Median Chronos Score (&plusmn; IQR/2 Bar &middot; &le;&minus;0.5 Essential)</text>
  </svg>
  <div class="plot-legend">
    <span class="leg-item"><i class="dot dot-petrol"></i>CNA&rarr;mRNA &rho; / Paralog-buffered Argonautes</span>
    <span class="leg-item"><i class="dot dot-crimson"></i>CNA&rarr;Protein &rho; / Essential singleton enzymes (DROSHA, DGCR8, XPO5, DICER1, PRKRA)</span>
    <span class="leg-item"><i class="dot dot-emerald"></i>TP53 growth-suppressor (+0.24 knockout proliferation boost)</span>
  </div>`;
}}

/* 8. Kaplan-Meier Step Curves + Greenwood 95% CIs + Numbers-at-Risk + Paired Cox Forest Plot */
function selectSurvBenchmark(testId) {{
  const sel = document.getElementById('km-select');
  if (sel && ATLAS.plots && ATLAS.plots.km && ATLAS.plots.km[testId]) {{
    sel.value = testId;
    renderSurvKmAndForestPlot();
  }}
}}

function evalKmStepAt(pts, tVal) {{
  if (!pts || !pts.length) return [1.0, 1.0, 1.0];
  let cur = pts[0];
  for (let i = 0; i < pts.length; i++) {{
    if (pts[i][0] <= tVal) cur = pts[i];
    else break;
  }}
  return [cur[1], cur[2], cur[3]];
}}

function scrubKmFromPointer(ev) {{
  const sl = document.getElementById('km-cursor-t');
  const svg = ev.currentTarget;
  if (!sl || !svg || !svg.getBoundingClientRect) return;
  const rect = svg.getBoundingClientRect();
  if (rect.width <= 0) return;
  const xSvg = ((ev.clientX - rect.left) / rect.width) * 1040;
  if (xSvg < 58 || xSvg > 496) return;
  const maxT = Number(svg.getAttribute('data-km-maxt') || 120);
  const t = Math.max(4, Math.min(maxT, Math.round(((xSvg - 58) / (496 - 58)) * maxT)));
  if (Number(sl.value) !== t) {{
    sl.value = String(t);
    renderSurvKmAndForestPlot();
  }}
}}

function renderSurvKmAndForestPlot() {{
  const wrap = document.getElementById('surv-km-forest-plot');
  if (!wrap || !ATLAS.plots || !ATLAS.plots.km) return;
  const selEl = document.getElementById('km-select');
  const selId = (selEl && selEl.value) || 'S6_LIN28AB_Oncofetal_Reactivation_Stratified_OS';
  const km = ATLAS.plots.km[selId];
  const metaRow = (ATLAS.surv_bench || []).find(s => s.test_id === selId) || {{}};
  if (!km) return;

  const horizonVal = (document.getElementById('km-horizon') || {{}}).value || 'AUTO';
  const showCiEl = document.getElementById('km-show-ci');
  const showCi = showCiEl ? (showCiEl.checked !== false) : true;
  const forestSort = (document.getElementById('surv-forest-sort') || {{}}).value || 'default';

  const W = 1040, H = 416;
  const kmX0 = 58, kmX1 = 496, kmW = kmX1 - kmX0, kmY0 = 36, kmH = 252;
  const nativeMax = km.maxT || 120;
  const maxT = horizonVal === 'AUTO' ? nativeMax : Math.min(nativeMax, Number(horizonVal));
  const curSl = document.getElementById('km-cursor-t');
  let cursorT = parseFloat((curSl && curSl.value) || '60') || 60;
  cursorT = Math.min(maxT, Math.max(4, cursorT));
  const curBadge = document.getElementById('km-cursor-val');
  if (curBadge) curBadge.textContent = Math.round(cursorT) + 'm';

  const sxT = t => kmX0 + (Math.max(0, Math.min(maxT, t)) / maxT) * kmW;
  const syS = s => kmY0 + (1 - Math.max(0, Math.min(1, s))) * kmH;

  const clipPts = pts => {{
    if (!pts || !pts.length) return [];
    const sub = pts.filter(p => p[0] <= maxT);
    const endS = evalKmStepAt(pts, maxT);
    if (!sub.length || sub[sub.length - 1][0] < maxT) sub.push([maxT, endS[0], endS[1], endS[2]]);
    return sub;
  }};
  const ptsA = clipPts(km.A.pts), ptsB = clipPts(km.B.pts);

  const buildStepPath = (pts, idxVal) => {{
    if (!pts || !pts.length) return '';
    let d = `M${{sxT(pts[0][0]).toFixed(1)}},${{syS(pts[0][idxVal]).toFixed(1)}}`;
    for (let i = 1; i < pts.length; i++) {{
      const x = sxT(pts[i][0]).toFixed(1);
      const yCur = syS(pts[i][idxVal]).toFixed(1);
      d += ` H${{x}} V${{yCur}}`;
    }}
    return d;
  }};

  const buildCiPolygon = pts => {{
    if (!pts || pts.length < 2) return '';
    let fwd = `M${{sxT(pts[0][0]).toFixed(1)}},${{syS(pts[0][3]).toFixed(1)}}`;
    for (let i = 1; i < pts.length; i++) {{
      fwd += ` H${{sxT(pts[i][0]).toFixed(1)}} V${{syS(pts[i][3]).toFixed(1)}}`;
    }}
    let rev = `L${{sxT(pts[pts.length - 1][0]).toFixed(1)}},${{syS(pts[pts.length - 1][2]).toFixed(1)}}`;
    for (let i = pts.length - 1; i >= 1; i--) {{
      rev += ` H${{sxT(pts[i - 1][0]).toFixed(1)}} V${{syS(pts[i - 1][2]).toFixed(1)}}`;
    }}
    return fwd + ' ' + rev + ' Z';
  }};

  const fullTicks = nativeMax === 72 ? [0, 24, 48, 72] : [0, 24, 48, 72, 96, 120];
  const timeTicks = maxT === 36 ? [0, 12, 24, 36] : (maxT === 60 ? [0, 12, 24, 36, 48, 60] : fullTicks);
  let kmGrid = '';
  timeTicks.forEach(t => {{
    const x = sxT(t);
    kmGrid += `<line x1="${{x.toFixed(1)}}" y1="${{kmY0}}" x2="${{x.toFixed(1)}}" y2="${{kmY0 + kmH}}" stroke="#eef1f5"/>`;
    kmGrid += `<text x="${{x.toFixed(1)}}" y="${{kmY0 + kmH + 15}}" font-size="10" font-family="monospace" fill="#5f6368" text-anchor="middle">${{t}}m</text>`;
  }});
  [0, 0.25, 0.5, 0.75, 1.0].forEach(s => {{
    const y = syS(s);
    kmGrid += `<line x1="${{kmX0}}" y1="${{y.toFixed(1)}}" x2="${{kmX1}}" y2="${{y.toFixed(1)}}" stroke="${{s===0.5?'#cbd5e1':'#eef1f5'}}" ${{s===0.5?'stroke-dasharray="4,3"':''}}/>`;
    kmGrid += `<text x="${{kmX0 - 8}}" y="${{(y + 3.5).toFixed(1)}}" font-size="10" font-family="monospace" fill="#5f6368" text-anchor="end">${{(s * 100).toFixed(0)}}%</text>`;
  }});

  /* Live vertical time cursor & S(t) markers */
  const [sAt, loA, hiA] = evalKmStepAt(km.A.pts, cursorT);
  const [sBt, loB, hiB] = evalKmStepAt(km.B.pts, cursorT);
  const xCur = sxT(cursorT);
  const deltaS = (sAt - sBt) * 100;
  let cursorSvg = `<line x1="${{xCur.toFixed(1)}}" y1="${{kmY0}}" x2="${{xCur.toFixed(1)}}" y2="${{kmY0 + kmH}}" stroke="#1e293b" stroke-width="1.2" stroke-dasharray="3,3" stroke-opacity="0.65"/>`;
  cursorSvg += `<circle cx="${{xCur.toFixed(1)}}" cy="${{syS(sAt).toFixed(1)}}" r="4.5" fill="#c5221f" stroke="#ffffff" stroke-width="1.4">
    <title>Altered at t=${{Math.round(cursorT)}}m · S(t) = ${{(sAt*100).toFixed(1)}}% [95% CI ${{(loA*100).toFixed(1)}}–${{(hiA*100).toFixed(1)}}%]</title>
  </circle>`;
  cursorSvg += `<circle cx="${{xCur.toFixed(1)}}" cy="${{syS(sBt).toFixed(1)}}" r="4.5" fill="#00709b" stroke="#ffffff" stroke-width="1.4">
    <title>Control at t=${{Math.round(cursorT)}}m · S(t) = ${{(sBt*100).toFixed(1)}}% [95% CI ${{(loB*100).toFixed(1)}}–${{(hiB*100).toFixed(1)}}%]</title>
  </circle>`;

  let riskSvg = `<text x="${{kmX0}}" y="${{kmY0 + kmH + 46}}" font-size="10" font-weight="600" fill="#5f6368">Number at risk</text>`;
  riskSvg += `<text x="${{kmX0 - 6}}" y="${{kmY0 + kmH + 63}}" font-size="10" font-family="monospace" font-weight="600" fill="#c5221f" text-anchor="end">Altered</text>`;
  riskSvg += `<text x="${{kmX0 - 6}}" y="${{kmY0 + kmH + 80}}" font-size="10" font-family="monospace" font-weight="600" fill="#00709b" text-anchor="end">Control</text>`;
  fullTicks.filter(t => t <= maxT).forEach((t, ti) => {{
    const x = sxT(t);
    riskSvg += `<text x="${{x.toFixed(1)}}" y="${{kmY0 + kmH + 63}}" font-size="10" font-family="monospace" fill="#c5221f" text-anchor="middle">${{km.A.risk[ti] ?? ''}}</text>`;
    riskSvg += `<text x="${{x.toFixed(1)}}" y="${{kmY0 + kmH + 80}}" font-size="10" font-family="monospace" fill="#00709b" text-anchor="middle">${{km.B.risk[ti] ?? ''}}</text>`;
  }});

  const medA = km.A.med !== null ? `${{km.A.med}}m` : 'NR';
  const medB = km.B.med !== null ? `${{km.B.med}}m` : 'NR';
  const hrStr = metaRow.hazard_ratio_stratified ? Number(metaRow.hazard_ratio_stratified).toFixed(2) : '—';
  const coxStr = metaRow.multivar_cox_hr ? Number(metaRow.multivar_cox_hr).toFixed(2) : '—';

  /* Right panel: Paired Forest Plot across all 12 survival benchmarks */
  const fx0 = 665, fx1 = 955, fw = fx1 - fx0, fy0 = 36, fH = 342;
  const allS = [...(ATLAS.surv_bench || [])];
  if (forestSort === 'hr') allS.sort((a, b) => Number(b.multivar_cox_hr || b.hazard_ratio_stratified) - Number(a.multivar_cox_hr || a.hazard_ratio_stratified));
  else if (forestSort === 'p') allS.sort((a, b) => parseFloat(a.p_value_two_sided) - parseFloat(b.p_value_two_sided));
  const fRowH = fH / Math.max(1, allS.length);
  const logMin = Math.log(0.75), logMax = Math.log(2.05);
  const sxHR = hr => fx0 + ((Math.log(Math.max(0.75, Math.min(2.05, hr))) - logMin) / (logMax - logMin)) * fw;

  let forest = '';
  [0.8, 1.0, 1.25, 1.5, 2.0].forEach(v => {{
    const x = sxHR(v);
    forest += `<line x1="${{x.toFixed(1)}}" y1="${{fy0}}" x2="${{x.toFixed(1)}}" y2="${{fy0 + fH}}" stroke="${{v===1.0?'#202124':'#eef1f5'}}" stroke-width="${{v===1.0?1.2:1}}" ${{v===1.0?'stroke-dasharray="4,3"':''}}/>`;
    forest += `<text x="${{x.toFixed(1)}}" y="${{fy0 + fH + 15}}" font-size="10" font-family="monospace" fill="#5f6368" text-anchor="middle">${{v.toFixed(2).replace(/\\.00$/, '.0')}}</text>`;
  }});

  const shortSurv = {{
    S1_Core10_StrictAlter_Stratified_OS: 'S1 · Core-10 Strict (OS)',
    S2_Core10_StrictAlter_Stratified_PFI: 'S2 · Core-10 Strict (PFI)',
    S3_Core10_StrictAlter_Stratified_DSS: 'S3 · Core-10 Strict (DSS)',
    S4_AGO2_FocalAmp_p2_Stratified_OS: 'S4 · AGO2 +2 Focal (OS)',
    S5_AGO2_FocalAmp_p2_Stratified_PFI: 'S5 · AGO2 +2 Focal (PFI)',
    S6_LIN28AB_Oncofetal_Reactivation_Stratified_OS: 'S6 · LIN28A/B Z≥2 (OS)',
    S7_1p34_AGO1_3_4_CoDeletion_Stratified_OS: 'S7 · 1p34.3 Co-Del (OS)',
    S8_SMAD4_HighConf_Inactivation_Stratified_OS: 'S8 · SMAD4 Inact (OS)',
    S9_TP53_PositiveControl_Stratified_OS: 'S9 · TP53 Control (OS)',
    S_MSK_IMPACT_DICER1_Pathogenic_Stratified_OS: 'MSK · DICER1 Path (OS)',
    S_MSK_IMPACT_SMAD4_Pathogenic_Stratified_OS: 'MSK · SMAD4 Path (OS)',
    S_MSK_IMPACT_TP53_Pathogenic_Stratified_OS: 'MSK · TP53 Control (OS)'
  }};

  allS.forEach((s, idx) => {{
    const y = fy0 + (idx + 0.5) * fRowH;
    const isSel = s.test_id === selId;
    const hr = Number(s.hazard_ratio_stratified), lo = Number(s.hr_ci95_low), hi = Number(s.hr_ci95_high);
    const mHr = s.multivar_cox_hr ? Number(s.multivar_cox_hr) : null;
    const mLo = s.multivar_ci95_low ? Number(s.multivar_ci95_low) : null;
    const mHi = s.multivar_ci95_high ? Number(s.multivar_ci95_high) : null;
    if (isSel) {{
      forest += `<rect x="${{fx0 - 152}}" y="${{(fy0 + idx * fRowH + 1).toFixed(1)}}" width="${{fw + 228}}" height="${{(fRowH - 2).toFixed(1)}}" rx="4" fill="rgba(0,112,155,0.085)"/>`;
    }}
    forest += `<g style="cursor:pointer" onclick="selectSurvBenchmark('${{s.test_id}}')">
      <title>Click to plot Kaplan-Meier curve for ${{s.test_id}} · Stratified HR=${{hr.toFixed(2)}} (p=${{s.p_value_two_sided}})${{mHr ? ' · Multivar Cox HR=' + mHr.toFixed(2) + ' (p=' + s.multivar_p_value + ')' : ''}}</title>
      <text x="${{fx0 - 8}}" y="${{(y + 3.5).toFixed(1)}}" font-size="10" font-family="monospace" font-weight="${{isSel ? '700' : '500'}}" fill="${{isSel ? '#00709b' : '#202124'}}" text-anchor="end">${{shortSurv[s.test_id] || s.test_id.slice(0, 20)}}</text>
      <line x1="${{sxHR(lo).toFixed(1)}}" y1="${{(y - 3.2).toFixed(1)}}" x2="${{sxHR(hi).toFixed(1)}}" y2="${{(y - 3.2).toFixed(1)}}" stroke="#00709b" stroke-width="1.8"/>
      <circle cx="${{sxHR(hr).toFixed(1)}}" cy="${{(y - 3.2).toFixed(1)}}" r="3.4" fill="#00709b"/>
      ${{mHr !== null ? `<line x1="${{sxHR(mLo).toFixed(1)}}" y1="${{(y + 3.5).toFixed(1)}}" x2="${{sxHR(mHi).toFixed(1)}}" y2="${{(y + 3.5).toFixed(1)}}" stroke="#c5221f" stroke-width="1.8"/>
      <rect x="${{(sxHR(mHr) - 3).toFixed(1)}}" y="${{(y + 0.5).toFixed(1)}}" width="6" height="6" rx="1" fill="#c5221f"/>` : ''}}
      <text x="${{fx1 + 7}}" y="${{(y + 3.5).toFixed(1)}}" font-size="9.5" font-family="monospace" fill="${{mHr && parseFloat(s.multivar_p_value) < 0.05 ? '#c5221f' : '#5f6368'}}">${{(mHr ?? hr).toFixed(2)}}</text>
    </g>`;
  }});

  wrap.innerHTML = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${{W}} ${{H}}" width="100%" height="${{H}}" data-km-maxt="${{maxT}}" onmousemove="scrubKmFromPointer(event)">
    <text x="${{kmX0}}" y="21" font-size="11.5" font-weight="600" fill="#202124">A. Kaplan&ndash;Meier (${{escSvg(metaRow.endpoint || 'OS')}}): ${{escSvg(km.lblA)}} vs ${{escSvg(km.lblB)}}</text>
    <text x="${{fx0}}" y="21" font-size="11.5" font-weight="600" fill="#202124">B. Stratified vs Multivariable Cox Forest (Click Row)</text>
    ${{kmGrid}}
    ${{showCi ? `<path d="${{buildCiPolygon(ptsB)}}" fill="rgba(0,112,155,0.11)"/><path d="${{buildCiPolygon(ptsA)}}" fill="rgba(197,34,31,0.13)"/>` : ''}}
    <path d="${{buildStepPath(ptsB, 1)}}" fill="none" stroke="#00709b" stroke-width="2.3">
      <title>${{escSvg(km.lblB)}} (n=${{km.B.n}}, events=${{km.B.ev}}, median=${{medB}})</title>
    </path>
    <path d="${{buildStepPath(ptsA, 1)}}" fill="none" stroke="#c5221f" stroke-width="2.5">
      <title>${{escSvg(km.lblA)}} (n=${{km.A.n}}, events=${{km.A.ev}}, median=${{medA}})</title>
    </path>
    ${{cursorSvg}}
    <rect x="${{kmX0}}" y="${{kmY0}}" width="${{kmW}}" height="${{kmH}}" fill="none" stroke="#dadce0"/>
    <rect x="${{kmX1 - 224}}" y="${{kmY0 + 6}}" width="218" height="70" rx="6" fill="rgba(255,255,255,0.93)" stroke="#e2e8f0"/>
    <text x="${{kmX1 - 215}}" y="${{kmY0 + 20}}" font-size="9.8" font-family="monospace" font-weight="600" fill="#c5221f">Altered: med ${{medA}} &middot; S(${{Math.round(cursorT)}}m)=${{(sAt*100).toFixed(1)}}%</text>
    <text x="${{kmX1 - 215}}" y="${{kmY0 + 34}}" font-size="9.8" font-family="monospace" font-weight="600" fill="#00709b">Control: med ${{medB}} &middot; S(${{Math.round(cursorT)}}m)=${{(sBt*100).toFixed(1)}}%</text>
    <text x="${{kmX1 - 215}}" y="${{kmY0 + 48}}" font-size="9.8" font-family="monospace" fill="#1e293b">&Delta;Survival(${{Math.round(cursorT)}}m) = ${{(deltaS>=0?'+':'')+deltaS.toFixed(1)}}%</text>
    <text x="${{kmX1 - 215}}" y="${{kmY0 + 63}}" font-size="9.6" font-family="monospace" fill="#202124">Strat HR ${{hrStr}} &middot; Cox HR ${{coxStr}} (p=${{metaRow.multivar_p_value || metaRow.p_value_two_sided || '—'}})</text>
    <text x="${{kmX0 + kmW / 2}}" y="${{kmY0 + kmH + 31}}" font-size="11" font-weight="600" fill="#202124" text-anchor="middle">Follow-Up Time (Months &middot; Move Cursor Over Plot to Scrub S(t))</text>
    <text x="16" y="${{kmY0 + kmH / 2}}" font-size="11" font-weight="600" fill="#202124" text-anchor="middle" transform="rotate(-90 16 ${{kmY0 + kmH / 2}})">Survival Probability S(t)</text>
    ${{riskSvg}}
    ${{forest}}
    <rect x="${{fx0}}" y="${{fy0}}" width="${{fw}}" height="${{fH}}" fill="none" stroke="#dadce0"/>
    <text x="${{fx0 + fw / 2}}" y="${{H - 7}}" font-size="11" font-weight="600" fill="#202124" text-anchor="middle">Hazard Ratio (Log Scale &middot; 95% CI)</text>
  </svg>
  <div class="plot-legend">
    <span class="leg-item"><span class="leg-line" style="background:#c5221f;"></span>Altered KM curve (&plusmn; Greenwood 95% CI)</span>
    <span class="leg-item"><span class="leg-line" style="background:#00709b;"></span>Control KM curve (&plusmn; Greenwood 95% CI)</span>
    <span class="leg-item"><i class="dot dot-petrol"></i>Stratified Log-Rank HR</span>
    <span class="leg-item"><span class="leg-box" style="background:#c5221f;"></span>Multivariable Breslow Cox HR (Age + Sex + Stage + TMB)</span>
  </div>`;
}}

/* 9. 8q24.3 AGO2 GISTIC2 Copy-Number States vs HRD Score Box/Jitter (Live Cutoff) */
function renderHrdBoxPlot() {{
  const wrap = document.getElementById('hrd-gistic-plot');
  if (!wrap || !ATLAS.plots || !ATLAS.plots.hrd_boxes) return;
  const boxes = ATLAS.plots.hrd_boxes;
  const hrdCut = parseFloat((document.getElementById('hrd-cut-slider') || {{}}).value || '42');
  const showJitEl = document.getElementById('hrd-show-jitter');
  const showJit = showJitEl ? (showJitEl.checked !== false) : true;
  const hrdBadge = document.getElementById('hrd-cut-val');
  if (hrdBadge) hrdBadge.textContent = '≥' + Math.round(hrdCut);

  const W = 1040, H = 310, padT = 34, padB = 44;
  const L_x0 = 62, L_x1 = 590, L_w = L_x1 - L_x0, ph = H - padT - padB;
  const yMax = 96;
  const sy = v => padT + (1 - Math.max(0, Math.min(yMax, v)) / yMax) * ph;

  let left = '';
  [0, 20, 40, 60, 80].forEach(v => {{
    const y = sy(v);
    left += `<line x1="${{L_x0}}" y1="${{y.toFixed(1)}}" x2="${{L_x1}}" y2="${{y.toFixed(1)}}" stroke="#eef1f5" stroke-width="1"/>`;
    left += `<text x="${{L_x0 - 8}}" y="${{(y + 3.5).toFixed(1)}}" font-size="10" font-family="monospace" fill="#5f6368" text-anchor="end">${{v}}</text>`;
  }});
  const yCut = sy(hrdCut);
  left += `<line x1="${{L_x0}}" y1="${{yCut.toFixed(1)}}" x2="${{L_x1}}" y2="${{yCut.toFixed(1)}}" stroke="#c5221f" stroke-width="1.5" stroke-dasharray="5,3"/>`;
  left += `<text x="${{L_x1 - 6}}" y="${{(yCut - 5).toFixed(1)}}" font-size="9.5" font-weight="700" fill="#c5221f" text-anchor="end">HRD Cutoff (&ge;${{Math.round(hrdCut)}})</text>`;

  const colW = L_w / boxes.length;
  boxes.forEach((b, i) => {{
    const cx = L_x0 + (i + 0.5) * colW;
    const bw = 42;
    const col = b.state === 2 ? '#c5221f' : (b.state === 1 ? '#d97706' : (b.state === 0 ? '#00709b' : '#6366f1'));
    const y10 = sy(b.q10), y25 = sy(b.q25), yMed = sy(b.med), y75 = sy(b.q75), y90 = sy(b.q90);
    const ptsArr = b.pts || [];
    const posPct = ptsArr.length ? Math.round((ptsArr.filter(p => p >= hrdCut).length / ptsArr.length) * 100) : 0;
    if (showJit) {{
      ptsArr.forEach((pt, pi) => {{
        const jx = cx + ((pi * 37) % 29 - 14);
        left += `<circle cx="${{jx.toFixed(1)}}" cy="${{sy(pt).toFixed(1)}}" r="2.3" fill="${{pt >= hrdCut ? '#c5221f' : col}}" fill-opacity="${{pt >= hrdCut ? '0.52' : '0.28'}}">
          <title>AGO2 ${{b.label}} tumour · HRD Scar = ${{pt}} (${{pt >= hrdCut ? 'HRD-Positive' : 'Below cutoff'}})</title>
        </circle>`;
      }});
    }}
    left += `<line x1="${{cx.toFixed(1)}}" y1="${{y90.toFixed(1)}}" x2="${{cx.toFixed(1)}}" y2="${{y75.toFixed(1)}}" stroke="${{col}}" stroke-width="1.5"/>`;
    left += `<line x1="${{cx.toFixed(1)}}" y1="${{y25.toFixed(1)}}" x2="${{cx.toFixed(1)}}" y2="${{y10.toFixed(1)}}" stroke="${{col}}" stroke-width="1.5"/>`;
    left += `<line x1="${{(cx - 10).toFixed(1)}}" y1="${{y90.toFixed(1)}}" x2="${{(cx + 10).toFixed(1)}}" y2="${{y90.toFixed(1)}}" stroke="${{col}}" stroke-width="1.5"/>`;
    left += `<line x1="${{(cx - 10).toFixed(1)}}" y1="${{y10.toFixed(1)}}" x2="${{(cx + 10).toFixed(1)}}" y2="${{y10.toFixed(1)}}" stroke="${{col}}" stroke-width="1.5"/>`;
    left += `<rect x="${{(cx - bw / 2).toFixed(1)}}" y="${{y75.toFixed(1)}}" width="${{bw}}" height="${{Math.max(2, y25 - y75).toFixed(1)}}" rx="3" fill="${{col}}" fill-opacity="0.18" stroke="${{col}}" stroke-width="1.8">
      <title>AGO2 ${{b.label}} (n=${{b.n.toLocaleString()}}) · Median HRD = ${{b.med}} [IQR ${{b.q25}}–${{b.q75}}] · ~${{posPct}}% ≥ ${{Math.round(hrdCut)}}</title>
    </rect>`;
    left += `<line x1="${{(cx - bw / 2).toFixed(1)}}" y1="${{yMed.toFixed(1)}}" x2="${{(cx + bw / 2).toFixed(1)}}" y2="${{yMed.toFixed(1)}}" stroke="${{col}}" stroke-width="2.8"/>`;
    left += `<text x="${{cx.toFixed(1)}}" y="${{(Math.min(y75, y90) - 5).toFixed(1)}}" font-size="9.2" font-family="monospace" font-weight="700" fill="${{col}}" text-anchor="middle">${{b.med}} (${{posPct}}%)</text>`;
    left += `<text x="${{cx.toFixed(1)}}" y="${{padT + ph + 15}}" font-size="10" font-weight="600" fill="#202124" text-anchor="middle">${{b.label}}</text>`;
    left += `<text x="${{cx.toFixed(1)}}" y="${{padT + ph + 28}}" font-size="9.5" font-family="monospace" fill="#5f6368" text-anchor="middle">n=${{b.n.toLocaleString()}}</text>`;
  }});

  /* Right panel: Pan-Immune & HRD Benchmark Effect Summary Cards */
  const immRows = (ATLAS.imm_bench || []).slice(0, 6);
  const R_x0 = 635, R_w = 380;
  const cardH = ph / Math.max(1, immRows.length);
  let right = '';
  immRows.forEach((im, idx) => {{
    const y = padT + idx * cardH;
    const sh = Number(im.median_shift_A_minus_B);
    const pNum = parseFloat(im.p_value_two_sided);
    const col = pNum < 0.001 ? (sh > 0 ? '#c5221f' : '#00709b') : '#64748b';
    right += `<rect x="${{R_x0}}" y="${{(y + 2).toFixed(1)}}" width="${{R_w}}" height="${{(cardH - 5).toFixed(1)}}" rx="6" fill="#f8fafc" stroke="#e2e8f0"/>`;
    right += `<text x="${{R_x0 + 10}}" y="${{(y + 16).toFixed(1)}}" font-size="10.5" font-weight="600" fill="#202124">${{escSvg(im.benchmark_id.split('_').slice(0, 3).join(' '))}} &middot; <tspan font-family="monospace" fill="#5f6368">${{escSvg(im.immune_or_instability_metric)}}</tspan></text>`;
    right += `<text x="${{R_x0 + 10}}" y="${{(y + 30).toFixed(1)}}" font-size="10" font-family="monospace" fill="#5f6368">Med ${{Number(im.median_group_B).toFixed(2)}} &rarr; <tspan font-weight="700" fill="${{col}}">${{Number(im.median_group_A).toFixed(2)}} (${{sh>=0?'+':''}}${{sh.toFixed(2)}})</tspan> &middot; p = ${{im.p_value_two_sided}}</text>`;
  }});

  wrap.innerHTML = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${{W}} ${{H}}" width="100%" height="${{H}}">
    <text x="${{L_x0}}" y="20" font-size="11.5" font-weight="600" fill="#202124">A. HRD Score (LOH + LST + TAI) by 8q24.3 AGO2 GISTIC2 State (n = 9,899; p = 1.4e-183)</text>
    <text x="${{R_x0}}" y="20" font-size="11.5" font-weight="600" fill="#202124">B. Pan-Immune &amp; Genomic Scar Shifts</text>
    ${{left}}${{right}}
    <rect x="${{L_x0}}" y="${{padT}}" width="${{L_w}}" height="${{ph}}" fill="none" stroke="#dadce0"/>
    <text x="16" y="${{padT + ph / 2}}" font-size="11" font-weight="600" fill="#202124" text-anchor="middle" transform="rotate(-90 16 ${{padT + ph / 2}})">HRD Genomic Scar Score</text>
  </svg>
  <div class="plot-legend">
    <span class="leg-item"><i class="dot dot-petrol"></i>AGO2 Diploid (Median HRD = 7)</span>
    <span class="leg-item"><i class="dot dot-amber"></i>+1 Arm Gain (Median = 23)</span>
    <span class="leg-item"><i class="dot dot-crimson"></i>+2 Focal 8q24.3 Amp (Median = 33; IQR 19&ndash;52)</span>
    <span class="meta-note" style="margin-left:auto;">Boxes = IQR (Q25&ndash;Q75) with median bar &middot; Whiskers = P10&ndash;P90</span>
  </div>`;
}}

/* 10. Pediatric Oncology Overview: 6-Cohort Burden Bars + Childhood 3D Fold-Preserving Scatter */
function renderPediatricPlots() {{
  const wrap = document.getElementById('ped-overview-plot');
  if (!wrap || !ATLAS.ped_cohorts || !ATLAS.ped_cohorts.length) return;
  const W = 1040, H = 326, padT = 34, padB = 42, ph = H - padT - padB;

  const L_x0 = 186, L_x1 = 505, L_w = L_x1 - L_x0;
  const cohorts = ATLAS.ped_cohorts;
  const maxPct = 28;
  const sxL = p => L_x0 + (Math.max(0, Math.min(maxPct, p)) / maxPct) * L_w;
  const cH = ph / cohorts.length;

  let left = '';
  [0, 5, 10, 15, 20, 25].forEach(v => {{
    const x = sxL(v);
    left += `<line x1="${{x.toFixed(1)}}" y1="${{padT}}" x2="${{x.toFixed(1)}}" y2="${{padT + ph}}" stroke="#eef1f5"/>`;
    left += `<text x="${{x.toFixed(1)}}" y="${{padT + ph + 15}}" font-size="10" font-family="monospace" fill="#5f6368" text-anchor="middle">${{v}}%</text>`;
  }});

  cohorts.forEach((c, i) => {{
    const yTop = padT + i * cH;
    const mutP = Number(c.core10_mut_pct || 0);
    const linP = c.lin28b_6q_gain_pct !== '' ? Number(c.lin28b_6q_gain_pct) : null;
    const shortLbl = c.cohortName.replace(/^NCI TARGET /, 'TARGET ').replace(/ \\(.*\\)$/, '').slice(0, 25);
    left += `<text x="${{L_x0 - 8}}" y="${{(yTop + cH * 0.56).toFixed(1)}}" font-size="10" font-weight="600" fill="#202124" text-anchor="end">${{escSvg(shortLbl)}}</text>`;
    left += `<rect x="${{L_x0}}" y="${{(yTop + 5).toFixed(1)}}" width="${{Math.max(2, sxL(mutP) - L_x0).toFixed(1)}}" height="${{(cH * 0.34).toFixed(1)}}" rx="2" fill="#00709b">
      <title>${{escSvg(c.cohortName)}} (N=${{c.n_sequenced}}) · Core-10 Somatic Mut: ${{mutP.toFixed(2)}}% (${{c.core10_mut_n}}; DROSHA/DGCR8=${{c.microprocessor_DROSHA_DGCR8_mut_n}}, DICER1=${{c.dicer1_mut_n}})</title>
    </rect>`;
    left += `<text x="${{(sxL(mutP) + 5).toFixed(1)}}" y="${{(yTop + 5 + cH * 0.27).toFixed(1)}}" font-size="9.5" font-family="monospace" fill="#00709b">${{mutP.toFixed(1)}}% mut</text>`;
    if (linP !== null) {{
      left += `<rect x="${{L_x0}}" y="${{(yTop + 7 + cH * 0.36).toFixed(1)}}" width="${{Math.max(2, sxL(linP) - L_x0).toFixed(1)}}" height="${{(cH * 0.32).toFixed(1)}}" rx="2" fill="#c5221f">
        <title>${{escSvg(c.cohortName)}} (CNA N=${{c.n_cna_profiled}}) · 6q16.3 LIN28B Gain: ${{linP.toFixed(1)}}% (${{c.lin28b_6q_gain_n}})</title>
      </rect>`;
      left += `<text x="${{(sxL(linP) + 5).toFixed(1)}}" y="${{(yTop + 7 + cH * 0.62).toFixed(1)}}" font-size="9.5" font-family="monospace" fill="#c5221f">${{linP.toFixed(1)}}% 6q gain</text>`;
    }}
  }});

  /* Right panel: Pediatric 3D Variant Biophysics Scatter */
  const R_x0 = 592, R_x1 = 1008, R_w = R_x1 - R_x0;
  const xMin = -15, xMax = 1, yMin = -11.5, yMax = 3.5;
  const sxV = v => R_x0 + ((Math.max(xMin, Math.min(xMax, v)) - xMin) / (xMax - xMin)) * R_w;
  const syV = v => padT + (1 - (Math.max(yMin, Math.min(yMax, v)) - yMin) / (yMax - yMin)) * ph;
  const yFold = syV(-1.5), xEvo = sxV(-5.0);

  let right = `<rect x="${{R_x0}}" y="${{padT}}" width="${{(xEvo - R_x0).toFixed(1)}}" height="${{(yFold - padT).toFixed(1)}}" fill="rgba(197,34,31,0.05)"/>`;
  [-14, -10, -6, -2].forEach(v => {{
    const x = sxV(v);
    right += `<line x1="${{x.toFixed(1)}}" y1="${{padT}}" x2="${{x.toFixed(1)}}" y2="${{padT + ph}}" stroke="#eef1f5"/>`;
    right += `<text x="${{x.toFixed(1)}}" y="${{padT + ph + 15}}" font-size="10" font-family="monospace" fill="#5f6368" text-anchor="middle">${{v}}</text>`;
  }});
  [-10, -6, -1.5, 2].forEach(v => {{
    const y = syV(v);
    right += `<line x1="${{R_x0}}" y1="${{y.toFixed(1)}}" x2="${{R_x1}}" y2="${{y.toFixed(1)}}" stroke="${{v===-1.5?'#c5221f':'#eef1f5'}}" stroke-width="${{v===-1.5?1.2:1}}" ${{v===-1.5?'stroke-dasharray="4,3"':''}}/>`;
    right += `<text x="${{R_x0 - 6}}" y="${{(y + 3.5).toFixed(1)}}" font-size="10" font-family="monospace" fill="${{v===-1.5?'#c5221f':'#5f6368'}}" text-anchor="end">${{v}}</text>`;
  }});
  right += `<text x="${{R_x0 + 8}}" y="${{padT + 14}}" font-size="10" font-weight="600" fill="#c5221f">Fold-Preserving Active Pocket (&Delta;logP &gt; &minus;1.5)</text>`;

  const pVars = (ATLAS.ped_vars || []).filter(v => v.esm2_3b_llr !== '' && v.esm_if1_3d_dlogp !== '');
  const placed = [];
  pVars.forEach(v => {{
    const e2 = Number(v.esm2_3b_llr), if1 = Number(v.esm_if1_3d_dlogp), cnt = Number(v.pediatricCount_N3511 || 1);
    const x = sxV(e2), y = syV(if1);
    const r = (3.6 + Math.min(5, Math.sqrt(cnt) * 1.8)).toFixed(1);
    const col = v.mechanismClass === 'Fold_Preserving_Catalytic_or_Interface' ? '#c5221f'
      : (v.mechanismClass === 'Thermodynamic_Fold_Destabilizing' ? '#d97706' : '#00709b');
    const jump = /^[A-Z]\\d+[A-Z]$/.test(v.proteinChange) ? v.proteinChange : '';
    right += `<circle cx="${{x.toFixed(1)}}" cy="${{y.toFixed(1)}}" r="${{r}}" fill="${{col}}" fill-opacity="0.88" stroke="#ffffff" stroke-width="0.9" ${{jump ? `style="cursor:pointer" onclick="openVariantIn3D('${{v.geneSymbol}}','${{jump}}')"` : ''}}>
      <title>${{v.geneSymbol}} ${{v.proteinChange}} (Pediatric n=${{cnt}}) · ESM-2=${{e2.toFixed(2)}} · ESM-IF1 ΔlogP=${{if1.toFixed(2)}} · ${{escSvg(v.topHistologies)}} · Click for 3D</title>
    </circle>`;
    if (cnt >= 2 || v.proteinChange === 'D1151G' || v.proteinChange === 'D1151A') {{
      let ly = y - 7;
      for (let k = 0; k < placed.length; k++) {{
        if (Math.abs(placed[k][0] - x) < 72 && Math.abs(placed[k][1] - ly) < 12) ly += 13;
      }}
      placed.push([x, ly]);
      const anc = x > R_x1 - 95 ? 'end' : 'start';
      right += `<text x="${{(anc === 'end' ? x - 7 : x + 7).toFixed(1)}}" y="${{ly.toFixed(1)}}" font-size="9.5" font-family="monospace" font-weight="600" fill="#202124" text-anchor="${{anc}}">${{v.geneSymbol}} ${{v.proteinChange}}</text>`;
    }}
  }});

  wrap.innerHTML = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${{W}} ${{H}}" width="100%" height="${{H}}">
    <text x="${{L_x0}}" y="20" font-size="11.5" font-weight="600" fill="#202124">A. Pediatric Cohort Biogenesis Mut % &amp; 6q16 LIN28B Gain %</text>
    <text x="${{R_x0}}" y="20" font-size="11.5" font-weight="600" fill="#202124">B. Childhood Microprocessor &amp; DICER1 3D Fold Landscape</text>
    ${{left}}${{right}}
    <rect x="${{L_x0}}" y="${{padT}}" width="${{L_w}}" height="${{ph}}" fill="none" stroke="#dadce0"/>
    <rect x="${{R_x0}}" y="${{padT}}" width="${{R_w}}" height="${{ph}}" fill="none" stroke="#dadce0"/>
    <text x="${{L_x0 + L_w / 2}}" y="${{H - 7}}" font-size="11" font-weight="600" fill="#202124" text-anchor="middle">Childhood Tumour Prevalence (%)</text>
    <text x="${{R_x0 + R_w / 2}}" y="${{H - 7}}" font-size="11" font-weight="600" fill="#202124" text-anchor="middle">ESM-2 Sequence &Delta;&ell; (vs ESM-IF1 3D Fold &Delta;logP on Y)</text>
  </svg>
  <div class="plot-legend">
    <span class="leg-item"><span class="leg-box" style="background:#00709b;"></span>Core-10 somatic coding mut %</span>
    <span class="leg-item"><span class="leg-box" style="background:#c5221f;"></span>6q16.3 LIN28B copy gain % / Fold-preserving active-site hotspot</span>
    <span class="meta-note" style="margin-left:auto;">Click any childhood missense dot on the right to inspect its 3D atomic pocket</span>
  </div>`;
}}

/* 11. Pharmacogenomic Cell-Line Log10(IC50) Box + Strip Plot Across 18 Benchmarks */
function selectPgxCompound(benchId) {{
  const sel = document.getElementById('pgx-compound-sel');
  if (sel && ATLAS.plots && ATLAS.plots.pgx_dist && ATLAS.plots.pgx_dist[benchId]) {{
    sel.value = benchId;
    renderPgxBoxPlot(benchId);
  }}
}}

function renderPgxBoxPlot(benchId) {{
  const wrap = document.getElementById('pgx-box-plot');
  if (!wrap || !ATLAS.plots || !ATLAS.plots.pgx_dist) return;
  const bid = benchId || (document.getElementById('pgx-compound-sel') || {{}}).value || 'PGX_LIN28_SB505124';
  const dist = ATLAS.plots.pgx_dist[bid];
  const row = (ATLAS.pgx_bench || []).find(r => r.benchmark_id === bid) || {{}};
  if (!dist) return;

  const W = 1040, H = 205, padL = 175, padR = 320, padT = 34, padB = 40;
  const pw = W - padL - padR, ph = H - padT - padB;
  const allVals = [...(dist.A.pts || []), ...(dist.B.pts || []), dist.A.q10, dist.A.q90, dist.B.q10, dist.B.q90].filter(v => v > 0);
  const minLog = Math.floor(Math.min(...allVals.map(v => Math.log10(v))) * 2) / 2 - 0.25;
  const maxLog = Math.ceil(Math.max(...allVals.map(v => Math.log10(v))) * 2) / 2 + 0.25;
  const sx = ic => padL + ((Math.log10(Math.max(1e-4, ic)) - minLog) / Math.max(0.5, maxLog - minLog)) * pw;

  let grid = '';
  for (let p = Math.ceil(minLog); p <= Math.floor(maxLog); p++) {{
    const val = Math.pow(10, p);
    const x = sx(val);
    const lbl = p < 0 ? val.toFixed(-p) : String(Math.round(val));
    grid += `<line x1="${{x.toFixed(1)}}" y1="${{padT}}" x2="${{x.toFixed(1)}}" y2="${{padT + ph}}" stroke="#eef1f5"/>`;
    grid += `<text x="${{x.toFixed(1)}}" y="${{padT + ph + 15}}" font-size="10" font-family="monospace" fill="#5f6368" text-anchor="middle">${{lbl}} &mu;M</text>`;
  }}

  const isSens = Number(row.fold_ic50_ratio || 1) < 1.0;
  const showDotsEl = document.getElementById('pgx-show-dots');
  const showDots = showDotsEl ? (showDotsEl.checked !== false) : true;
  const colA = isSens ? '#137333' : '#c5221f';
  const drawHorizBox = (grp, y, col, label) => {{
    let g = `<text x="${{padL - 10}}" y="${{(y + 4).toFixed(1)}}" font-size="10.5" font-weight="600" fill="#202124" text-anchor="end">${{escSvg(label)}} (n=${{grp.n}})</text>`;
    if (showDots) {{
      (grp.pts || []).forEach((v, idx) => {{
        const jy = y + ((idx * 29) % 19 - 9);
        g += `<circle cx="${{sx(v).toFixed(1)}}" cy="${{jy.toFixed(1)}}" r="2.7" fill="${{col}}" fill-opacity="0.44"><title>${{escSvg(label)}} cell line · IC50 = ${{v.toFixed(3)}} µM</title></circle>`;
      }});
    }}
    const x10 = sx(grp.q10), x25 = sx(grp.q25), xMed = sx(grp.med), x75 = sx(grp.q75), x90 = sx(grp.q90);
    g += `<line x1="${{x10.toFixed(1)}}" y1="${{y.toFixed(1)}}" x2="${{x25.toFixed(1)}}" y2="${{y.toFixed(1)}}" stroke="${{col}}" stroke-width="1.6"/>`;
    g += `<line x1="${{x75.toFixed(1)}}" y1="${{y.toFixed(1)}}" x2="${{x90.toFixed(1)}}" y2="${{y.toFixed(1)}}" stroke="${{col}}" stroke-width="1.6"/>`;
    g += `<rect x="${{x25.toFixed(1)}}" y="${{(y - 14).toFixed(1)}}" width="${{Math.max(2, x75 - x25).toFixed(1)}}" height="28" rx="3" fill="${{col}}" fill-opacity="0.18" stroke="${{col}}" stroke-width="1.8">
      <title>${{escSvg(label)}} (n=${{grp.n}}) · Median IC50 = ${{grp.med.toFixed(2)}} µM [IQR ${{grp.q25.toFixed(2)}}–${{grp.q75.toFixed(2)}} µM]</title>
    </rect>`;
    g += `<line x1="${{xMed.toFixed(1)}}" y1="${{(y - 14).toFixed(1)}}" x2="${{xMed.toFixed(1)}}" y2="${{(y + 14).toFixed(1)}}" stroke="${{col}}" stroke-width="2.8"/>`;
    return g;
  }};

  const shortStrat = (dist.stratum || '').split('(')[0].trim();
  const yA = padT + ph * 0.30, yB = padT + ph * 0.73;
  const rx = W - padR + 16;
  const foldVal = Number(row.fold_ic50_ratio || 1);
  const dirBadge = foldVal < 1
    ? `${{(1 / foldVal).toFixed(2)}}x more sensitive (${{foldVal.toFixed(2)}}x IC50)`
    : `${{foldVal.toFixed(2)}}x more resistant`;

  wrap.innerHTML = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${{W}} ${{H}}" width="100%" height="${{H}}">
    <text x="${{padL}}" y="20" font-size="11.5" font-weight="600" fill="#202124">${{escSvg(dist.drug)}} (${{escSvg(dist.target)}}) &mdash; Cell-Line Dose-Response by ${{escSvg(shortStrat)}}</text>
    ${{grid}}
    ${{drawHorizBox(dist.A, yA, colA, 'Altered')}}
    ${{drawHorizBox(dist.B, yB, '#64748b', 'Control')}}
    <rect x="${{padL}}" y="${{padT}}" width="${{pw}}" height="${{ph}}" fill="none" stroke="#dadce0"/>
    <text x="${{padL + pw / 2}}" y="${{H - 7}}" font-size="11" font-weight="600" fill="#202124" text-anchor="middle">Cell-Line Half-Maximal Inhibitory Concentration IC50 (&mu;M, Log10 Scale &middot; Left = Higher Sensitivity)</text>
    <rect x="${{rx}}" y="${{padT}}" width="${{padR - 24}}" height="${{ph}}" rx="8" fill="#f8fafc" stroke="#e2e8f0"/>
    <text x="${{rx + 12}}" y="${{padT + 22}}" font-size="11.5" font-weight="700" fill="#202124">${{escSvg(dist.drug)}} &middot; ${{escSvg(dist.target)}}</text>
    <text x="${{rx + 12}}" y="${{padT + 42}}" font-size="10.5" font-family="monospace" font-weight="600" fill="${{colA}}">${{escSvg(dirBadge)}}</text>
    <text x="${{rx + 12}}" y="${{padT + 61}}" font-size="10" font-family="monospace" fill="#202124">Altered med: ${{dist.A.med.toFixed(2)}} &mu;M vs Control: ${{dist.B.med.toFixed(2)}} &mu;M</text>
    <text x="${{rx + 12}}" y="${{padT + 79}}" font-size="10" font-family="monospace" fill="#5f6368">&Delta;AUC = ${{row.delta_auc ? (Number(row.delta_auc)>=0?'+':'')+Number(row.delta_auc).toFixed(3) : '—'}} &middot; Raw p = ${{row.p_value_two_sided || '—'}}</text>
    <text x="${{rx + 12}}" y="${{padT + 97}}" font-size="10" font-family="monospace" font-weight="600" fill="#00709b">Lineage-Deconfounded p = ${{row.lineage_adj_p_value || '—'}} (Eq. F18)</text>
    <text x="${{rx + 12}}" y="${{padT + 116}}" font-size="9.5" fill="#80868b">Click any bar or table row below to switch compound</text>
  </svg>`;
}}

/* ==========================================================================
   Standalone Client-Side User-Data Engines (Cohort, Small-RNA, Local ORA, MTB)
   ========================================================================== */
const ST_CORE10 = new Set(['DROSHA','DGCR8','XPO5','DICER1','TARBP2','PRKRA','AGO1','AGO2','AGO3','AGO4']);
const ST_EXT12 = new Set([...ST_CORE10, 'LIN28A', 'LIN28B']);
const ST_PANEL14 = new Set([...ST_EXT12, 'SMAD2', 'SMAD4']);
let lastUserCohortRows = [];
let lastUserMirnaRows = [];
let lastUserOraRows = [];
let lastMtbReport = null;

/* Standalone Engine A: Cohort CNA & Hypermutator Deconfounder */
function loadCustomCohortDemo(silent) {{
  const demo = [
    'Sample_ID\tGene\tGISTIC2_CNA\tNonsyn_Mut\tTMB',
    'PT_01_OV\tAGO2\t2\t0\t3.2',
    'PT_02_OV\tAGO2\t1\t0\t2.8',
    'PT_03_OV\tAGO1\t-2\t0\t3.5',
    'PT_03_OV\tAGO3\t-2\t0\t3.5',
    'PT_03_OV\tAGO4\t-2\t0\t3.5',
    'PT_04_BRCA\tAGO2\t1\t0\t1.9',
    'PT_05_BRCA\tDROSHA\t1\t0\t2.1',
    'PT_06_UCEC_POLE\tDICER1\t0\t1\t68.4',
    'PT_06_UCEC_POLE\tXPO5\t0\t1\t68.4',
    'PT_07_UCEC_IIIb\tDICER1\t0\t1\t4.6',
    'PT_08_COAD_MSI\tTARBP2\t0\t1\t34.2',
    'PT_09_PAAD\tSMAD2\t-2\t0\t2.7',
    'PT_09_PAAD\tSMAD4\t-2\t1\t2.7',
    'PT_10_LUAD\tDGCR8\t-1\t0\t5.4',
    'PT_11_WILMS\tDROSHA\t0\t1\t0.8',
    'PT_12_WILMS\tLIN28B\t2\t0\t0.9',
    'PT_13_LUSC\tXPO5\t2\t0\t6.1',
    'PT_14_HNSC\tAGO2\t1\t0\t4.0',
    'PT_15_BLCA\tPRKRA\t1\t0\t5.2',
    'PT_16_SKCM\tAGO1\t-1\t0\t8.8',
    'PT_16_SKCM\tAGO3\t-1\t0\t8.8',
    'PT_17_STAD_MSI\tXPO5\t0\t1\t29.5',
    'PT_18_KIRC\tDICER1\t0\t0\t1.4',
    'PT_19_THCA\tDICER1\t0\t1\t0.7',
    'PT_20_GBM\tAGO2\t0\t0\t1.8',
    'PT_21_PRAD\tSMAD4\t-1\t0\t1.5',
    'PT_22_LIHC\tAGO2\t2\t0\t3.1',
    'PT_23_SARC\tLIN28A\t2\t0\t2.2',
    'PT_24_LUAD\tDROSHA\t0\t0\t3.9'
  ].join('\\n');
  const box = document.getElementById('user-cohort-input');
  if (box) box.value = demo;
  if (!silent) runUserCohortDeconfounder();
}}

function handleCohortFileSelect(files) {{
  if (!files || !files.length) return;
  const rdr = new FileReader();
  rdr.onload = e => {{
    document.getElementById('user-cohort-input').value = String(e.target.result || '');
    runUserCohortDeconfounder();
  }};
  rdr.readAsText(files[0]);
}}

function runUserCohortDeconfounder() {{
  const raw = (document.getElementById('user-cohort-input') || {{}}).value || '';
  const lines = raw.split(/\\r?\\n/).map(s => s.trim()).filter(s => s && !s.startsWith('#'));
  if (lines.length < 2) return;
  const delim = lines[0].includes('\\t') ? '\\t' : ',';
  const hdr = lines[0].split(delim).map(h => h.trim().toLowerCase());
  const idxS = Math.max(0, hdr.findIndex(h => /sample|patient|id/.test(h)));
  const idxG = Math.max(1, hdr.findIndex(h => /gene|hugo|symbol/.test(h)));
  const idxC = hdr.findIndex(h => /gistic|cna|copy/.test(h));
  const idxM = hdr.findIndex(h => /mut|nonsyn|variant/.test(h));
  const idxT = hdr.findIndex(h => /tmb|hyper/.test(h));

  const samples = {{}};
  let shallowFiltered = 0, hyperMutCalls = 0;

  for (let i = 1; i < lines.length; i++) {{
    const cols = lines[i].split(delim).map(c => c.trim());
    const sid = cols[idxS] || '';
    const gene = (cols[idxG] || '').toUpperCase();
    if (!sid || !gene) continue;
    const cna = idxC >= 0 ? (parseInt(cols[idxC], 10) || 0) : 0;
    const mStr = idxM >= 0 ? cols[idxM] : '0';
    const mut = (mStr && mStr !== '0' && !/^(wt|none|false)$/i.test(mStr)) ? (parseInt(mStr, 10) || 1) : 0;
    const tmb = idxT >= 0 ? (parseFloat(cols[idxT]) || 0) : 0;
    const isHyp = tmb >= 10.0;

    if (!samples[sid]) samples[sid] = {{ genes: {{}}, hyper: false, tmb: 0, notes: [] }};
    if (isHyp) samples[sid].hyper = true;
    samples[sid].tmb = Math.max(samples[sid].tmb, tmb);
    if (Math.abs(cna) === 1 && ST_PANEL14.has(gene)) {{
      shallowFiltered++;
      samples[sid].notes.push(`${{gene}} ±1 arm CNA`);
    }}
    if (mut > 0 && isHyp && ST_PANEL14.has(gene)) {{
      hyperMutCalls++;
      samples[sid].notes.push(`${{gene}} hypermut`);
    }}
    const prev = samples[sid].genes[gene] || [0, 0];
    samples[sid].genes[gene] = [Math.abs(cna) >= Math.abs(prev[0]) ? cna : prev[0], Math.max(prev[1], mut)];
  }}

  const sids = Object.keys(samples);
  const N = sids.length;
  if (!N) return;
  let c10B = 0, e12B = 0, p14B = 0, c10S = 0, e12S = 0, p14S = 0, c10Nhm = 0, nhmDen = 0, synSaved = 0;
  lastUserCohortRows = [];

  sids.forEach(sid => {{
    const s = samples[sid];
    const gm = s.genes;
    const hasBroad = set => [...set].some(g => gm[g] && (gm[g][1] > 0 || gm[g][0] !== 0));
    const hasStrict = set => [...set].some(g => gm[g] && (gm[g][1] > 0 || Math.abs(gm[g][0]) === 2));
    const b10 = hasBroad(ST_CORE10), b12 = hasBroad(ST_EXT12), b14 = hasBroad(ST_PANEL14);
    const s10 = hasStrict(ST_CORE10), s12 = hasStrict(ST_EXT12), s14 = hasStrict(ST_PANEL14);
    const agoHits = ['AGO1','AGO3','AGO4'].filter(g => gm[g] && (gm[g][1] > 0 || Math.abs(gm[g][0]) === 2)).length;
    const smdHits = ['SMAD2','SMAD4'].filter(g => gm[g] && (gm[g][1] > 0 || Math.abs(gm[g][0]) === 2)).length;
    if (agoHits > 1) {{ synSaved += (agoHits - 1); s.notes.push(`1p34.3 (${{agoHits}}→1)`); }}
    if (smdHits > 1) {{ synSaved += (smdHits - 1); s.notes.push(`18q21 (${{smdHits}}→1)`); }}
    if (!s.hyper) {{ nhmDen++; if (s10) c10Nhm++; }}
    c10B += b10 ? 1 : 0; e12B += b12 ? 1 : 0; p14B += b14 ? 1 : 0;
    c10S += s10 ? 1 : 0; e12S += s12 ? 1 : 0; p14S += s14 ? 1 : 0;
    lastUserCohortRows.push({{
      sampleId: sid,
      isHypermutated: s.hyper ? 1 : 0,
      tmb: s.tmb,
      core10_broad: b10 ? 1 : 0,
      core10_strict: s10 ? 1 : 0,
      extended12_strict: s12 ? 1 : 0,
      panel14_strict: s14 ? 1 : 0,
      core10_nonhypermut_strict: (!s.hyper && s10) ? 1 : 0,
      artifacts_handled: s.notes.join('; ') || 'Clean'
    }});
  }});

  const pB10 = (100 * c10B / N), pS10 = (100 * c10S / N), pNhm10 = (100 * c10Nhm / Math.max(1, nhmDen));
  const pB12 = (100 * e12B / N), pS12 = (100 * e12S / N);
  const pB14 = (100 * p14B / N), pS14 = (100 * p14S / N);
  document.getElementById('user-cohort-summary').textContent = `${{N}} samples · Broad ${{pB10.toFixed(1)}}% → Strict ${{pS10.toFixed(1)}}% (Non-Hypermut ${{pNhm10.toFixed(1)}}%)`;

  const W = 1040, H = 212, Lx0 = 135, Lx1 = 555, Lw = Lx1 - Lx0;
  const sx = pct => Lx0 + (Math.max(0, Math.min(100, pct)) / 100) * Lw;
  const tiers = [
    ['Core-10', pB10, pS10, '#c5221f'],
    ['Extended-12', pB12, pS12, '#d97706'],
    ['Panel-14', pB14, pS14, '#00709b']
  ];
  let svgL = '';
  [0, 25, 50, 75, 100].forEach(v => {{
    const x = sx(v);
    svgL += `<line x1="${{x.toFixed(1)}}" y1="36" x2="${{x.toFixed(1)}}" y2="168" stroke="#eef1f5"/>`;
    svgL += `<text x="${{x.toFixed(1)}}" y="184" font-size="10" font-family="monospace" fill="#5f6368" text-anchor="middle">${{v}}%</text>`;
  }});
  tiers.forEach(([nm, bPct, sPct, col], i) => {{
    const y = 58 + i * 42;
    svgL += `<text x="${{Lx0 - 10}}" y="${{y + 4}}" font-size="11" font-weight="600" fill="#202124" text-anchor="end">${{nm}}</text>`;
    svgL += `<line x1="${{sx(sPct).toFixed(1)}}" y1="${{y}}" x2="${{sx(bPct).toFixed(1)}}" y2="${{y}}" stroke="#cbd5e1" stroke-width="3.2"/>`;
    svgL += `<circle cx="${{sx(bPct).toFixed(1)}}" cy="${{y}}" r="5.5" fill="#ffffff" stroke="#64748b" stroke-width="2"><title>${{nm}} Naive Broad Rate: ${{bPct.toFixed(1)}}%</title></circle>`;
    svgL += `<circle cx="${{sx(sPct).toFixed(1)}}" cy="${{y}}" r="6" fill="${{col}}"><title>${{nm}} Deconfounded Strict Rate: ${{sPct.toFixed(1)}}%</title></circle>`;
    svgL += `<text x="${{(Math.max(sx(bPct), sx(sPct)) + 9).toFixed(1)}}" y="${{y + 4}}" font-size="10" font-family="monospace" font-weight="600" fill="${{col}}">${{sPct.toFixed(1)}}% strict (vs ${{bPct.toFixed(1)}}% broad)</text>`;
  }});

  const Rx = 635;
  document.getElementById('user-cohort-svg').innerHTML = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${{W}} ${{H}}" width="100%" height="${{H}}">
    <text x="${{Lx0}}" y="22" font-size="11.5" font-weight="600" fill="#202124">A. Naive Broad vs Deconfounded Strict Pathway Burden (N = ${{N}})</text>
    <text x="${{Rx}}" y="22" font-size="11.5" font-weight="600" fill="#202124">B. False-Positive Confounders Removed</text>
    ${{svgL}}
    <rect x="${{Lx0}}" y="36" width="${{Lw}}" height="132" fill="none" stroke="#dadce0"/>
    <text x="${{Lx0 + Lw / 2}}" y="204" font-size="11" font-weight="600" fill="#202124" text-anchor="middle">Altered Patients (%)</text>
    <rect x="${{Rx}}" y="36" width="382" height="132" rx="8" fill="#f8fafc" stroke="#e2e8f0"/>
    <text x="${{Rx + 14}}" y="62" font-size="11" font-family="monospace" fill="#c5221f" font-weight="600">&bull; Shallow &plusmn;1 Arm Aneuploidy Filtered: ${{shallowFiltered}} calls</text>
    <text x="${{Rx + 14}}" y="88" font-size="11" font-family="monospace" fill="#00709b" font-weight="600">&bull; Syntenic 1p34.3 / 18q21 Duplicates Collapsed: ${{synSaved}} calls</text>
    <text x="${{Rx + 14}}" y="114" font-size="11" font-family="monospace" fill="#b06000" font-weight="600">&bull; Hypermutator (TMB &ge; 10) Calls Stratified: ${{hyperMutCalls}} calls</text>
    <text x="${{Rx + 14}}" y="144" font-size="11" font-family="monospace" fill="#137333" font-weight="700">&rarr; Clean Non-Hypermut Core-10 Driver Rate: ${{pNhm10.toFixed(1)}}% (${{c10Nhm}}/${{nhmDen}})</text>
  </svg>`;

  const tb = document.querySelector('#user-cohort-table tbody');
  if (tb) {{
    tb.innerHTML = lastUserCohortRows.map(r => `<tr>
      <td><code>${{escSvg(r.sampleId)}}</code></td>
      <td>${{r.isHypermutated ? tagDot('dot-amber', 'Hypermut (' + r.tmb + ')') : 'No (' + r.tmb + ')'}}</td>
      <td>${{r.core10_broad ? '1' : '0'}}</td>
      <td><strong>${{r.core10_strict ? tagDot('dot-crimson','Altered') : '0'}}</strong></td>
      <td>${{r.extended12_strict ? '1' : '0'}}</td>
      <td>${{r.panel14_strict ? '1' : '0'}}</td>
      <td>${{r.core10_nonhypermut_strict ? tagDot('dot-emerald','Driver (1)') : '0'}}</td>
      <td style="font-size:11.5px;color:var(--ink-2);">${{escSvg(r.artifacts_handled)}}</td>
    </tr>`).join('');
  }}
}}
function exportUserCohortCSV() {{ downloadCSV('miRBioGenAtlas_Deconfounded_User_Cohort.csv', lastUserCohortRows); }}

/* Standalone Engine B1: Small-RNA 5p:3p Cleavage & AGO2-Slicer Scorer */
function loadCustomMirnaDemo(mode, silent) {{
  const dicerDemo = [
    'miRNA_ID\tPPB_DICER1_E1705K\tSLCT_DICER1_D1709N\tUCEC_Passenger_VUS\tHealthy_WT_Ctrl',
    'hsa-let-7a-5p\t11\t16\t2150\t2650',
    'hsa-let-7a-3p\t58\t64\t52\t55',
    'hsa-let-7b-5p\t9\t14\t1680\t1920',
    'hsa-let-7b-3p\t44\t49\t38\t41',
    'hsa-let-7f-5p\t15\t19\t1420\t1750',
    'hsa-let-7f-3p\t51\t46\t34\t36',
    'hsa-miR-200c-5p\t6\t8\t38\t42',
    'hsa-miR-200c-3p\t590\t540\t560\t610',
    'hsa-miR-200b-5p\t5\t7\t32\t35',
    'hsa-miR-200b-3p\t430\t410\t445\t470',
    'hsa-miR-21-5p\t85\t110\t4100\t3800',
    'hsa-miR-21-3p\t130\t145\t105\t98',
    'hsa-miR-30a-5p\t28\t34\t890\t960',
    'hsa-miR-30a-3p\t190\t205\t180\t195',
    'hsa-miR-34a-5p\t18\t22\t140\t165',
    'hsa-miR-34a-3p\t24\t26\t19\t21',
    'hsa-miR-451a\t340\t315\t330\t355',
    'hsa-miR-144-5p\t15\t16\t14\t16'
  ].join('\\n');
  const lin28Demo = [
    'miRNA_ID\tWilms_LIN28B_Gain\tNBL_MYCN_LIN28B\tKidney_WT_Ctrl',
    'hsa-let-7a-5p\t18\t14\t2500',
    'hsa-let-7a-3p\t6\t5\t52',
    'hsa-let-7b-5p\t12\t10\t1880',
    'hsa-let-7b-3p\t5\t4\t40',
    'hsa-miR-200c-5p\t42\t36\t44',
    'hsa-miR-200c-3p\t520\t490\t580',
    'hsa-miR-21-5p\t3900\t3600\t3700',
    'hsa-miR-21-3p\t95\t88\t92',
    'hsa-miR-30a-5p\t940\t880\t950',
    'hsa-miR-30a-3p\t180\t175\t185',
    'hsa-miR-10a-5p\t1250\t1180\t1210',
    'hsa-miR-10a-3p\t45\t42\t44',
    'hsa-miR-451a\t290\t275\t310',
    'hsa-miR-144-5p\t14\t13\t15'
  ].join('\\n');
  const tdmdDemo = [
    'miRNA_ID\tGBM_CYRANO_NREP_TDMD\tZSWIM8_10q22_Del_Rescue\tLow_Trigger_WT_Ctrl',
    'hsa-let-7a-5p\t2450\t2520\t2600',
    'hsa-let-7a-3p\t52\t54\t55',
    'hsa-let-7b-5p\t1820\t1890\t1910',
    'hsa-let-7b-3p\t39\t41\t40',
    'hsa-let-7f-5p\t1640\t1700\t1720',
    'hsa-let-7f-3p\t35\t36\t36',
    'hsa-miR-200c-5p\t40\t42\t41',
    'hsa-miR-200c-3p\t560\t580\t575',
    'hsa-miR-21-5p\t3800\t3750\t3850',
    'hsa-miR-21-3p\t92\t90\t94',
    'hsa-miR-10a-5p\t1220\t1190\t1240',
    'hsa-miR-10a-3p\t42\t41\t43',
    'hsa-miR-30a-5p\t920\t940\t950',
    'hsa-miR-30a-3p\t180\t182\t185',
    'hsa-miR-7-5p\t8\t62\t115',
    'hsa-miR-7-1-3p\t95\t92\t94',
    'hsa-miR-7-2-3p\t48\t46\t45',
    'hsa-miR-29b-3p\t42\t310\t490',
    'hsa-miR-29b-1-5p\t18\t17\t18',
    'hsa-miR-30c-5p\t95\t390\t480',
    'hsa-miR-30c-1-3p\t22\t21\t22',
    'hsa-miR-451a\t315\t305\t320',
    'hsa-miR-144-5p\t15\t14\t15'
  ].join('\\n');
  const box = document.getElementById('user-mirna-input');
  if (box) box.value = mode === 'lin28' ? lin28Demo : (mode === 'tdmd' ? tdmdDemo : dicerDemo);
  if (!silent) runUserMirnaScorer();
}}

function handleMirnaFileSelect(files) {{
  if (!files || !files.length) return;
  const rdr = new FileReader();
  rdr.onload = e => {{
    document.getElementById('user-mirna-input').value = String(e.target.result || '');
    runUserMirnaScorer();
  }};
  rdr.readAsText(files[0]);
}}

function empiricalPercentileFromGrid(val, pctArr) {{
  if (!pctArr || pctArr.length < 101) return 50;
  if (val <= pctArr[0]) return 0.5;
  if (val >= pctArr[100]) return 99.9;
  for (let p = 1; p <= 100; p++) {{
    if (val <= pctArr[p]) {{
      const span = Math.max(1e-6, pctArr[p] - pctArr[p - 1]);
      return Math.max(0.1, Math.min(99.9, (p - 1) + (val - pctArr[p - 1]) / span));
    }}
  }}
  return 50;
}}

function runUserMirnaScorer() {{
  const raw = (document.getElementById('user-mirna-input') || {{}}).value || '';
  const lines = raw.split(/\\r?\\n/).map(s => s.trim()).filter(s => s && !s.startsWith('#'));
  if (lines.length < 2) return;
  const delim = lines[0].includes('\\t') ? '\\t' : ',';
  const hdr = lines[0].split(delim).map(s => s.trim());
  const sNames = hdr.slice(1);
  if (!sNames.length) return;

  const rawProfs = sNames.map(() => ({{}}));
  for (let i = 1; i < lines.length; i++) {{
    const cols = lines[i].split(delim).map(s => s.trim());
    const mid = (cols[0] || '').toLowerCase();
    if (!mid) continue;
    for (let si = 0; si < sNames.length && si + 1 < cols.length; si++) {{
      const v = parseFloat(cols[si + 1]);
      if (!Number.isNaN(v) && v >= 0) rawProfs[si][mid] = (rawProfs[si][mid] || 0) + v;
    }}
  }}

  const ref = (ATLAS.plots && ATLAS.plots.mir_ref) || {{}};
  const armRe = /^(hsa-(?:mir|let-7)[a-z0-9-]+)-(5p|3p)$/i;
  const let7Stems = ['hsa-let-7a','hsa-let-7b','hsa-let-7c','hsa-let-7d','hsa-let-7e','hsa-let-7f','hsa-let-7g','hsa-let-7i'];
  const mir200Ids = ['hsa-mir-200a-3p','hsa-mir-200b-3p','hsa-mir-200c-3p','hsa-mir-141-3p','hsa-mir-429'];

  lastUserMirnaRows = sNames.map((sname, si) => {{
    const p = rawProfs[si];
    const vals = Object.values(p);
    const sumV = vals.reduce((a, b) => a + b, 0);
    const maxV = Math.max(0, ...vals);
    const scale = (sumV > 1.2e6 && maxV > 2e4) ? (1e6 / sumV) : 1.0;
    const rpm = {{}};
    Object.entries(p).forEach(([k, v]) => {{ rpm[k] = v * scale; }});

    const stems = {{}};
    let sum5 = 0, sum3 = 0;
    Object.entries(rpm).forEach(([k, v]) => {{
      const m = k.match(armRe);
      if (m) {{
        const st = m[1].toLowerCase().replace(/-[1-9]$/, ''), arm = m[2].toLowerCase();
        if (!stems[st]) stems[st] = {{ '5p': 0, '3p': 0 }};
        stems[st][arm] += v;
        if (arm === '5p') sum5 += v; else sum3 += v;
      }}
    }});

    const dRatios = [];
    Object.values(stems).forEach(a => {{
      if ((a['5p'] + a['3p']) >= 1.0) dRatios.push(Math.log2((a['5p'] + 1) / (a['3p'] + 1)));
    }});
    const d53 = dRatios.length ? (dRatios.reduce((a, b) => a + b, 0) / dRatios.length) : 0;
    const f5 = (sum5 + sum3) > 0 ? (sum5 / (sum5 + sum3)) : 0.5;
    const l7 = let7Stems.filter(s => (s + '-5p') in rpm).map(s => Math.log2(rpm[s + '-5p'] + 1));
    const m200 = mir200Ids.filter(m => m in rpm).map(m => Math.log2(rpm[m] + 1));
    const l7Mean = l7.length ? (l7.reduce((a, b) => a + b, 0) / l7.length) : null;
    const m200Mean = m200.length ? (m200.reduce((a, b) => a + b, 0) / m200.length) : null;
    const slicer = ('hsa-mir-451a' in rpm && 'hsa-mir-144-5p' in rpm)
      ? (Math.log2(rpm['hsa-mir-451a'] + 1) - Math.log2(rpm['hsa-mir-144-5p'] + 1))
      : null;
    const pct = empiricalPercentileFromGrid(d53, ref.d53_pct);

    const tdmdRules = [
      ['miR-7-5p (CYRANO)', 'hsa-mir-7-5p', ['hsa-mir-7-1-3p', 'hsa-mir-7-2-3p', 'hsa-mir-7-3p'], -3.10],
      ['miR-29b-3p (NREP)', 'hsa-mir-29b-3p', ['hsa-mir-29b-1-5p', 'hsa-mir-29b-2-5p', 'hsa-mir-29b-5p'], 3.50],
      ['miR-30c-5p (SERPINE1)', 'hsa-mir-30c-5p', ['hsa-mir-30c-1-3p', 'hsa-mir-30c-2-3p', 'hsa-mir-30c-3p'], 3.20],
      ['miR-221-3p (BCL2L11)', 'hsa-mir-221-3p', ['hsa-mir-221-5p'], 5.30],
      ['miR-222-3p (BCL2L11)', 'hsa-mir-222-3p', ['hsa-mir-222-5p'], 2.60]
    ];
    const tdmdHits = [];
    tdmdRules.forEach(([lbl, gId, pIds, thr]) => {{
      if (gId in rpm) {{
        const pVals = pIds.filter(x => x in rpm).map(x => rpm[x]);
        const pSum = pVals.reduce((a, b) => a + b, 0);
        if (pVals.length && (rpm[gId] + pSum) >= 1.0) {{
          const hr = Math.log2((rpm[gId] + 1) / (pSum + 1));
          if (hr <= thr) tdmdHits.push(`${{lbl}} [${{hr.toFixed(2)}}]`);
        }}
      }}
    }});

    let call = 'Intact Canonical 5p:3p Dicing', col = '#137333';
    if (d53 <= 0.05) {{ call = 'DICER1 RNase IIIb 5p-Cleavage Defect'; col = '#c5221f'; }}
    else if (d53 <= 0.22) {{ call = 'Borderline 5p Arm Depletion'; col = '#d97706'; }}
    else if (l7Mean !== null && l7Mean < 6.0 && d53 > 0.25) {{ call = 'Selective let-7 Blockade (LIN28-Like)'; col = '#d97706'; }}
    else if (tdmdHits.length && d53 > 0.22) {{ call = 'Post-Dicing ZSWIM8 TDMD Guide Decay'; col = '#7c3aed'; }}

    return {{
      sample: sname,
      n_duplexes: dRatios.length,
      duplex_5p_3p_log2: Number(d53.toFixed(4)),
      tcga_percentile: Number(pct.toFixed(1)),
      arm_5p_fraction: Number(f5.toFixed(4)),
      let7_log2_rpm: l7Mean !== null ? Number(l7Mean.toFixed(2)) : null,
      mir200_log2_rpm: m200Mean !== null ? Number(m200Mean.toFixed(2)) : null,
      slicer_mir451a_minus_144: slicer !== null ? Number(slicer.toFixed(2)) : null,
      tdmd_substrates: tdmdHits.length ? tdmdHits.join('; ') : 'None',
      diagnosis: call,
      _col: col
    }};
  }});

  document.getElementById('user-mirna-summary').textContent = `${{lastUserMirnaRows.length}} user sample(s) scored vs 9,578 TCGA reference transcriptomes`;

  /* Render Interactive Histogram Overlay on 9,578 TCGA Tumours */
  const W = 1040, H = 228, padL = 62, padR = 32, padT = 34, padB = 40;
  const pw = W - padL - padR, ph = H - padT - padB;
  const xLo = ref.hist_lo ?? -1.44, xHi = ref.hist_hi ?? 1.08;
  const bins = ref.hist_bins || [];
  const maxBin = Math.max(1, ...bins);
  const sx = v => padL + ((Math.max(xLo, Math.min(xHi, v)) - xLo) / (xHi - xLo)) * pw;
  const bwPx = pw / Math.max(1, bins.length);

  let bars = '';
  bins.forEach((cnt, bi) => {{
    const bh = (cnt / maxBin) * (ph - 18);
    const bx = padL + bi * bwPx;
    const by = padT + ph - bh;
    bars += `<rect x="${{(bx + 0.6).toFixed(1)}}" y="${{by.toFixed(1)}}" width="${{Math.max(1, bwPx - 1.2).toFixed(1)}}" height="${{bh.toFixed(1)}}" fill="#cbd5e1" fill-opacity="0.72"/>`;
  }});

  let grid = '';
  [-1.2, -0.8, -0.4, 0.0, 0.4, 0.8].forEach(v => {{
    const x = sx(v);
    grid += `<line x1="${{x.toFixed(1)}}" y1="${{padT}}" x2="${{x.toFixed(1)}}" y2="${{padT + ph}}" stroke="${{v===0?'#94a3b8':'#eef1f5'}}" ${{v===0?'stroke-dasharray="3,3"':''}}/>`;
    grid += `<text x="${{x.toFixed(1)}}" y="${{padT + ph + 15}}" font-size="10" font-family="monospace" fill="#5f6368" text-anchor="middle">${{v > 0 ? '+' + v.toFixed(1) : v.toFixed(1)}}</text>`;
  }});

  const xWt = sx(ref.wt_med ?? 0.4753), xIIIb = sx(ref.iiib_med ?? -0.1116);
  let needles = `
    <line x1="${{xWt.toFixed(1)}}" y1="${{padT}}" x2="${{xWt.toFixed(1)}}" y2="${{padT + ph}}" stroke="#00709b" stroke-width="1.5" stroke-dasharray="5,3"/>
    <text x="${{(xWt + 4).toFixed(1)}}" y="${{padT + 12}}" font-size="9.5" font-weight="600" fill="#00709b">TCGA WT Med (+0.48)</text>
    <line x1="${{xIIIb.toFixed(1)}}" y1="${{padT}}" x2="${{xIIIb.toFixed(1)}}" y2="${{padT + ph}}" stroke="#c5221f" stroke-width="1.5" stroke-dasharray="5,3"/>
    <text x="${{(xIIIb - 5).toFixed(1)}}" y="${{padT + 12}}" font-size="9.5" font-weight="600" fill="#c5221f" text-anchor="end">TCGA IIIb Med (&minus;0.11)</text>
  `;

  lastUserMirnaRows.forEach((r, idx) => {{
    const x = sx(r.duplex_5p_3p_log2);
    const ly = padT + 28 + (idx % 4) * 16;
    needles += `<line x1="${{x.toFixed(1)}}" y1="${{padT + 16}}" x2="${{x.toFixed(1)}}" y2="${{padT + ph}}" stroke="${{r._col}}" stroke-width="2.6"/>`;
    needles += `<circle cx="${{x.toFixed(1)}}" cy="${{ly}}" r="5" fill="${{r._col}}" stroke="#ffffff" stroke-width="1.2">
      <title>${{escSvg(r.sample)}} · Duplex 5p:3p log2 = ${{r.duplex_5p_3p_log2}} (TCGA P${{r.tcga_percentile}}) · ${{r.diagnosis}}</title>
    </circle>`;
    const anc = x > padL + pw - 160 ? 'end' : 'start';
    needles += `<text x="${{(anc === 'end' ? x - 8 : x + 8).toFixed(1)}}" y="${{ly + 3.5}}" font-size="10" font-family="monospace" font-weight="700" fill="${{r._col}}" text-anchor="${{anc}}">${{escSvg(r.sample)}} (${{r.duplex_5p_3p_log2 >= 0 ? '+' : ''}}${{r.duplex_5p_3p_log2.toFixed(2)}})</text>`;
  }});

  document.getElementById('user-mirna-svg').innerHTML = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${{W}} ${{H}}" width="100%" height="${{H}}">
    <text x="${{padL}}" y="20" font-size="11.5" font-weight="600" fill="#202124">User Sample Overlay Against Empirical N = 9,578 TCGA PanCanAtlas Duplex 5p:3p Distribution</text>
    ${{grid}}${{bars}}${{needles}}
    <rect x="${{padL}}" y="${{padT}}" width="${{pw}}" height="${{ph}}" fill="none" stroke="#dadce0"/>
    <text x="${{padL + pw / 2}}" y="${{H - 6}}" font-size="11" font-weight="600" fill="#202124" text-anchor="middle">Mean Within-Hairpin Duplex log2((5p + 1) / (3p + 1)) Ratio</text>
    <text x="18" y="${{padT + ph / 2}}" font-size="11" font-weight="600" fill="#202124" text-anchor="middle" transform="rotate(-90 18 ${{padT + ph / 2}})">TCGA Tumours</text>
  </svg>`;

  const tb = document.querySelector('#user-mirna-table tbody');
  if (tb) {{
    tb.innerHTML = lastUserMirnaRows.map(r => `<tr>
      <td><strong>${{escSvg(r.sample)}}</strong></td>
      <td>${{r.n_duplexes}}</td>
      <td><strong style="color:${{r._col}};">${{r.duplex_5p_3p_log2 >= 0 ? '+' : ''}}${{r.duplex_5p_3p_log2.toFixed(3)}}</strong></td>
      <td>P${{r.tcga_percentile.toFixed(1)}}</td>
      <td>${{r.arm_5p_fraction.toFixed(3)}}</td>
      <td>${{r.let7_log2_rpm !== null ? r.let7_log2_rpm.toFixed(2) : '—'}}</td>
      <td>${{r.slicer_mir451a_minus_144 !== null ? '+' + r.slicer_mir451a_minus_144.toFixed(2) : '—'}}</td>
      <td style="font-size:11.5px;color:${{r.tdmd_substrates !== 'None' ? '#7c3aed' : 'var(--ink-3)'}};">${{escSvg(r.tdmd_substrates)}}</td>
      <td><strong style="color:${{r._col}};">${{escSvg(r.diagnosis)}}</strong></td>
    </tr>`).join('');
  }}
}}
function exportUserMirnaCSV() {{
  downloadCSV('miRBioGenAtlas_User_SmallRNA_Scores.csv', lastUserMirnaRows.map(({{_col, ...rest}}) => rest));
}}

/* Standalone Engine B2: Exact Offline Hypergeometric ORA & Benjamini-Hochberg FDR (Eq. F19) */
function logGammaLanczos(z) {{
  const g = 7;
  const p = [
    0.99999999999980993, 676.5203681218851, -1259.1392167224028,
    771.32342877765313, -176.61502916214059, 12.507343278686905,
    -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7
  ];
  if (z < 0.5) return Math.log(Math.PI) - Math.log(Math.sin(Math.PI * z)) - logGammaLanczos(1 - z);
  z -= 1;
  let x = p[0];
  for (let i = 1; i < g + 2; i++) x += p[i] / (z + i);
  const t = z + g + 0.5;
  return 0.5 * Math.log(2 * Math.PI) + (z + 0.5) * Math.log(t) - t + Math.log(x);
}}

function logChooseExact(n, k) {{
  if (k < 0 || k > n) return -Infinity;
  return logGammaLanczos(n + 1) - logGammaLanczos(k + 1) - logGammaLanczos(n - k + 1);
}}

function hypergeomUpperTail(k, M, K, n) {{
  if (k <= 0) return 1.0;
  const hi = Math.min(K, n);
  if (k > hi) return 0.0;
  const den = logChooseExact(M, n);
  const terms = [];
  for (let i = k; i <= hi; i++) terms.push(logChooseExact(K, i) + logChooseExact(M - K, n - i) - den);
  const mx = Math.max(...terms);
  let sum = 0;
  for (let i = 0; i < terms.length; i++) sum += Math.exp(terms[i] - mx);
  return Math.min(1.0, Math.exp(mx) * sum);
}}

function loadOraPreset(mode, silent) {{
  const presets = {{
    let7: 'HMGA2, IGF2BP1, IGF2BP2, IGF2BP3, LIN28B, MYCN, NRAS, CCND2, CDC25A, CDK6, DICER1',
    mir200: 'ZEB1, ZEB2, FN1, VIM, SNAI2, TWIST1, CDH2, TGFBR2',
    p53hrd: 'BCL2, CCND1, CDK6, MET, MYC, SIRT1, BRCA1, BRCA2, RAD51, PALB2, AGO2'
  }};
  const box = document.getElementById('user-ora-input');
  if (box) box.value = presets[mode] || presets.let7;
  if (!silent) runStandaloneOraBrowser();
}}

function runLocalOraFromVcfGenes() {{
  if (!lastBatchRows || !lastBatchRows.length) runBatchTriage();
  const genes = [...new Set((lastBatchRows || []).filter(r => r.gene && r.gene !== '—').map(r => r.gene))];
  switchTab('tab-mirna', document.getElementById('btn-tab-mirna'));
  switchSub('mir-sub', 'mir-custom', document.getElementById('seg-mir-custom'));
  document.getElementById('user-ora-input').value = genes.length ? genes.join(', ') : 'DICER1, DROSHA, TP53';
  runStandaloneOraBrowser();
  document.getElementById('user-ora-input').scrollIntoView({{behavior: 'smooth', block: 'center'}});
}}

function runStandaloneOraBrowser() {{
  const raw = (document.getElementById('user-ora-input') || {{}}).value || '';
  const qSet = new Set(raw.split(/[\\s,;]+/).map(g => g.trim().toUpperCase().replace(/[^A-Z0-9-]/g, '')).filter(Boolean));
  const n = qSet.size;
  if (!n || !ATLAS.ora_sets) return;
  const M = 20196;

  const res = ATLAS.ora_sets.map(gs => {{
    const members = gs.genes.map(g => g.toUpperCase());
    const ov = members.filter(g => qSet.has(g));
    const k = ov.length, K = members.length;
    const p = k > 0 ? hypergeomUpperTail(k, M, K, n) : 1.0;
    const a = k, b = Math.max(0, K - k), c = Math.max(0, n - k), d = Math.max(1, M - K - n + k);
    const orVal = a > 0 ? (a * d) / Math.max(0.5, b * c) : 0;
    return {{
      gene_set: gs.id.replace(/^miRBioGenAtlas_/, ''),
      full_id: gs.id,
      overlap: `${{k}} / ${{K}}`,
      k, K,
      odds_ratio: Number(orVal.toFixed(2)),
      p_value: p,
      fdr_bh: 1.0,
      genes: ov.join(', ') || '—'
    }};
  }}).sort((a, b) => (a.p_value - b.p_value) || (b.odds_ratio - a.odds_ratio));

  let minQ = 1.0;
  for (let i = res.length - 1; i >= 0; i--) {{
    minQ = Math.min(minQ, (res[i].p_value * res.length) / (i + 1));
    res[i].fdr_bh = minQ;
  }}
  lastUserOraRows = res;

  const top8 = res.slice(0, 8);
  const W = 1040, H = 236, padL = 265, padR = 135, padT = 32, padB = 36;
  const pw = W - padL - padR, ph = H - padT - padB;
  const maxNlp = Math.max(3.5, Math.max(0, ...top8.map(r => -Math.log10(Math.max(1e-25, r.p_value)))) * 1.12);
  const sx = v => padL + (Math.max(0, Math.min(maxNlp, v)) / maxNlp) * pw;
  const rH = ph / top8.length;

  let svg = '';
  const xSig = sx(-Math.log10(0.05));
  svg += `<line x1="${{xSig.toFixed(1)}}" y1="${{padT}}" x2="${{xSig.toFixed(1)}}" y2="${{padT + ph}}" stroke="#c5221f" stroke-width="1.2" stroke-dasharray="4,3"/>`;
  top8.forEach((r, i) => {{
    const nlp = -Math.log10(Math.max(1e-25, r.p_value));
    const y = padT + i * rH + 3;
    const col = r.fdr_bh < 0.05 ? '#c5221f' : (r.p_value < 0.05 ? '#00709b' : '#94a3b8');
    svg += `<text x="${{padL - 8}}" y="${{(y + rH * 0.56).toFixed(1)}}" font-size="10" font-family="monospace" font-weight="600" fill="#202124" text-anchor="end">${{escSvg(r.gene_set.slice(0, 34))}}</text>`;
    svg += `<rect x="${{padL}}" y="${{y.toFixed(1)}}" width="${{Math.max(2, sx(nlp) - padL).toFixed(1)}}" height="${{(rH - 6).toFixed(1)}}" rx="3" fill="${{col}}" fill-opacity="0.82">
      <title>${{escSvg(r.full_id)}} · Overlap ${{r.overlap}} (${{r.genes}}) · OR=${{r.odds_ratio}} · p=${{r.p_value.toExponential(2)}} · BH-FDR=${{r.fdr_bh.toExponential(2)}}</title>
    </rect>`;
    svg += `<text x="${{(sx(nlp) + 6).toFixed(1)}}" y="${{(y + rH * 0.56).toFixed(1)}}" font-size="9.5" font-family="monospace" fill="${{col}}">q=${{r.fdr_bh < 0.001 ? r.fdr_bh.toExponential(1) : r.fdr_bh.toFixed(3)}} (${{r.overlap}})</text>`;
  }});

  document.getElementById('user-ora-svg').innerHTML = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${{W}} ${{H}}" width="100%" height="${{H}}">
    <text x="${{padL}}" y="20" font-size="11.5" font-weight="600" fill="#202124">Standalone Local Hypergeometric Enrichment (&minus;log10 p &middot; Query n = ${{n}} Genes vs M = 20,196 Coding Genes)</text>
    ${{svg}}
    <rect x="${{padL}}" y="${{padT}}" width="${{pw}}" height="${{ph}}" fill="none" stroke="#dadce0"/>
    <text x="${{padL + pw / 2}}" y="${{H - 7}}" font-size="11" font-weight="600" fill="#202124" text-anchor="middle">&minus;log10(Exact Hypergeometric p-value) &middot; Dashed Line = p &lt; 0.05 (Crimson = BH-FDR &lt; 0.05)</text>
  </svg>`;

  const tb = document.querySelector('#user-ora-table tbody');
  if (tb) {{
    tb.innerHTML = res.filter(r => r.k > 0 || res.indexOf(r) < 6).map(r => `<tr>
      <td><strong>${{escSvg(r.gene_set)}}</strong></td>
      <td><code>${{r.overlap}}</code></td>
      <td><strong>${{r.odds_ratio}}&times;</strong></td>
      <td>${{r.p_value < 1e-3 ? r.p_value.toExponential(2) : r.p_value.toFixed(4)}}</td>
      <td><strong style="color:${{r.fdr_bh < 0.05 ? 'var(--crimson)' : 'var(--ink-2)'}};">${{r.fdr_bh < 1e-3 ? r.fdr_bh.toExponential(2) : r.fdr_bh.toFixed(4)}}</strong></td>
      <td style="white-space:normal;font-family:var(--mono);font-size:11px;">${{escSvg(r.genes)}}</td>
    </tr>`).join('');
  }}
}}
function exportUserOraCSV() {{ downloadCSV('miRBioGenAtlas_Standalone_ORA_Results.csv', lastUserOraRows); }}

/* Standalone Engine C: Single-Patient Molecular Tumour Board & Actionability Simulator */
function loadMtbPreset(caseId, silent) {{
  const presets = {{
    wilms: {{ vars: 'DROSHA E1147K', cna: 'LIN28B_GAIN', lin28z: '2.8', d53: '0.28', hrd: '12' }},
    ppb:   {{ vars: 'DICER1 Q84*; DICER1 E1705K', cna: 'NONE', lin28z: '0.5', d53: '-0.36', hrd: '9' }},
    hgsoc: {{ vars: 'TP53 R175H', cna: 'AGO2_AMP_1P34_DEL', lin28z: '-0.2', d53: '0.46', hrd: '54' }}
  }};
  const p = presets[caseId] || presets.wilms;
  document.getElementById('mtb-vars').value = p.vars;
  document.getElementById('mtb-cna').value = p.cna;
  document.getElementById('mtb-lin28z').value = p.lin28z;
  document.getElementById('mtb-d53').value = p.d53;
  document.getElementById('mtb-hrd').value = p.hrd;
  if (!silent) runPatientActionability();
}}

function runPatientActionability() {{
  const rawVars = (document.getElementById('mtb-vars') || {{}}).value || '';
  const cnaMode = (document.getElementById('mtb-cna') || {{}}).value || 'NONE';
  const linZ = parseFloat((document.getElementById('mtb-lin28z') || {{}}).value || '0') || 0;
  const d53 = parseFloat((document.getElementById('mtb-d53') || {{}}).value || '0.47') || 0;
  const hrd = parseFloat((document.getElementById('mtb-hrd') || {{}}).value || '10') || 0;

  const tokens = rawVars.split(/[;,\\n]+/).map(s => s.trim()).filter(Boolean);
  const parsedVars = [];
  let needAsyncGene = '';
  tokens.forEach(t => {{
    const u = resolveUniversalVariantQuery(t);
    if (u && u.gene && u.norm && !u.err) {{
      if (u.alt !== '*' && !(window.SAT_CACHE && window.SAT_CACHE[u.gene])) needAsyncGene = u.gene;
      parsedVars.push(u);
    }}
  }});
  if (needAsyncGene) {{
    ensureSatLoaded(needAsyncGene, () => runPatientActionability());
    return;
  }}

  const varSummaries = parsedVars.map(u => {{
    const gCache = (window.SAT_CACHE && window.SAT_CACHE[u.gene]) || {{}};
    const cEntry = gCache[String(u.pos)];
    const sRow = cEntry && u.alt !== '*' ? (cEntry.s.find(x => x[0] === u.alt) || null) : null;
    const am = sRow ? sRow[1] : null, if1 = sRow ? sRow[4] : null;
    const dna = cEntry ? cEntry.m[2] : null, dmet = cEntry ? cEntry.m[3] : null;
    const acmg = computeClinGenAcmg(u.gene, u.wt, u.pos, u.alt, am, if1, dna, dmet);
    const mech = u.alt === '*' ? 'Truncating_LoF' : ((am >= 0.564) ? (if1 > -1.5 ? 'Fold_Preserving_Catalytic_or_Interface' : 'Thermodynamic_Fold_Destabilizing') : 'Tolerated_Neutral');
    return {{ gene: u.gene, variant: u.norm, acmg: acmg.code, pts: acmg.pts, post: acmg.post, mech, am, if1 }};
  }});

  const hasDicerLoF = varSummaries.some(v => v.gene === 'DICER1' && v.mech === 'Truncating_LoF') || cnaMode === 'DICER1_DEL';
  const hasDicerIIIb = varSummaries.some(v => v.gene === 'DICER1' && v.mech === 'Fold_Preserving_Catalytic_or_Interface');
  const twoHitDicer = hasDicerLoF && hasDicerIIIb;
  const hasCore10Driver = varSummaries.some(v => ST_CORE10.has(v.gene) && v.pts >= 4) || cnaMode === 'DICER1_DEL';
  const hasTp53Mut = varSummaries.some(v => v.gene === 'TP53' && v.pts >= 2);
  const linActive = linZ >= 1.5 || cnaMode === 'LIN28B_GAIN';
  const has1p34 = cnaMode === '1P34_DEL' || cnaMode === 'AGO2_AMP_1P34_DEL';
  const hasAgo2Amp = cnaMode === 'AGO2_AMP' || cnaMode === 'AGO2_AMP_1P34_DEL';

  const riskNotes = [];
  if (linActive) riskNotes.push('LIN28A/B Oncofetal Reactivation: Multivariable Cox OS HR = 1.36 (p = 3.5e-3)');
  if (hasAgo2Amp) riskNotes.push('8q24.3 AGO2 Focal +2 Amp: Multivariable Cox OS HR = 1.23 (p = 0.017)');
  if (has1p34) riskNotes.push('1p34.3 AGO1/3/4 Co-Deletion: Collateral CRISPR dependency on AGO2 (p = 5.4e-4)');
  if (hrd >= 42) riskNotes.push(`Clinical HRD-Positive (${{hrd}} ≥ 42): Homologous recombination repair deficiency`);
  if (d53 <= 0.05) riskNotes.push(`Endogenous 5p:3p Collapse (${{d53.toFixed(2)}}): Confirms catalytic RNase IIIb 5p defect`);
  if (!riskNotes.length) riskNotes.push('Baseline pathway hazard stratum (no high-risk LIN28, 8q24.3 +2, or HRD trigger)');

  const matchedDrugs = [];
  (ATLAS.pgx_bench || []).forEach(r => {{
    if (r.benchmark_id === 'PGX_CTRL_TP53_Mut_vs_WT') {{
      if (!hasTp53Mut) matchedDrugs.push({{ ...r, _note: 'TP53 Wild-Type MDM2 sensitivity', _sensFold: Number(Number(r.fold_ic50_ratio).toFixed(2)) }});
      return;
    }}
    const st = r.biomarker_stratum;
    if ((linActive && st.includes('LIN28')) || (has1p34 && st.includes('1p34.3')) || (hasCore10Driver && st.includes('Core-10')) || (hasAgo2Amp && st.includes('AGO2'))) {{
      const f = Number(r.fold_ic50_ratio);
      if (f < 1.0) matchedDrugs.push({{ ...r, _note: st.split('(')[0].trim(), _sensFold: Number((1 / f).toFixed(2)) }});
    }}
  }});
  matchedDrugs.sort((a, b) => b._sensFold - a._sensFold);

  lastMtbReport = {{ inputs: {{ variants: rawVars, cnaMode, lin28_z: linZ, duplex_5p_3p_log2: d53, hrd }}, twoHitDicer, variants: varSummaries, prognostic_and_crispr: riskNotes, candidate_compounds: matchedDrugs.slice(0, 8) }};

  const vHtml = varSummaries.length
    ? varSummaries.map(v => `<div style="margin-bottom:6px;"><strong>${{v.gene}} ${{v.variant}}</strong> &middot; <span class="ver-pill" style="background:var(--accent-soft);color:var(--accent);font-weight:600;">${{v.acmg}} (${{v.pts >= 0 ? '+' : ''}}${{v.pts}} pts, P=${{(v.post*100).toFixed(1)}}%)</span><div class="meta-note">${{v.mech.replace(/_/g, ' ')}}${{v.if1 !== null ? ' · ESM-IF1 ΔlogP = ' + v.if1.toFixed(2) : ''}}</div></div>`).join('')
    : '<div class="meta-note">No coding variants entered in panel genes.</div>';

  document.getElementById('mtb-cards-grid').innerHTML = `
    <div class="eq-card">
      <div>
        <div style="font-size:11px;font-family:var(--mono);color:var(--accent);font-weight:600;margin-bottom:4px;">1 &middot; VARIANT &amp; CLINGEN ACMG TRIAGE</div>
        ${{twoHitDicer ? '<div style="padding:6px 10px;margin-bottom:8px;border-radius:6px;background:rgba(197,34,31,0.09);color:#c5221f;font-size:12px;font-weight:600;">Compound Two-Hit DICER1 Syndrome Pattern Detected (LoF + RNase IIIb Hotspot)</div>' : ''}}
        ${{vHtml}}
      </div>
    </div>
    <div class="eq-card">
      <div>
        <div style="font-size:11px;font-family:var(--mono);color:var(--accent);font-weight:600;margin-bottom:4px;">2 &middot; PROGNOSTIC, HRD &amp; SYNTHETIC LETHALITY</div>
        <ul style="margin:4px 0 0;padding-left:17px;font-size:12.5px;color:var(--ink-2);line-height:1.55;">
          ${{riskNotes.map(n => `<li>${{escSvg(n)}}</li>`).join('')}}
        </ul>
      </div>
    </div>
  `;

  const topD = matchedDrugs.slice(0, 7);
  const W = 1040, H = Math.max(150, 68 + topD.length * 26), padL = 235, padR = 215, padT = 32, padB = 34;
  const pw = W - padL - padR, ph = H - padT - padB;
  if (!topD.length) {{
    document.getElementById('mtb-drug-svg').innerHTML = '<div style="padding:16px;text-align:center;color:var(--ink-3);font-size:12.5px;">Select a pathway alteration above to view matched lineage-deconfounded compound sensitivities.</div>';
    return;
  }}
  const maxF = Math.max(3.0, Math.max(0, ...topD.map(d => d._sensFold)) * 1.12);
  const sx = f => padL + (Math.min(maxF, f) / maxF) * pw;
  const rH = ph / topD.length;
  let bars = '';
  topD.forEach((d, i) => {{
    const y = padT + i * rH + 3;
    const col = d.benchmark_id.includes('CTRL') ? '#00709b' : '#137333';
    bars += `<text x="${{padL - 8}}" y="${{(y + rH * 0.58).toFixed(1)}}" font-size="10.5" font-weight="600" fill="#202124" text-anchor="end">${{escSvg(d.compound)}} <tspan font-weight="400" fill="#5f6368">(${{escSvg(d.molecular_target.slice(0, 18))}})</tspan></text>`;
    bars += `<rect x="${{padL}}" y="${{y.toFixed(1)}}" width="${{Math.max(4, sx(d._sensFold) - padL).toFixed(1)}}" height="${{(rH - 6).toFixed(1)}}" rx="3" fill="${{col}}" fill-opacity="0.80">
      <title>${{escSvg(d.compound)}} (${{escSvg(d.molecular_target)}}) · ${{d._sensFold}}x lower IC50 in ${{escSvg(d._note)}} · Lineage-Adj p = ${{d.lineage_adj_p_value}}</title>
    </rect>`;
    bars += `<text x="${{(sx(d._sensFold) + 7).toFixed(1)}}" y="${{(y + rH * 0.58).toFixed(1)}}" font-size="10" font-family="monospace" font-weight="600" fill="${{col}}">${{d._sensFold.toFixed(2)}}&times; sens &middot; adj p=${{d.lineage_adj_p_value}}</text>`;
  }});

  document.getElementById('mtb-drug-svg').innerHTML = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${{W}} ${{H}}" width="100%" height="${{H}}">
    <text x="${{padL}}" y="20" font-size="11.5" font-weight="600" fill="#202124">Matched Lineage-Deconfounded Small-Molecule Sensitivities (266-Compound GDSC/CCLE Screen)</text>
    ${{bars}}
    <rect x="${{padL}}" y="${{padT}}" width="${{pw}}" height="${{ph}}" fill="none" stroke="#dadce0"/>
    <text x="${{padL + pw / 2}}" y="${{H - 6}}" font-size="11" font-weight="600" fill="#202124" text-anchor="middle">Fold Drug Hypersensitivity (Control Median IC50 / Altered Median IC50)</text>
  </svg>`;
}}

function exportMtbJson() {{
  if (!lastMtbReport) runPatientActionability();
  const a = document.createElement('a');
  a.href = URL.createObjectURL(new Blob([JSON.stringify(lastMtbReport, null, 2)], {{type: 'application/json'}}));
  a.download = 'miRBioGenAtlas_Patient_Actionability_Report.json';
  a.click();
}}

function downloadCSV(filename, rows) {{
  if (!rows.length) return;
  const keys = Object.keys(rows[0]);
  const csv = [keys.join(','), ...rows.map(r => keys.map(k => JSON.stringify(r[k] ?? '')).join(','))].join('\\n');
  const a = document.createElement('a');
  a.href = URL.createObjectURL(new Blob([csv], {{type: 'text/csv;charset=utf-8;'}}));
  a.download = filename; a.click();
}}
function exportLongCSV() {{ downloadCSV('miRBioGenAtlas_480_gene_study_summary.csv', ATLAS.long); }}
function exportFilteredVariantsCSV() {{ downloadCSV('miRBioGenAtlas_filtered_3D_variants.csv', currentFilteredVars); }}
function exportDicerMirnaCSV() {{ downloadCSV('miRBioGenAtlas_DICER1_mirnaseq_5p3p.csv', ATLAS.dicer_pts); }}

function copyCitationText(fmt) {{
  const plain = 'Gayam, P. K. R., Earny, V. A., Aranjani, J. M. & Mahammad, F. S. miRBioGenAtlas: Pan-cancer alteration landscape of the miRNA biogenesis machinery across 32 TCGA cancer studies (v2.0.2). Zenodo https://doi.org/10.5281/zenodo.24455067 (2026).';
  const bib = `@dataset{{gayam_2026_mirbiogenatlas,\\n  author    = {{Gayam, Prasanna Kumar Reddy and Earny, Venkat Abhiram and Aranjani, Jesil Mathew and Mahammad, Fayaz Shaik}},\\n  title     = {{{{miRBioGenAtlas: Pan-cancer alteration landscape of the miRNA biogenesis machinery across 32 TCGA cancer studies}}}},\\n  year      = {{2026}},\\n  publisher = {{Zenodo}},\\n  version   = {{2.0.2}},\\n  doi       = {{10.5281/zenodo.24455067}},\\n  url       = {{https://doi.org/10.5281/zenodo.24455067}}\\n}}`;
  const txt = fmt === 'bibtex' ? bib : plain;
  const btn = document.getElementById(fmt === 'bibtex' ? 'btn-copy-bib' : 'btn-copy-cite');
  const orig = btn.textContent;
  navigator.clipboard.writeText(txt).then(() => {{
    btn.textContent = 'Copied ✓';
    setTimeout(() => {{ btn.textContent = orig; }}, 1600);
  }});
}}

window.addEventListener('DOMContentLoaded', () => {{
  const selVar = document.getElementById('var-gene');
  const selLol = document.getElementById('lol-gene');
  const selPub = document.getElementById('pubbar-gene');
  const selGtex = document.getElementById('gtex-gene');
  const selApi = document.getElementById('api-gene-sel');
  const selHz = document.getElementById('hz-gene-sel');
  ATLAS.panel.forEach(p => {{
    const g = p.geneSymbol;
    selVar.insertAdjacentHTML('beforeend', `<option value="${{g}}">${{g}} (${{p.uniprotAccession}})</option>`);
    selLol.insertAdjacentHTML('beforeend', `<option value="${{g}}" ${{g==='DICER1'?'selected':''}}>${{g}} · ${{p.uniprotAccession}} (${{p.proteinLengthAa}} aa)</option>`);
    if (selPub) selPub.insertAdjacentHTML('beforeend', `<option value="${{g}}" ${{g==='DICER1'?'selected':''}}>${{g}} (${{p.uniprotAccession}})</option>`);
    selGtex.insertAdjacentHTML('beforeend', `<option value="${{g}}" ${{g==='LIN28B'?'selected':''}}>${{g}} (&tau; = ${{p.gtex_tau_tissue_specificity}})</option>`);
    if (selApi) selApi.insertAdjacentHTML('beforeend', `<option value="${{g}}" ${{g==='DICER1'?'selected':''}}>${{g}}.json</option>`);
    if (selHz) selHz.insertAdjacentHTML('beforeend', `<option value="${{g}}" ${{g==='DICER1'?'selected':''}}>${{g}} (${{p.cytoband}})</option>`);
  }});
  document.getElementById('sat-query').value = 'E1705K';
  const kmSel = document.getElementById('km-select');
  if (kmSel && ATLAS.surv_bench) {{
    ATLAS.surv_bench.forEach(s => {{
      const isDef = s.test_id === 'S6_LIN28AB_Oncofetal_Reactivation_Stratified_OS';
      const lbl = s.test_id.replace(/_Stratified_/g, ' · ').replace(/^S_MSK_IMPACT_/, 'MSK · ').replace(/_/g, ' ');
      kmSel.insertAdjacentHTML('beforeend', `<option value="${{s.test_id}}" ${{isDef ? 'selected' : ''}}>${{lbl}} (HR=${{Number(s.hazard_ratio_stratified).toFixed(2)}})</option>`);
    }});
  }}
  const pgxSel = document.getElementById('pgx-compound-sel');
  if (pgxSel && ATLAS.pgx_bench) {{
    ATLAS.pgx_bench.forEach(r => {{
      const isDef = r.benchmark_id === 'PGX_LIN28_SB505124';
      pgxSel.insertAdjacentHTML('beforeend', `<option value="${{r.benchmark_id}}" ${{isDef ? 'selected' : ''}}>${{r.compound}} · ${{r.biomarker_stratum.split('(')[0].trim()}} (${{Number(r.fold_ic50_ratio).toFixed(2)}}× IC50)</option>`);
    }});
  }}
  renderHeatmap();
  renderPathwayBurdenPlot();
  renderVariants();
  renderAllTables();
  renderMirBenchPlot();
  renderEnrichrAxesBars();
  renderKineticDecayPlot();
  renderTdmdZswim8Plot();
  renderHarmonizomeGraph();
  renderDicerStripPlot();
  renderClinvarRocPlot();
  renderMskPlot();
  renderGnomadScatterPlot();
  renderCptacDepmapPlot();
  renderSurvKmAndForestPlot();
  renderHrdBoxPlot();
  renderPediatricPlots();
  renderPgxBoxPlot('PGX_LIN28_SB505124');
  loadCustomCohortDemo(false);
  loadCustomMirnaDemo('dicer', false);
  loadOraPreset('let7', false);
  loadMtbPreset('wilms', true);
  renderGtexBars();
  renderFormulas();
  renderDatasetsCatalogue();
  renderApiSnippet();
  renderGlossaryCards();
  initUniversalTableSorting();
  initUniversalDynamicPlots();
  renderLollipopAndLoadSat();
  applyUrlState();
  window.addEventListener('hashchange', applyUrlState);
}});
</script>
</body>
</html>
"""
    out_html = DOCS_DIR / "index.html"
    out_html.write_text(html, encoding="utf-8")
    print(f"6. Built standalone interactive web explorer: {out_html.relative_to(REPO_ROOT)} ({out_html.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    build_web_explorer()
