#!/usr/bin/env python3
"""Integrity, schema, and portability tests for miRBioGenAtlas."""

import csv
import gzip
import hashlib
import json
import pathlib
import re
import subprocess
import sys
import unittest

REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"


class TestMiRBioGenAtlasIntegrity(unittest.TestCase):
    def test_01_snapshot_manifest_sha256_all_archives(self):
        manifest_path = DATA_DIR / "raw_snapshot" / "snapshot_manifest.json"
        self.assertTrue(manifest_path.exists())
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        self.assertGreaterEqual(len(manifest["files"]), 47)
        for item in manifest["files"]:
            fp = REPO_ROOT / item["path"]
            self.assertTrue(fp.exists(), f"Missing snapshot: {item['path']}")
            digest = hashlib.sha256(fp.read_bytes()).hexdigest()
            self.assertEqual(digest, item["sha256"], f"SHA-256 mismatch for {item['path']}")

    def test_02_core_table_dimensions_and_union_identity(self):
        with gzip.open(DATA_DIR / "tcga_pancan_miRNA_biogenesis_sample_level_alterations.csv.gz", "rt", encoding="utf-8") as f:
            n_sl = sum(1 for _ in csv.DictReader(f))
        self.assertEqual(n_sl, 152925)

        with gzip.open(DATA_DIR / "miRNA_biogenesis_saturation_mutagenesis_213940_atlas.csv.gz", "rt", encoding="utf-8") as f:
            n_sat = sum(1 for _ in csv.DictReader(f))
        self.assertEqual(n_sat, 213940)

        with open(DATA_DIR / "tcga_pancan_miRNA_biogenesis_patient_level_burden.csv", "r", encoding="utf-8") as f:
            pb_rows = list(csv.DictReader(f))
        self.assertEqual(len(pb_rows), 10195)
        self.assertIn("osMonths", pb_rows[0])
        self.assertIn("hrdScore", pb_rows[0])
        self.assertIn("mirnaome_pc1_score", pb_rows[0])

        with open(DATA_DIR / "tcga_pancan_miRNA_biogenesis_alteration_freqs_long_FINAL.csv", "r", encoding="utf-8") as f:
            long_rows = list(csv.DictReader(f))
        self.assertEqual(len(long_rows), 480)
        for r in long_rows:
            self.assertEqual(
                int(r["any_alter_n"]),
                int(r["mut_only_n"]) + int(r["cna_only_n"]) + int(r["mut_and_cna_n"]),
            )

    def test_03_cbioportal_20_spotchecks_exact_zero_discrepancy(self):
        with open(DATA_DIR / "validation_20_cbioportal_spotchecks.csv", "r", encoding="utf-8") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), 20)
        for r in rows:
            self.assertAlmostEqual(float(r["abs_freq_discrepancy"]), 0.0, places=4)
            self.assertIn(str(r["union_identity_holds"]).strip().lower(), ("1", "true"))

    def test_04_clinvar_roc_auc_and_multivariable_cox_benchmarks(self):
        with open(DATA_DIR / "validation_clinvar_roc_auc_benchmarks.csv", "r", encoding="utf-8") as f:
            roc_rows = list(csv.DictReader(f))
        am_all = [
            r for r in roc_rows
            if r["benchmark_subset"] == "ClinVar_All15_Missense_AllStars" and r["predictor"] == "AlphaMissense"
        ]
        self.assertEqual(len(am_all), 1)
        self.assertGreater(float(am_all[0]["roc_auc"]), 0.97)

        with open(DATA_DIR / "validation_clinical_survival_benchmarks.csv", "r", encoding="utf-8") as f:
            surv_rows = list(csv.DictReader(f))
        self.assertGreaterEqual(len(surv_rows), 12)
        self.assertIn("multivar_cox_hr", surv_rows[0])
        lin28_row = [r for r in surv_rows if r["test_id"] == "S6_LIN28AB_Oncofetal_Reactivation_Stratified_OS"][0]
        self.assertGreater(float(lin28_row["multivar_cox_hr"]), 1.2)

    def test_05_no_hardcoded_paths_or_workstation_identifiers(self):
        hw_pat = re.compile(r"\b(a4000|rtx|beerus|nvidia|gpu_a4000|gpu_mirnaome|gpu_full662|v21)\b", re.I)
        path_pat = re.compile(r"(?<![A-Za-z0-9_.])/(?:Users|home)/[A-Za-z0-9_.-]+")
        for p in REPO_ROOT.rglob("*"):
            if ".git" in p.parts or "__pycache__" in p.parts:
                continue
            self.assertIsNone(hw_pat.search(p.name), f"Hardware-specific filename: {p.name}")

        for csv_path in DATA_DIR.glob("*.csv"):
            with open(csv_path, "r", encoding="utf-8") as f:
                header = f.readline()
            self.assertIsNone(hw_pat.search(header), f"Hardware-specific column in {csv_path.name}")

        check_files = (
            list((REPO_ROOT / "scripts").glob("*.py"))
            + [
                REPO_ROOT / "notebooks" / "notebook.ipynb",
                REPO_ROOT / "miRBioGenAtlas_figures.R",
                REPO_ROOT / "README.md",
                REPO_ROOT / "DATA_DICTIONARY.md",
                REPO_ROOT / ".zenodo.json",
                REPO_ROOT / "CITATION.cff",
                REPO_ROOT / "requirements.txt",
                DATA_DIR / "plm_inference_provenance.json",
            ]
        )
        for fp in check_files:
            txt = fp.read_text(encoding="utf-8")
            txt_no_urls = re.sub(r"https?://\S+", "", txt)
            self.assertIsNone(path_pat.search(txt_no_urls), f"Hard-coded local path in {fp.name}")
            self.assertIsNone(hw_pat.search(txt), f"Workstation-specific term in {fp.name}")

    def test_06_web_explorer_saturation_and_3d_chunks_present(self):
        idx = REPO_ROOT / "docs" / "index.html"
        self.assertTrue(idx.exists())
        self.assertGreater(idx.stat().st_size, 500_000)
        self.assertTrue((REPO_ROOT / "docs" / "vendor" / "3Dmol-min.js").exists())
        sat_js = list((REPO_ROOT / "docs" / "sat").glob("*.js"))
        self.assertEqual(len(sat_js), 15)
        struct_js = list((REPO_ROOT / "docs" / "struct3d").glob("*.js"))
        self.assertEqual(len(struct_js), 15)

    def test_07_cli_variant_query_utility(self):
        res = subprocess.run(
            [sys.executable, str(REPO_ROOT / "scripts" / "query_variant.py"), "DICER1", "E1705K", "--json"],
            capture_output=True,
            text=True,
            check=True,
        )
        payload = json.loads(res.stdout)
        self.assertEqual(payload["geneSymbol"], "DICER1")
        self.assertEqual(payload["variant"], "p.E1705K")
        self.assertGreater(payload["tcgaPanCanSomaticCount_N10195"], 0)
        self.assertGreater(payload["alphamissenseScore"], 0.9)

    def test_08_pediatric_and_pharmacogenomic_benchmarks(self):
        with open(DATA_DIR / "pediatric_oncogenomic_6cohorts_summary.csv", "r", encoding="utf-8") as f:
            ped_c = list(csv.DictReader(f))
        self.assertEqual(len(ped_c), 6)
        self.assertEqual(sum(int(r["n_sequenced"]) for r in ped_c), 3511)

        with open(DATA_DIR / "pediatric_microprocessor_and_dicer1_3d_variants.csv", "r", encoding="utf-8") as f:
            ped_v = list(csv.DictReader(f))
        drosha_hit = [r for r in ped_v if r["geneSymbol"] == "DROSHA" and r["proteinChange"] == "E1147K"][0]
        self.assertEqual(drosha_hit["mechanismClass"], "Fold_Preserving_Catalytic_or_Interface")
        self.assertGreater(float(drosha_hit["esm_if1_3d_dlogp"]), -1.5)

        with open(DATA_DIR / "validation_gdsc_ccle_pharmacogenomic_benchmarks.csv", "r", encoding="utf-8") as f:
            pgx = list(csv.DictReader(f))
        self.assertGreaterEqual(len(pgx), 18)
        ctrl = [r for r in pgx if r["benchmark_id"] == "PGX_CTRL_TP53_Mut_vs_WT"][0]
        self.assertGreater(float(ctrl["fold_ic50_ratio"]), 5.0)
        self.assertLess(float(ctrl["lineage_adj_p_value"]), 1e-15)

    def test_09_standalone_cohort_mirna_and_ora_profiler(self):
        sys.path.insert(0, str(REPO_ROOT / "scripts"))
        import standalone_profiler as sp

        demo_cohort = [
            {"sampleId": "S1", "geneSymbol": "AGO2", "gistic2": "1", "nonsynMut": "0", "tmb": "2.1"},
            {"sampleId": "S2", "geneSymbol": "AGO1", "gistic2": "-2", "nonsynMut": "0", "tmb": "3.0"},
            {"sampleId": "S2", "geneSymbol": "AGO3", "gistic2": "-2", "nonsynMut": "0", "tmb": "3.0"},
            {"sampleId": "S2", "geneSymbol": "AGO4", "gistic2": "-2", "nonsynMut": "0", "tmb": "3.0"},
            {"sampleId": "S3", "geneSymbol": "DICER1", "gistic2": "0", "nonsynMut": "1", "tmb": "48.0"},
        ]
        dec = sp.deconfound_cohort_rows(demo_cohort)
        self.assertEqual(dec["n_samples"], 3)
        self.assertAlmostEqual(dec["core10_broad_pct"], 100.0, places=1)
        self.assertAlmostEqual(dec["core10_strict_pct"], 66.67, places=1)
        self.assertEqual(dec["syntenic_duplicate_calls_collapsed"], 2)
        self.assertEqual(dec["shallow_arm_cna_calls_filtered"], 1)

        mir_txt = "\n".join([
            "miRNA_ID\tDICER1_IIIb_Sample\tWT_Control_Sample",
            "hsa-let-7a-5p\t8\t2400",
            "hsa-let-7a-3p\t45\t60",
            "hsa-mir-200c-5p\t5\t35",
            "hsa-mir-200c-3p\t520\t540",
            "hsa-mir-21-5p\t90\t4200",
            "hsa-mir-21-3p\t110\t120",
            "hsa-mir-451a\t320\t310",
            "hsa-mir-144-5p\t14\t15",
        ])
        m_res = sp.score_mirna_matrix_text(mir_txt)
        self.assertEqual(len(m_res), 2)
        self.assertLess(m_res[0]["duplex_5p_3p_log2"], -1.0)
        self.assertEqual(m_res[0]["enzymatic_interpretation"], "DICER1_RNaseIIIb_5p_Cleavage_Defect")
        self.assertGreater(m_res[1]["duplex_5p_3p_log2"], 0.4)

        ora = sp.run_standalone_ora(["HMGA2", "IGF2BP1", "IGF2BP2", "IGF2BP3", "LIN28B", "MYCN"])
        self.assertTrue(len(ora) >= 10)
        self.assertEqual(ora[0]["gene_set"], "miRBioGenAtlas_5p_Let7_Oncofetal_Targets")
        self.assertLess(ora[0]["fdr_bh"], 1e-10)


if __name__ == "__main__":
    unittest.main()
