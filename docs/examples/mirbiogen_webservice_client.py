#!/usr/bin/env python3
"""
miRBioGenAtlas (v2.0.2) — Modifiable Python Web-Services Client Template
========================================================================
Demonstrates programmatic HTTPS access to the CORS-open miRBioGenAtlas REST
JSON & GMT web services (zero external packages required; Python >= 3.9).

Usage:
    python3 mirbiogen_webservice_client.py
    python3 mirbiogen_webservice_client.py --gene DROSHA --codon 1147
"""

import argparse
import json
import urllib.request

BASE_URL = "https://siddugayam.github.io/miRBioGenAtlas/api/v2"


def fetch_json(endpoint: str) -> dict:
    """Retrieve and parse a JSON endpoint from the miRBioGenAtlas Web Service."""
    url = f"{BASE_URL}/{endpoint.lstrip('/')}"
    req = urllib.request.Request(url, headers={"Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=20) as resp:
        return json.loads(resp.read().decode("utf-8"))


def fetch_text(endpoint: str) -> str:
    """Retrieve a plain-text endpoint (such as the .GMT gene-set library)."""
    url = f"{BASE_URL}/{endpoint.lstrip('/')}"
    with urllib.request.urlopen(url, timeout=20) as resp:
        return resp.read().decode("utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description="Query miRBioGenAtlas v2 Web Services")
    parser.add_argument("--gene", default="DICER1", help="Gene symbol in the 15-gene panel (default: DICER1)")
    parser.add_argument("--codon", type=int, default=1705, help="1-based canonical codon position (default: 1705)")
    args = parser.parse_args()

    # 1. Service directory & version check
    manifest = fetch_json("index.json")
    print(f"[1] Connected to {manifest.get('resource', 'miRBioGenAtlas')} ({manifest.get('version', 'v2.0.2')})")

    # 2. Gene-specific 3D structural, ClinVar & residue biophysical profile
    gene_sym = args.gene.strip().upper()
    gene_payload = fetch_json(f"genes/{gene_sym}.json")
    cols = gene_payload["residue_track_columns"]
    codon_map = {row[0]: dict(zip(cols, row)) for row in gene_payload["residue_track"]}
    res = codon_map.get(args.codon)
    print(f"[2] {gene_sym} metadata: UniProt={gene_payload['metadata']['uniprotId']}, "
          f"ClinVar P/LP={len(gene_payload['clinvar_pathogenic_or_likely_pathogenic'])} variants")
    if res:
        print(f"    Codon {args.codon} ({res['wtAA']}): PDB={res['pdbComplexId'] or 'AFDB'}, "
              f"ActivePocket<=6A={bool(res['is3dPocket_le6A'])}, "
              f"mean_AlphaMissense={res['mean_alphamissense']}, "
              f"mean_ESM_IF1_3D={res['mean_esm_if1_3d_llr']}")

    # 3. Kinetic metabolic-labeling mRNA half-life (t1/2) & ZSWIM8 TDMD service
    kin = fetch_json("kinetic_decay_and_tdmd.json")
    n_hl = len(kin.get("mrna_halflife_decay_benchmarks", []))
    n_td = len(kin.get("zswim8_tdmd_benchmarks", []))
    print(f"[3] Kinetic & TDMD service: {n_hl} mRNA half-life benchmarks, {n_td} ZSWIM8 TDMD benchmarks")
    if kin.get("zswim8_tdmd_benchmarks"):
        top_tdmd = kin["zswim8_tdmd_benchmarks"][0]
        print(f"    Top TDMD pair: {top_tdmd['trigger_RNA']} -> {top_tdmd['guide_miRNA']} "
              f"(Delta log2={top_tdmd['guide_depletion_shift_log2']}, p={top_tdmd['deconfounded_corr_p']})")

    # 4. Gene-set library (.GMT) for downstream GSEA / ORA pipelines
    gmt_lines = [ln for ln in fetch_text("miRBioGenAtlas_gene_sets.gmt").splitlines() if ln.strip()]
    print(f"[4] Retrieved {len(gmt_lines)} curated miRNA biogenesis, 5p/3p & TDMD gene sets (.GMT)")


if __name__ == "__main__":
    main()
