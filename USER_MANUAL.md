# miRBioGenAtlas (`v2.0.2`): User Manual (ArchWiki Reference Edition)

> **Portal:** https://siddugayam.github.io/miRBioGenAtlas/  
> **Web Manual:** https://siddugayam.github.io/miRBioGenAtlas/manual.html  
> **Frozen Archive DOI:** https://doi.org/10.5281/zenodo.24455067  
> **License:** Code `MIT` / Data & Figures `CC BY 4.0`

This manual follows the **ArchWiki technical reference standard** combined with **Diataxis task recipes** and **Unix `man(1)` CLI synopses**. Every figure below is a direct `1440 x 940` live screen grab of `miRBioGenAtlas (v2.0.2)`.

## Contents

1. [Overview and Architecture](#overview)
2. [Installation and Deterministic Offline Rebuild](#installation)
3. [Dynamic Plot Engine, HUD Controls and Keyboard Shortcuts](#interactive-plots)
4. [3D Structural Explorer, DMS Matrix and Clinical .VCF Triage](#structural-explorer)
5. [Pan-Cancer Cohort Deconfounding and Syntenic Burden](#pancancer-deconfounding)
6. [Small-RNA Cleavage (5p:3p), Kinetic mRNA Half-Life and ZSWIM8 TDMD](#small-rna-kinetics-tdmd)
7. [Clinical Survival, HRD Scar and Preclinical Multi-Omics Explorer](#clinical-survival-mtb)
8. [Command-Line Interface Reference (man Style)](#cli-reference)
9. [Input File Schemas and Static REST JSON/GMT API (v2)](#schemas-and-api)
10. [Troubleshooting, Common Pitfalls and Citation](#troubleshooting)

---

<a id="overview"></a>

## 1. Overview and Architecture

**miRBioGenAtlas (`v2.0.2`)** is a deterministic, zero-backend structural, genomic, kinetic, and clinical reference for the **15 canonical human microRNA (miRNA) biogenesis and regulatory proteins** across **24,651 sequenced human tumours** (`10,195` TCGA PanCancer Atlas primary tumours, `10,945` prospective Memorial Sloan Kettering `MSK-IMPACT` clinical tumours, and `3,511` childhood tumours across 6 pediatric cohorts). Every browser view, vector graphic, statistical test, and command-line query runs locally without server round-trips or external data transmission.

### 1.1 Multi-Modal Reference Denominators

| Analytical Layer | Cohort / Source | Frozen Sample or Feature Size | Primary Key / Coordinate Standard |
| :--- | :--- | :--- | :--- |
| Adult primary pan-cancer genomics | TCGA PanCancer Atlas (32 studies) | `N = 10,195` (`WES` $\cap$ `GISTIC2`) | `TCGA-XX-XXXX-01` (`152,925` gene-sample rows) |
| Prospective clinical replication | MSK-IMPACT (`msk_impact_2017`) | `N = 10,945` tumours | Somatic truncating, 3D pocket, focal CNA |
| Pediatric solid & brain cohorts | TARGET (`WT`, `NBL`, `OS`, `RT`) + `PBTA` | `N = 3,511` childhood tumours | Microprocessor (`DROSHA`/`DGCR8`) & `DICER1` |
| Proteome-scale 3D saturation DMS | `ESM-2 3B` + `ESM-1v` + `ESM-IF1` + `AlphaMissense` | `213,940` single-AA variants (`11,260` codons) | Canonical MANE Select (`GRCh38` & `GRCh37`) |
| Experimental structural complexes | RCSB PDB Cryo-EM & X-ray | `16` human macromolecular structures | Heavy-atom RNA/DNA/ion pocket $\le 6.0\text{ \AA}$ |
| Clinical germline/somatic assertions | NCBI ClinVar + gnomAD `v4` | `16,569` ClinVar (`612` missense ROC controls) | `ROC-AUC = 0.9784` (`ClinGen SVI` LR+ calibrated) |
| Mature small-RNA cleavage (`5p:3p`) | TCGA batch-corrected `miRNA-seq` | `N = 9,578` tumours $\times$ `192` duplexes | Within-hairpin $\log_2((\text{5p}+1)/(\text{3p}+1))$ |
| Kinetic mRNA half-life ($t_{1/2}$) & `ZSWIM8` TDMD | Saluki 4sU metabolic labeling + TargetScan `v8.0` | `N = 9,353` dual `miRNA` $\cap$ `mRNA` tumours | `21,324` calibrated human mRNA half-lives (hours) |
| Proteomics, CRISPR & Pharmacogenomics | `CPTAC` (`1,002`), `DepMap` (`1,208`), `GDSC/CCLE` | `266` oncology drugs (`224,202` IC50 curves) | Lineage-deconfounded $\ln(\text{IC}_{50})$ residuals |

### 1.2 The 15-Gene Panel and Syntenic Locus Architecture

The atlas partitions its 15 proteins into nested functional tiers so that broad cancer genes (`TP53`) and tandem chromosomal clusters never distort core miRNA processing burden:

* **Core-10 Biogenesis Machinery:** Nuclear Microprocessor (`DROSHA`, `DGCR8`), nuclear export (`XPO5`), cytoplasmic Dicer-TRBP-PACT dicing complex (`DICER1`, `TARBP2`, `PRKRA`), and Argonaute effector clade (`AGO1`, `AGO2`, `AGO3`, `AGO4`).
* **Extended-12 (+ Let-7 Terminal Uridylylation Switch):** Adds oncofetal RNA-binding proteins `LIN28A` (`1p36.11`) and `LIN28B` (`6q16.3`).
* **Panel-14 (+ Pri-miRNA Transcriptional Modulators):** Adds R-SMAD/Co-SMAD factors `SMAD2` and `SMAD4` (`18q21.1`).
* **15th Mechanistic Benchmark Control:** `TP53` (`17p13.1`), tracked in parallel as a somatic benchmark and excluded from pathway-level burden totals (`Core-10`, `Extended-12`, `Panel-14`) so *TP53* prevalence (~37% pan-cancer) does not mask genuine miRNA-machinery alterations.

> **Warning:** Three loci exhibit recurrent chromosomal synteny or arm-level passenger aneuploidy: tandem `1p34.3` (`AGO1`/`AGO3`/`AGO4` within `330 kb`), tandem `18q21.1` (`SMAD2`/`SMAD4`), and `8q24.3` (`AGO2` co-amplified with *MYC* on chr8q). Always report **Synteny-Collapsed Strict Burden** (`GISTIC2` $|\text{CNA}| = 2$ or coding mutation) rather than naive gene sums or broad `GISTIC2 != 0` frequencies.

![Omni-Search Bar, Dataset Stat Ribbon, and Interactive Codon Lollipop Track](docs/assets/manual/01_omnisearch_and_lollipop_track.png)
*Figure 1. Top navigation header, Omni-Search bar (`Cmd+K` / `/`), preset action chips, and `DICER1` multi-track lollipop map showing 3D active-pocket codons (`<= 6.0 A` from dsRNA or catalytic `Mg2+`), UniProt domain capsules, and residue-level `AlphaMissense` constraint.*

---

<a id="installation"></a>

## 2. Installation and Deterministic Offline Rebuild

### 2.1 System Requirements

* **Web Explorer (`docs/index.html`):** Any modern Chromium, Firefox, or Safari browser with WebGL enabled (`3Dmol.js` and `KaTeX` are bundled offline under `docs/vendor/`).
* **Offline Build & CLI Suite (`scripts/`):** `Python >= 3.9` using **only the Python standard library** (`argparse`, `bisect`, `csv`, `gzip`, `hashlib`, `json`, `math`, `pathlib`, `re`, `unittest`). Zero `pip` or `conda` packages are required for rebuilding tables, running CLI tools, or executing unit tests.
* **Optional Publication Vector Figures (`miRBioGenAtlas_figures.R`):** `R >= 4.2` with `ggplot2`, `patchwork`, `dplyr`, and `scales`.

### 2.2 Rebuilding From Frozen SHA-256 Snapshots

Clone or unpack the repository and execute the three deterministic build stages from the repository root:

```bash
# 1. Verify 48 frozen raw archives (SHA-256) and rebuild core v2 tables (~6 s)
python3 scripts/build_mirbiogen_v2_dataset.py

# 2. Build Saluki metabolic-labeling mRNA half-life (t1/2) & ZSWIM8 TDMD layers (~2 s)
python3 scripts/build_kinetic_halflife_and_tdmd_layers.py

# 3. Compile standalone HTML explorer (docs/index.html) and 20 REST JSON/GMT endpoints (~2 s)
python3 scripts/build_web_explorer.py

# 4. Regenerate this ArchWiki user manual (USER_MANUAL.md + docs/manual.html)
python3 scripts/build_user_manual.py
```

### 2.3 Verification Test Suite

Run the 10-test integrity suite (`tests/test_atlas_integrity.py`) to verify SHA-256 manifest hashes, exact sample denominators (`N = 10,195` TCGA; `N = 10,945` MSK; `213,940` 3D variants), syntenic locus collapsing, kinetic half-life deconfounding, and single-hairpin TDMD paralogue merging:

```bash
python3 -W default -m unittest discover -s tests -v
```

### 2.4 Serving the Web Portal Locally

> **Note:** Opening `docs/index.html` directly via `file://` renders the initial `DICER1` scene and all pan-cancer/small-RNA/clinical plots, but browser CORS rules block lazy `fetch()` requests for per-gene saturation shards (`docs/sat_shards/*.json`) over `file://`. Serve `docs/` over `localhost` for full multi-gene 3D & DMS shard loading:

```bash
python3 -m http.server 8000 --directory docs
# Open http://localhost:8000/ in your browser
```

### 2.5 Running via Cross-OS Container (Docker or Podman)

A self-contained `Dockerfile` (`python:3.12-slim`) is provided at the repository root so the web server and command-line profilers run on Linux, macOS, or Windows without installing local dependencies:

```bash
docker build -t mirbiogenatlas:2.0.2 .
docker run --rm -p 8000:8000 mirbiogenatlas:2.0.2
# Or execute any CLI command directly inside the container:
docker run --rm mirbiogenatlas:2.0.2 python3 scripts/query_variant.py chr8:140544242:C>T
```

---

<a id="interactive-plots"></a>

## 3. Dynamic Plot Engine, HUD Controls and Keyboard Shortcuts

Every `.SVG` plot across all five portal workspaces is wired into a client-side **Universal Dynamic Plot Engine** with zero-latency floating HUD tooltips (`#dyn-plot-tip`), interactive coordinate zoom/pan, live parameter recalculation, and publication vector/raster export.

### 3.1 Keyboard, Pointer, and Plot HUD Reference

| Input / Control | Context | Action |
| :--- | :--- | :--- |
| `Cmd + K` (macOS) or `/` | Anywhere in portal | Focus the top Omni-Search bar (`Gene`, `HGVSp`, `cDNA`, `VCF`, `rsID`, or equation ID) |
| `Left` / `Right` arrows (`<` / `>`) | Explorer Codon Stepper | Step residue-by-residue along the canonical protein sequence in 3D |
| `Hover` over any glyph/bar/curve | All 17+ `.SVG` plots | Display instant dark HUD tooltip (`#dyn-plot-tip`) with exact metrics & *p*-values |
| `Shift + Scroll` (wheel/trackpad) | Any `.SVG` plot canvas | Smooth `viewBox` zoom centred on the current cursor coordinate (`1x` to `8x`) |
| `Click + Drag` | Zoomed `.SVG` plot | Pan viewport across dense variant clusters or multi-cohort axes |
| `Double-Click` or HUD `1:1` | Any `.SVG` plot | Reset `viewBox` zoom and pan to exact `1:1` bounds |
| HUD `+` / `-` | Top-right `.plot-hud-bar` | Stepwise zoom in (`1.28x`) or zoom out on the active plot |
| HUD `PNG` | Top-right `.plot-hud-bar` | Rasterise current SVG state to crisp **2x Retina `.PNG`** with white background |
| HUD `SVG` | Top-right `.plot-hud-bar` | Download editable vector `.SVG` preserving current slider/axis state |
| HUD `Expand` (`⤢`) | Top-right `.plot-hud-bar` | Open plot in full-screen high-contrast inspection lightbox (`Esc` to close) |

### 3.2 Live Per-Plot Parameter Controls

In addition to universal zoom/pan, six analytical plots provide **live mathematical recalculation bars** (`.dyn-ctrl-strip`) directly above the canvas:

1. **Observed TCGA Variants (`#tcga-plm-if1-plot`):** Switch X-axis across `ESM-2 (3B)`, `ESM-1v`, `AlphaMissense`, or `3D Pocket Distance (A)`; drag `ESM-IF1 Fold Cutoff` and `Seq Constraint Cutoff` sliders to recompute quadrant counts live; click any variant circle to load its 3D side-chain rotamer.
2. **Pan-Cancer Pathway Burden (`#pc-burden-plot`):** Sort 32 TCGA cohorts dynamically by `Core-10 Strict %`, `Extended-12 %`, `Panel-14 %`, `Arm-Level CNA Inflation Delta`, or `Cohort Sample Size (N)`, and toggle individual burden layers or `Exclude N < 100`.
3. **Kinetic mRNA Half-Life Decay (`#kinetic-hl-svg`):** Toggle `Lineage + cis-CNA Deconfounded (Eq. F20)`, `cis-CNA Adjusted Only`, or `Raw Unadjusted`, drag the **Simulated miRNA Dose (`0.5x` to `2.5x`)** slider to project effective half-life $t_{1/2}$ shifts, and switch Panel B between `Conserved Seed Sites` and `3'UTR Length (nt)`.
4. **`ZSWIM8` TDMD Surveillance (`#tdmd-zswim8-svg`):** Switch between `Guide : Passenger* Depletion Shift (Delta log2)` and `Absolute Median Guide/Passenger Ratio`, and toggle `10q22.2 ZSWIM8-Loss Rescue Diamonds`.
5. **ClinVar ROC Calibration (`#clinvar-roc-plot`):** Select any predictor (`AlphaMissense`, `ESM-2`, `ESM-1v`, `-ESM-IF1`) and scrub the live `Operating Cutoff` slider to read empirical `Sensitivity`, `Specificity`, `LR+`, and `ClinGen SVI` evidence tier (`PP3_Strong` vs `PP3_Moderate` vs `BP4`).
6. **Kaplan-Meier & Multivariable Cox (`#surv-km-forest-plot`) + HRD Scar (`#hrd-gistic-plot`):** Move pointer across the KM canvas (or drag `Time Cursor`) to read exact `S(t)` and `Delta Survival(t)` at any month `6m..120m`; click any Cox forest row (`S1`..`MSK`) to load its KM curve; adjust the clinical `HRD Scar Cutoff` slider (`10..65`, default `>= 42`) to recompute `% HRD-Positive` across `AGO2` GISTIC2 states.

![Observed TCGA Somatic Coding Variants Dynamic Scatter With Live Threshold Sliders and Floating HUD](docs/assets/manual/03_tcga_dynamic_scatter_hud.png)
*Figure 2. Dynamic multi-axis scatter (`#exp-tcga`) contrasting `ESM-2` evolutionary sequence constraint against `ESM-IF1` 3D inverse-folding stability (`Delta log P`), showing live cutoff sliders, quadrant counts, top-right HUD export bar, and instant hover readout on `DICER1 E1705K`.*

---

<a id="structural-explorer"></a>

## 4. 3D Structural Explorer, DMS Matrix and Clinical .VCF Triage

### 4.1 Inspecting 3D Mutant Side-Chain Rotamers and Biophysical Regimes

1. Open the **Explorer** tab and type a variant in any standard nomenclature into the Omni-Search box (for example `DICER1 E1705K`, `DROSHA c.3439G>A`, `chr14:95094139:C>T`, or `rs121909225`), or click any lollipop stem / UniProt domain capsule.
2. In the dark WebGL viewport (`3Dmol.js`), toggle:
   * `Overlay: WT + Mutant` vs `Experimental PDB` (superimposing human Cryo-EM/X-ray structures such as `7XW2` for `DICER1` or `6V5B` for `DROSHA-DGCR8` when the residue is resolved).
   * `Color: pLDDT`, `Color: Domains`, `Color: AlphaMissense`, or `Color: Active Pocket`.
   * `8A Focus` (centres camera on the `8.0 A` heavy-atom neighbourhood shell), `Surface` (renders translucent Van der Waals pocket volume), `2D Map` (interactive `<= 24 A` $C_\alpha$ contact matrix), and `PDB` (exports mutant atomic coordinates).
3. Read the right-hand **Scorecard** to distinguish the three mechanistic missense regimes (Eq. `F11`-`F15`):
   * **Fold-Preserving Catalytic / Interface (`AlphaMissense >= 0.564` or `ESM-2 <= -5.0`, with `ESM-IF1 > -1.5`):** Retains global 3D scaffold while abolishing `Mg2+` catalysis or dsRNA recognition (classic RNase IIIb hotspot mechanism: `DICER1 E1705K/D1709N/D1810Y`, `DROSHA E1147K`).
   * **Thermodynamic Core-Unfolding (`ESM-IF1 <= -1.5` or steric clash `< 2.4 A`):** Destabilises hydrophobic core packing, mimicking haploinsufficient loss of protein dosage.
   * **Tolerated / Passenger (`AlphaMissense < 0.34` and `ESM-2 > -5.0`):** Evolutionarily and structurally neutral (`BP4`).

![3D WebGL Mutant Rotamer Pocket, 2D Contact Map, and ClinGen ACMG Scorecard](docs/assets/manual/02_3d_rotamer_and_acmg_scorecard.png)
*Figure 3. Interactive 3D atomic workbench (`DICER1 E1705K`, RNase IIIb catalytic metal-binding pocket, `1.89 A` from `Mg2+` in Cryo-EM `7XW2`), showing the 2D $C_\alpha$ contact map overlay, `ClinGen SVI` `PP3_Strong+PM1 (+6 pts)` badge, 19-AA substitution strip, and 5-axis biophysical impact radar.*

### 4.2 2D Deep Mutational Scanning (DMS) Landscape

Click **2D DMS Landscape** below the 3D workbench to view the `20 amino acids x sliding sequence window` saturation matrix across any of the `11,260` canonical codons (`213,940` substitutions). Switch the colour metric across `AlphaMissense Pathogenicity`, `ESM-IF1 3D Fold Delta log P`, or `ESM-2 (3B) Evolutionary Delta l`. Clicking any matrix cell immediately models that mutant side chain in the 3D stage above.

### 4.3 Clinical `.VCF` Batch Triage and Two-Hit *DICER1* Syndrome Detection

1. Click **`.VCF Variant Triage`** (`#exp-batch`) and drag-and-drop an uncompressed `.vcf` file (`VCFv4.1`/`v4.2`) or paste `GRCh38` / `GRCh37` (`hg19`) genomic coordinates, `HGVSc`, or `HGVSp` calls.
2. The client-side MANE Select exon coordinate mapper automatically detects genome build (`GRCh38` vs `GRCh37`), handles reverse-strand complementation (`DICER1`, `DROSHA`, `AGO2`, `SMAD2`), translates codons, and assigns empirically calibrated **ClinGen SVI ACMG/AMP Bayesian points** (Eq. `F17`, calibrated on `612` ClinVar benchmark controls):
   * `PVS1_LoF (+8 pts)` for nonsense / frameshift / canonical splice loss-of-function calls in LoF-intolerant biogenesis genes.
   * `PP3_Strong (+4 pts)` when `AlphaMissense >= 0.86` (`LR+ = 21.8`), `PP3_Moderate (+2 pts)` for `0.80 - 0.86` (`LR+ = 4.8`), `+PM1 (+2 pts)` for experimental 3D active-pocket coordinates (`<= 6.0 A` from RNA/metal without benign ClinVar conflict), `BP4_Moderate (-2 pts)` for `0.15 - 0.34`, and `BP4_Strong (-4 pts)` for `< 0.15`.
3. **Biallelic Two-Hit *DICER1* Alert:** Whenever a sample carries a truncating first hit (`PVS1_LoF`) together with a fold-preserving RNase IIIb/IIIa catalytic missense hotspot (`E1705`, `D1709`, `G1809`, `D1810`, `E1813`, `S1344`), the triage engine raises a clinical **Two-Hit *DICER1* Tumour Syndrome** alert banner.
4. Click **`Export .ipynb`** to generate a self-contained Jupyter verification notebook pre-populated with your triaged variants, or **`Local ORA (.VCF)`** to test pathway enrichment offline.

![Batch VCF Clinical Triage and Two-Hit DICER1 Tumour Syndrome Alert](docs/assets/manual/04_vcf_clingen_acmg_twohit_triage.png)
*Figure 4. Client-side `GRCh38`/`GRCh37` `.VCF` triage workspace demonstrating compound `DICER1 Q84*` (`PVS1_LoF +8`) + `DICER1 E1705K` (`PP3_Strong+PM1 +6`) Two-Hit syndrome detection.*

---

<a id="pancancer-deconfounding"></a>

## 5. Pan-Cancer Cohort Deconfounding and Syntenic Burden

### 5.1 Arm-Level CNA Inflation and Hypermutator Stratification

Naive pan-cancer summaries that count low-level `GISTIC2 = +-1` calls or sum tandem paralogues inflate apparent miRNA biogenesis alteration prevalence to **76.4%** pan-cancer (`Core-10 Broad`). Applying strict focal CNA (`GISTIC2 = +-2`) + coding somatic mutation criteria reduces true **Synteny-Aware Core-10 Strict Burden** to **20.87%** (`2,128 / 10,195` TCGA tumours; **18.08%** non-hypermutated), exposing massive arm-level passenger inflation at `8q24.3` (`AGO2` co-gained with *MYC* in `OV`, `UCS`, `BRCA`, `LIHC`) and `20q` (`XPO5` in `COADREAD`).

### 5.2 Exploring the 32-Cohort Matrix and Dumbbell Ranking

1. Open **Pan-Cancer** (`#tab-heatmap`):
   * **Cohort x Gene Matrix (`#pc-matrix`):** Switch metric modes between `Strict Focal +-2 + Coding Mut` (default), `Coding Somatic Mutation Only`, `Non-Hypermutated Strict`, and `Broad GISTIC2 != 0 (Inflated Comparison)`.
   * **32-Study Pathway Burden (`#pc-ranking`):** Compare `Core-10`, `Extended-12`, `Panel-14`, and hollow `Broad CNA` inflation lollipops side by side; use `Live Ranking & Layers` to sort by inflation delta or exclude small studies (`N < 100`).
   * **Co-Occurrence & Exclusivity (`#pc-codes`):** Inspect exact Fisher/BH-FDR co-alteration odds ratios, distinguishing true biological mutual exclusivity from tandem `1p34.3` (`AGO1/3/4`) and `18q21.1` (`SMAD2/4`) chromosomal co-deletion.

### 5.3 Deconfounding Your Own Cohort (`#pc-custom`)

Switch to **Deconfound Custom Cohort (`#pc-custom`)** (or run `python3 scripts/standalone_profiler.py deconfound --input cohort.tsv`) to upload any cBioPortal, GISTIC2, or institutional sample-by-gene table. The engine removes `GISTIC2 = +-1` shallow arm noise, flags `TMB >= 10 mut/Mb` hypermutator passenger calls, collapses syntenic `1p34.3` and `18q21.1` double-counting, and exports patient-level deconfounded flags as `.CSV` or `.SVG`.

![32-Cohort Synteny-Aware Pathway Burden vs Arm-Level CNA Inflation](docs/assets/manual/05_pancancer_synteny_pathway_burden.png)
*Figure 5. Interactive 32-cohort synteny-aware pathway burden plot (`#pc-ranking`) contrasting strict `Core-10` (crimson), `Extended-12` (amber), and `Panel-14` (blue) patient frequencies against broad `GISTIC2 != 0` arm-level passenger inflation (hollow grey circles).*

---

<a id="small-rna-kinetics-tdmd"></a>

## 6. Small-RNA Cleavage (5p:3p), Kinetic mRNA Half-Life and ZSWIM8 TDMD

### 6.1 Within-Hairpin `5p:3p` Strand Ratio vs *AGO2*-Dependent `miR-451a` Control

In **Small-RNA -> Functional Benchmarks (`#mir-bench`)** and **DICER1 Domain Series (`#mir-dicer`)**, endogenous catalytic impairment is quantified across `N = 9,578` TCGA tumours using the batch-corrected within-hairpin ratio across `192` canonical duplexes (Eq. `F8`):

$$S_{\text{5p:3p}}(s) = \frac{1}{|\mathcal{D}|}\sum_{d \in \mathcal{D}} \log_2\!\left(\frac{\text{RPM}_{d,\text{5p}}(s) + 1}{\text{RPM}_{d,\text{3p}}(s) + 1}\right)$$

* **Selective `5p` Collapse in *DICER1* RNase IIIb Pocket Mutants:** Tumours with 3D RNase IIIb active-pocket mutations exhibit a `-0.59 log2` collapse in `5p:3p` ratio ($p = 1.46 \times 10^{-15}$), whereas likely benign *DICER1* missense calls show zero shift ($p = 0.35$).
* **Internal Negative Control (`hsa-miR-451a`):** Because `pre-miR-451a` (`42 nt` stem) bypasses Dicer completely and is cleaved by **AGO2 catalytic slicer**, `miR-451a - miR-144` remains invariant ($p = 0.97$) in *DICER1* RNase IIIb mutants.

### 6.2 Kinetic mRNA Half-Life ($t_{1/2}$) Decay and Lineage/*cis*-CNA Deconfounding (Eq. `F20`)

Steady-state tumour `miRNA x mRNA` correlations are confounded by tissue lineage programmes and host-gene copy-number gains/losses. In **Small-RNA -> Kinetic Half-Life & TDMD (`#mir-tdmd`)**, miRBioGenAtlas integrates **21,324 calibrated human metabolic-labeling mRNA half-lives** (Saluki 4sU/TimeLapse-seq compendium; Agarwal & Kelley, *Genome Biol.* 2022) with **TargetScan `v8.0` conserved `3'UTR` seed counts** across `N = 9,353` dual-profiled TCGA tumours, applying Frisch-Waugh-Lovell residualisation against both **32 cancer-type lineage intercepts** ($\alpha_{c(i)}$) and **target-locus *cis*-`log2CNA`** ($\gamma \cdot \text{CNA}_{g,i}$):

$$y_{g,i}^{\perp} = \log_2(\text{RSEM}_{g,i}+1) - \hat{\alpha}_{c(i)} - \hat{\gamma}_g\,\text{CNA}_{g,i}, \qquad t_{1/2,\text{eff}}(m) = \frac{\ln 2}{k_{\text{deg},0} + \Delta k_{\text{miRNA}}(m)}$$

> **Tip:** Why does `MYC` (`7` conserved `let-7` sites) show almost zero steady-state mRNA shift ($r_{\text{deconf}} = +0.015$, $p = 0.153$) while `ZEB1` (`r = -0.299`, $p = 3.2 \times 10^{-201}$, $t_{1/2}: 2.68\text{ h} \to 1.44\text{ h}$) and `HMGA2`/`IGF2BP1` collapse steeply? Because `MYC` has an ultra-short basal half-life ($t_{1/2} = 1.18\text{ h}$, intrinsic $k_{\text{deg},0} = 0.59\text{ h}^{-1}$), so additive Ago2-RISC deadenylation represents a small fractional perturbation compared to transcriptionally buffered promoter bursts. All `13/13` moderate-to-long half-life `5p`/`3p` seed targets remain significantly negative after lineage + *cis*-CNA deconfounding.

![Saluki Metabolic-Labeling mRNA Half-Life Shifts and 3'UTR Seed Architecture](docs/assets/manual/06_kinetic_mrna_halflife_decay.png)
*Figure 6. Kinetic mRNA half-life decay panel (`#kinetic-hl-svg`) showing (A) lineage- and `cis`-CNA-deconfounded half-life shifts ($t_{1/2}$, hours) across 15 canonical `miRNA -> target` benchmarks and (B) basal human 4sU half-life vs TargetScan `v8.0` conserved `3'UTR` seed sites across 126 biogenesis, TDMD, and target transcripts.*

### 6.3 Mature miRNA Turnover: `ZSWIM8` and Endogenous Trigger-RNA TDMD (Eq. `F21`)

Whereas `DICER1` RNase IIIb hotspots collapse `5p` strands globally across all duplexes, **Target-Directed miRNA Degradation (TDMD)** destroys specific mature guide strands post-biogenesis when extensively base-paired `3'` trigger RNAs recruit the **ZSWIM8-CUL3-ELOB/C** ubiquitin ligase to polyubiquitinate Argonaute, exposing the guide miRNA while leaving the co-transcribed passenger (`*`) strand intact:

$$\Delta_{\text{TDMD}}(g,p^*) = \text{median}_{\text{Trigger}^{\text{high}} \cap \text{ZSWIM8}^{\text{WT}}}\!\left[\log_2\frac{\text{RPM}_g+1}{\text{RPM}_{p^*}+1}\right] - \text{median}_{\text{Trigger}^{\text{low}}}\!\left[\log_2\frac{\text{RPM}_g+1}{\text{RPM}_{p^*}+1}\right]$$

All five canonical mammalian TDMD substrates (`NREP -> miR-29b-3p`, `CYRANO/OIP5-AS1 -> miR-7-5p`, `SERPINE1 -> miR-30c-5p`, `BCL2L11 -> miR-221-3p / miR-222-3p`) show highly significant selective guide depletion across `9,353` TCGA tumours ($p = 6.95 \times 10^{-10}$ to $5.23 \times 10^{-69}$) with partial rescue upon `10q22.2 ZSWIM8` deletion or somatic LoF (amber diamonds in Figure 7), whereas non-TDMD `let-7a-5p` negative controls show no depletion.

![ZSWIM8 and Endogenous Trigger-RNA TDMD Guide:Passenger Depletion Benchmarks](docs/assets/manual/07_zswim8_tdmd_guide_depletion.png)
*Figure 7. Mature miRNA TDMD surveillance plot (`#tdmd-zswim8-svg`) showing selective within-hairpin `Guide : Passenger (*)` depletion under high endogenous trigger RNA expression and partial rescue (amber diamonds) in `10q22.2 ZSWIM8`-depleted tumours.*

### 6.4 Scoring Custom Small-RNA Matrices & Offline Hypergeometric ORA (`#mir-custom`)

Open **Small-RNA -> Score Custom miRNA & ORA (`#mir-custom`)** (or use `scripts/standalone_profiler.py mirna` / `enrich`):
1. Upload or paste a `miRNA_ID x Sample` RPM or raw-count matrix (`.tsv` or `.csv`). The scorer automatically merges split-locus miRBase precursors (`hsa-mir-7-1-3p` + `hsa-mir-7-2-3p` -> `hsa-mir-7`), projects each sample onto the empirical **`N = 9,578` TCGA `5p:3p` distribution**, checks the `miR-451a - miR-144` slicer control, and flags selective single-hairpin **TDMD guide depletion**.
2. Below the small-RNA scorer, paste any differential mRNA gene list into the **Offline Hypergeometric Regulon ORA** box to compute exact log-gamma hypergeometric *p*-values, Benjamini-Hochberg FDR, and **median Saluki target mRNA half-life ($t_{1/2}$, h)** across `19` curated miRNA/biogenesis/TDMD gene sets (`docs/api/v2/miRBioGenAtlas_gene_sets.gmt`).

![Standalone User Small-RNA Scorer Projected Onto N = 9,578 TCGA Reference](docs/assets/manual/08_standalone_mirna_scorer_overlay.png)
*Figure 8. Client-side small-RNA cleavage and TDMD scorer (`#mir-custom`) projecting user transcriptomes onto the `N = 9,578` TCGA reference histogram and flagging `CYRANO`/`NREP`/`SERPINE1` TDMD guide depletion.*

---

<a id="clinical-survival-mtb"></a>

## 7. Clinical Survival, HRD Scar and Preclinical Multi-Omics Explorer

### 7.1 Kaplan-Meier Survival Scrubber and Multivariable Breslow Cox Regression (`#clin-surv`)

Unstratified pan-cancer survival curves create severe Simpson's paradox artefacts whenever an alteration is enriched in aggressive histologies (for example `AGO2 +2` in `OV` or `LIN28B` reactivation in `ESCA`/`OV`). In **Clinical & Biology -> Survival & HRD (`#clin-surv`)**:
* Every cohort (`S1` through `S9` in TCGA-CDR `OS`/`DSS`/`PFI`, plus independent `MSK-IMPACT` `OS` cohorts) is evaluated via **cancer-type-stratified Mantel-Haenszel log-rank** and **multivariable Breslow Cox proportional hazards** adjusting simultaneously for **age at diagnosis, biological sex, AJCC pathological stage, and hypermutator status** (Eq. `F18`-`F19`).
* Move your cursor horizontally across Panel A (or drag `Time Cursor`) to read exact survival probabilities `S(t)` and absolute survival differences `Delta Survival(t)` at any follow-up horizon (`6m` to `120m`), and click any row in Panel B to load its paired Kaplan-Meier step curve and Greenwood 95% confidence ribbon.

![Kaplan-Meier Live Survival Scrubber and Paired Multivariable Cox Forest Plot](docs/assets/manual/09_kaplan_meier_scrubber_and_cox_forest.png)
*Figure 9. Interactive Kaplan-Meier survival scrubber (`60m` cursor readout) with Greenwood 95% CI ribbons and number-at-risk table paired with cancer-type-stratified vs multivariable Breslow Cox hazard ratios (`#clin-surv`).*

### 7.2 8q24.3 `AGO2` Amplification, HRD Scar, and 266-Drug Pharmacogenomics (`#clin-drug`)

* **HRD Scar Coupling (`#hrd-gistic-plot`):** Focal `AGO2 +2` amplification tracks homologous recombination deficiency (`HRD` median `32.0` vs `13.0` diploid; $p = 3.23 \times 10^{-128}$), consistent with both Rad51/small-RNA DSB repair coupling and chr8q24 co-amplification in `BRCA1/2`-deficient high-grade serous carcinomas. Use the live `HRD Scar Cutoff` slider (clinical reference `>= 42`) to inspect `% >= cutoff` per `GISTIC2` state.
* **DepMap Collateral Vulnerability & 266-Compound Screen (`#clin-drug`):** Homozygous/hemizygous `1p34.3` *AGO1/3/4* co-deletion increases *AGO2* CRISPR dependency (`DepMap Chronos` $p = 5.4 \times 10^{-4}$). Across `224,202` `CCLE/GDSC` dose-response curves (`266` oncology drugs), lineage-residualised $\ln(\text{IC}_{50})$ values prevent haematopoietic/solid-tumour baseline IC50 differences from masquerading as biomarker hits.

### 7.3 Preclinical Multi-Omics & Cell-Line Pharmacogenomic Explorer (`#clin-mtb`)

Open **Clinical & Biology -> Preclinical Multi-Omics (`#clin-mtb`)** to integrate coding variants (`.VCF`/HGVS), focal CNAs (`LIN28B_GAIN`, `AGO2_AMP_1P34_DEL`), `LIN28A/B` Z-score, `5p:3p` cleavage ratio, and `HRD` score for non-clinical research hypothesis generation, returning:
1. Variant-level `ClinGen SVI` ACMG point classification and Two-Hit *DICER1* screening.
2. Multivariable prognostic context, `1p34.3 -> AGO2` synthetic-lethality status, and `HRD` context.
3. Top lineage-deconfounded *in vitro* cell-line sensitivities from the `266`-compound GDSC/CCLE screen, exportable as `.JSON` or `.SVG`.

> **Warning:** **Non-Therapeutic Research Use Only.** `ClinGen SVI` computational point calibrations (`PP3`/`BP4`/`PM1`), survival hazard ratios, and *in vitro* cell-line `IC50` associations in miRBioGenAtlas are intended strictly for basic and preclinical research hypothesis generation and must never be used in a clinical therapeutic setting.

![Preclinical Multi-Omics and Cell-Line Pharmacogenomic Explorer](docs/assets/manual/10_patient_mtb_and_pharmacogenomics.png)
*Figure 10. Preclinical Multi-Omics and Cell-Line Pharmacogenomic Explorer (`#clin-mtb`) integrating `DROSHA E1147K` (`PP3_Strong+PM1`), `6q16.3 LIN28B` gain, prognostic Cox context, and matched lineage-deconfounded compound sensitivities.*

---

<a id="cli-reference"></a>

## 8. Command-Line Interface Reference (man Style)

Both command-line utilities execute offline with zero external Python dependencies and emit machine-readable JSON for Snakemake, Nextflow, or shell pipelines.

### 8.1 `scripts/query_variant.py`: 213,940-Variant Structural & Clinical Lookup

**SYNOPSIS**
```text
python3 scripts/query_variant.py [--json] <GENE|VCF> [VARIANT|HGVSc]
python3 scripts/query_variant.py [--json] --codon <GENE> <CODON_POS>
```

**SUPPORTED INPUT SYNTAXES**
* **1-letter or 3-letter HGVSp:** `DICER1 E1705K` or `DICER1 p.Glu1705Lys`
* **MANE Select cDNA HGVSc:** `DROSHA c.3439G>A` or `DICER1 c.5113G>A`
* **GRCh38 or GRCh37 VCF Coordinate:** `chr14:95094139:C>T` or `hg19:chr14:95560386:C>T`
* **Full 19-AA Codon Saturation Scan:** `--codon DICER1 1705`

**EXAMPLES**
```bash
# Human-readable biophysical, PDB distance, ClinVar, and TCGA somatic summary
python3 scripts/query_variant.py DICER1 E1705K

# Resolve a minus-strand GRCh38 VCF coordinate directly to structured JSON
python3 scripts/query_variant.py chr14:95094139:C>T --json

# Enumerate all 19 single-amino-acid substitutions at DROSHA catalytic E1147
python3 scripts/query_variant.py --codon DROSHA 1147
```

### 8.2 `scripts/standalone_profiler.py`: Offline Deconfounder, Small-RNA Scorer & ORA

**SYNOPSIS**
```text
python3 scripts/standalone_profiler.py deconfound --input <COHORT_TSV_OR_CSV>
python3 scripts/standalone_profiler.py mirna      --input <MIRNA_MATRIX_TSV_OR_CSV>
python3 scripts/standalone_profiler.py enrich     --genes "<GENE1,GENE2,...>"
```

**SUBCOMMANDS**
* `deconfound`: Strips `|GISTIC2| = 1` arm-level passenger CNAs, flags `TMB >= 10 mut/Mb` hypermutators, collapses syntenic `1p34.3` (`AGO1/3/4`) and `18q21.1` (`SMAD2/4`) clusters, and prints cohort + per-patient JSON to `stdout`.
* `mirna`: Computes within-hairpin `5p:3p` duplex `log2` ratios, empirical `N = 9,578` TCGA percentiles, `miR-451a - miR-144` AGO2-slicer controls, and single-hairpin `ZSWIM8` TDMD guide-depletion flags (`CYRANO/miR-7-5p`, `NREP/miR-29b-3p`, `SERPINE1/miR-30c-5p`, `BCL2L11/miR-221/222-3p`) as JSON.
* `enrich`: Runs exact log-gamma hypergeometric enrichment (`BH-FDR`) across all `19` curated miRNA/biogenesis/TDMD gene sets with median Saluki mRNA half-life ($t_{1/2}$, hours) annotations.

**EXAMPLES**
```bash
# Score an institutional small-RNA RPM matrix and save JSON diagnostics
python3 scripts/standalone_profiler.py mirna --input my_smallrna_rpm.tsv > mirna_scores.json

# Test whether upregulated mRNAs are enriched for de-repressed 5p let-7 targets
python3 scripts/standalone_profiler.py enrich --genes "HMGA2,IGF2BP1,IGF2BP2,IGF2BP3,LIN28B,NRAS"
```

---

<a id="schemas-and-api"></a>

## 9. Input File Schemas and Static REST JSON/GMT API (v2)

### 9.1 Input File Format Specifications

1. **Clinical / Somatic `.VCF` (`#exp-batch`):** Standard uncompressed `VCFv4.1`/`v4.2` (`#CHROM POS ID REF ALT ...`) in `GRCh38` or `GRCh37`/`hg19`, or one variant call per line (`chr14:95094139:C>T`, `DICER1 c.5113G>A`, `DICER1 E1705K`, `DICER1 Q84*`).
2. **Custom Cohort CNA + Mutation Table (`#pc-custom` & `deconfound`):** Tab- or comma-delimited text with header columns:
   * Sample ID: `sampleId` (aliases: `Sample_ID`, `sample`)
   * Gene symbol: `geneSymbol` (aliases: `Gene`, `Hugo_Symbol`)
   * Discrete GISTIC2 CNA (`-2, -1, 0, 1, 2`): `gistic2` (aliases: `CNA`, `gistic2DiscreteCNA`)
   * Coding mutation indicator/string (`0`/`1` or `E1705K`/`WT`): `nonsynMut` (aliases: `Mutation`, `nonsynMutationCount`)
   * Optional tumour mutational burden (`mut/Mb` or `0`/`1` flag): `tmb` (aliases: `TMB`, `isHypermutated`)
3. **Custom Mature Small-RNA Matrix (`#mir-custom` & `mirna`):** Tab- or comma-delimited wide matrix where column 1 is mature miRBase ID (`hsa-let-7a-5p`, `hsa-let-7a-3p`, `hsa-miR-7-5p`, `hsa-miR-7-1-3p`, `hsa-miR-451a`, ...) and columns `2..K` are linear RPM or raw read counts per sample.

### 9.2 Static CORS-Open REST JSON and GMT Endpoints (`docs/api/v2/`)

All 20 static endpoints are served with zero rate limits from `https://siddugayam.github.io/miRBioGenAtlas/api/v2/`:

| Endpoint Path | Contents |
| :--- | :--- |
| `api/v2/index.json` | Version manifest (`v2.0.2`), Zenodo DOI, and full endpoint directory |
| `api/v2/panel.json` | 15-gene MANE Select metadata, PDB IDs, `gnomAD v4` constraint, and `GTEx` tau |
| `api/v2/pancancer.json` | 32-study synteny-aware pathway burden and `480` gene-study alteration frequencies |
| `api/v2/kinetic_decay_and_tdmd.json` | `126`-gene Saluki half-life catalog, `15` kinetic decay benchmarks, and `8` `ZSWIM8` TDMD benchmarks |
| `api/v2/pediatric_and_drugs.json` | `3,511`-tumour pediatric replication and `266`-compound GDSC/CCLE pharmacogenomic hits |
| `api/v2/miRBioGenAtlas_gene_sets.gmt` | MSigDB/GSEA/fgsea-compatible `.GMT` file (`19` biogenesis, `5p`/`3p` regulon & TDMD sets) |
| `api/v2/genes/<GENE>.json` | Per-gene `GRCh38`/`GRCh37` CDS exons, TCGA variants, ClinVar P/LP calls, and full codon track (`DICER1.json` .. `TP53.json`) |

```bash
# Run the modifiable Python Web-Services client template (zero third-party dependencies)
curl -sLO https://siddugayam.github.io/miRBioGenAtlas/examples/mirbiogen_webservice_client.py
python3 mirbiogen_webservice_client.py --gene DROSHA --codon 1147

# Fetch kinetic mRNA half-life and ZSWIM8 TDMD benchmarks directly over HTTPS
curl -sL https://siddugayam.github.io/miRBioGenAtlas/api/v2/kinetic_decay_and_tdmd.json | python3 -m json.tool | head -n 25
```

---

<a id="troubleshooting"></a>

## 10. Troubleshooting, Common Pitfalls and Citation

### 10.1 Diagnostic Symptom-Cause-Resolution Matrix

| Symptom / Observation | Underlying Cause | Resolution |
| :--- | :--- | :--- |
| Switching genes in 3D Explorer fails when opened via `file:///.../docs/index.html` | Browser security blocks `fetch()` to `docs/sat_shards/*.json` on `file://` URLs | Run `python3 -m http.server 8000 --directory docs` and open `http://localhost:8000/` (or use the live GitHub Pages URL) |
| Custom cohort shows `> 50%` `AGO2` or `XPO5` alteration frequency | Input `GISTIC2` column includes shallow `+-1` whole-arm gains (`8q`, `20q`) | Use `Strict Focal +-2 + Coding Mut` output (`core10_strict_pct`) from `#pc-custom` or `standalone_profiler.py deconfound` |
| `hsa-miR-7-5p` shows missing duplex partner in custom scripts | miRBase annotates passenger arms under split paralogue loci (`hsa-mir-7-1-3p`, `hsa-mir-7-2-3p`) while guide is `hsa-miR-7-5p` | Use miRBioGenAtlas scorer (`#mir-custom` or `standalone_profiler.py mirna`), which strips `-[1-9]$` precursor suffixes automatically |
| Known `let-7` target `MYC` shows flat steady-state mRNA correlation ($p = 0.15$) | Ultra-short basal mRNA half-life ($t_{1/2} = 1.18\text{ h}$, high intrinsic $k_{\text{deg},0}$) buffers steady-state abundance against RISC deadenylation | Evaluate longer-lived `let-7` targets (`HMGA2`, `IGF2BP1/2/3`, $t_{1/2} = 3.2 - 6.8\text{ h}$) in `#mir-tdmd` |
| `.bgz` or `.vcf.gz` upload rejected in `#exp-batch` | Browser `.VCF` reader parses uncompressed UTF-8 text streams | Decompress locally (`gunzip -k sample.vcf.gz`) and drop the `.vcf` file (no data leaves your machine) |
| 3D viewport shows dark empty stage on headless/virtual desktop | Browser hardware WebGL acceleration disabled | Enable `Use graphics acceleration when available` in browser settings or inspect `chrome://gpu` |

### 10.2 See Also and Permanent Identifiers

* **Live Interactive Portal:** https://siddugayam.github.io/miRBioGenAtlas/
* **ArchWiki-Style Web Manual:** https://siddugayam.github.io/miRBioGenAtlas/manual.html
* **Frozen Zenodo Archive (`v2.0.2`):** https://doi.org/10.5281/zenodo.24455067
* **Source Code & CI Pipeline:** https://github.com/siddugayam/miRBioGenAtlas (`MIT` code / `CC BY 4.0` data)
