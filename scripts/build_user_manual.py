#!/usr/bin/env python3
"""Generate the ArchWiki-style User Manual in both standalone HTML (docs/manual.html)
and repository Markdown (USER_MANUAL.md) formats."""

import html
import pathlib

REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent
DOCS_DIR = REPO_ROOT / "docs"
MD_OUT = REPO_ROOT / "USER_MANUAL.md"
HTML_OUT = DOCS_DIR / "manual.html"


SECTIONS = [
    {
        "num": "1",
        "id": "overview",
        "title": "Overview and Architecture",
        "md": """**miRBioGenAtlas (`v2.0.2`)** is a deterministic, zero-backend structural, genomic, kinetic, and clinical reference for the **15 canonical human microRNA (miRNA) biogenesis and regulatory proteins** across **24,651 sequenced human tumours** (`10,195` TCGA PanCancer Atlas primary tumours, `10,945` prospective Memorial Sloan Kettering `MSK-IMPACT` clinical tumours, and `3,511` childhood tumours across 6 pediatric cohorts). Every browser view, vector graphic, statistical test, and command-line query runs locally without server round-trips or external data transmission.

### 1.1 Multi-Modal Reference Denominators

| Analytical Layer | Cohort / Source | Frozen Sample or Feature Size | Primary Key / Coordinate Standard |
| :--- | :--- | :--- | :--- |
| Adult primary pan-cancer genomics | TCGA PanCancer Atlas (32 studies) | `N = 10,195` (`WES` $\\cap$ `GISTIC2`) | `TCGA-XX-XXXX-01` (`152,925` gene-sample rows) |
| Prospective clinical replication | MSK-IMPACT (`msk_impact_2017`) | `N = 10,945` tumours | Somatic truncating, 3D pocket, focal CNA |
| Pediatric solid & brain cohorts | TARGET (`WT`, `NBL`, `OS`, `RT`) + `PBTA` | `N = 3,511` childhood tumours | Microprocessor (`DROSHA`/`DGCR8`) & `DICER1` |
| Proteome-scale 3D saturation DMS | `ESM-2 3B` + `ESM-1v` + `ESM-IF1` + `AlphaMissense` | `213,940` single-AA variants (`11,260` codons) | Canonical MANE Select (`GRCh38` & `GRCh37`) |
| Experimental structural complexes | RCSB PDB Cryo-EM & X-ray | `16` human macromolecular structures | Heavy-atom RNA/DNA/ion pocket $\\le 6.0\\text{ \\AA}$ |
| Clinical germline/somatic assertions | NCBI ClinVar + gnomAD `v4` | `16,569` ClinVar (`612` missense ROC controls) | `ROC-AUC = 0.9784` (`ClinGen SVI` LR+ calibrated) |
| Mature small-RNA cleavage (`5p:3p`) | TCGA batch-corrected `miRNA-seq` | `N = 9,578` tumours $\\times$ `192` duplexes | Within-hairpin $\\log_2((\\text{5p}+1)/(\\text{3p}+1))$ |
| Kinetic mRNA half-life ($t_{1/2}$) & `ZSWIM8` TDMD | Saluki 4sU metabolic labeling + TargetScan `v8.0` | `N = 9,353` dual `miRNA` $\\cap$ `mRNA` tumours | `21,324` calibrated human mRNA half-lives (hours) |
| Proteomics, CRISPR & Pharmacogenomics | `CPTAC` (`1,002`), `DepMap` (`1,208`), `GDSC/CCLE` | `266` oncology drugs (`224,202` IC50 curves) | Lineage-deconfounded $\\ln(\\text{IC}_{50})$ residuals |

### 1.2 The 15-Gene Panel and Syntenic Locus Architecture

The atlas partitions its 15 proteins into nested functional tiers so that broad cancer genes (`TP53`) and tandem chromosomal clusters never distort core miRNA processing burden:

* **Core-10 Biogenesis Machinery:** Nuclear Microprocessor (`DROSHA`, `DGCR8`), nuclear export (`XPO5`), cytoplasmic Dicer-TRBP-PACT dicing complex (`DICER1`, `TARBP2`, `PRKRA`), and Argonaute effector clade (`AGO1`, `AGO2`, `AGO3`, `AGO4`).
* **Extended-12 (+ Let-7 Terminal Uridylylation Switch):** Adds oncofetal RNA-binding proteins `LIN28A` (`1p36.11`) and `LIN28B` (`6q16.3`).
* **Panel-14 (+ Pri-miRNA Transcriptional Modulators):** Adds R-SMAD/Co-SMAD factors `SMAD2` and `SMAD4` (`18q21.1`).
* **15th Mechanistic Benchmark Control:** `TP53` (`17p13.1`), tracked in parallel as a somatic benchmark and excluded from pathway-level burden totals (`Core-10`, `Extended-12`, `Panel-14`) so *TP53* prevalence (~37% pan-cancer) does not mask genuine miRNA-machinery alterations.

> **Warning:** Three loci exhibit recurrent chromosomal synteny or arm-level passenger aneuploidy: tandem `1p34.3` (`AGO1`/`AGO3`/`AGO4` within `330 kb`), tandem `18q21.1` (`SMAD2`/`SMAD4`), and `8q24.3` (`AGO2` co-amplified with *MYC* on chr8q). Always report **Synteny-Collapsed Strict Burden** (`GISTIC2` $|\\text{CNA}| = 2$ or coding mutation) rather than naive gene sums or broad `GISTIC2 != 0` frequencies.

![Omni-Search Bar, Dataset Stat Ribbon, and Interactive Codon Lollipop Track](docs/assets/manual/01_omnisearch_and_lollipop_track.png)
*Figure 1. Top navigation header, Omni-Search bar (`Cmd+K` / `/`), preset action chips, and `DICER1` multi-track lollipop map showing 3D active-pocket codons (`<= 6.0 A` from dsRNA or catalytic `Mg2+`), UniProt domain capsules, and residue-level `AlphaMissense` constraint.*""",
        "html": """<p><strong>miRBioGenAtlas (<code>v2.0.2</code>)</strong> is a deterministic, zero-backend structural, genomic, kinetic, and clinical reference for the <strong>15 canonical human microRNA (miRNA) biogenesis and regulatory proteins</strong> across <strong>24,651 sequenced human tumours</strong> (<code>10,195</code> TCGA PanCancer Atlas primary tumours, <code>10,945</code> prospective Memorial Sloan Kettering <code>MSK-IMPACT</code> clinical tumours, and <code>3,511</code> childhood tumours across 6 pediatric cohorts). Every browser view, vector graphic, statistical test, and command-line query executes locally without server round-trips or external data transmission.</p>

<h3 id="overview-denominators">1.1 Multi-Modal Reference Denominators</h3>
<table class="wikitable">
  <thead>
    <tr>
      <th>Analytical Layer</th>
      <th>Cohort / Source</th>
      <th>Frozen Sample or Feature Size</th>
      <th>Primary Key / Coordinate Standard</th>
    </tr>
  </thead>
  <tbody>
    <tr><td>Adult primary pan-cancer genomics</td><td>TCGA PanCancer Atlas (32 studies)</td><td><code>N = 10,195</code> (<code>WES &cap; GISTIC2</code>)</td><td><code>TCGA-XX-XXXX-01</code> (<code>152,925</code> gene-sample rows)</td></tr>
    <tr><td>Prospective clinical replication</td><td>MSK-IMPACT (<code>msk_impact_2017</code>)</td><td><code>N = 10,945</code> tumours</td><td>Somatic truncating, 3D pocket, focal CNA</td></tr>
    <tr><td>Pediatric solid &amp; brain cohorts</td><td>TARGET (<code>WT</code>, <code>NBL</code>, <code>OS</code>, <code>RT</code>) + <code>PBTA</code></td><td><code>N = 3,511</code> childhood tumours</td><td>Microprocessor (<code>DROSHA</code>/<code>DGCR8</code>) &amp; <code>DICER1</code></td></tr>
    <tr><td>Proteome-scale 3D saturation DMS</td><td><code>ESM-2 3B</code> + <code>ESM-1v</code> + <code>ESM-IF1</code> + <code>AlphaMissense</code></td><td><code>213,940</code> single-AA variants (<code>11,260</code> codons)</td><td>Canonical MANE Select (<code>GRCh38</code> &amp; <code>GRCh37</code>)</td></tr>
    <tr><td>Experimental structural complexes</td><td>RCSB PDB Cryo-EM &amp; X-ray</td><td><code>16</code> human macromolecular structures</td><td>Heavy-atom RNA/DNA/ion pocket &le; 6.0 &Aring;</td></tr>
    <tr><td>Clinical germline/somatic assertions</td><td>NCBI ClinVar + gnomAD <code>v4</code></td><td><code>16,569</code> ClinVar (<code>612</code> missense ROC controls)</td><td><code>ROC-AUC = 0.9784</code> (<code>ClinGen SVI</code> LR+ calibrated)</td></tr>
    <tr><td>Mature small-RNA cleavage (<code>5p:3p</code>)</td><td>TCGA batch-corrected <code>miRNA-seq</code></td><td><code>N = 9,578</code> tumours &times; <code>192</code> duplexes</td><td>Within-hairpin <code>log2((5p + 1) / (3p + 1))</code></td></tr>
    <tr><td>Kinetic mRNA half-life (<i>t</i><sub>1/2</sub>) &amp; <code>ZSWIM8</code> TDMD</td><td>Saluki 4sU metabolic labeling + TargetScan <code>v8.0</code></td><td><code>N = 9,353</code> dual <code>miRNA &cap; mRNA</code> tumours</td><td><code>21,324</code> calibrated human mRNA half-lives (h)</td></tr>
    <tr><td>Proteomics, CRISPR &amp; Pharmacogenomics</td><td><code>CPTAC</code> (<code>1,002</code>), <code>DepMap</code> (<code>1,208</code>), <code>GDSC/CCLE</code></td><td><code>266</code> oncology drugs (<code>224,202</code> IC50 curves)</td><td>Lineage-deconfounded <code>ln(IC50)</code> residuals</td></tr>
  </tbody>
</table>

<h3 id="overview-panel">1.2 The 15-Gene Panel and Syntenic Locus Architecture</h3>
<p>The atlas partitions its 15 proteins into nested functional tiers so that high-frequency pan-cancer drivers (<code>TP53</code>) and tandem chromosomal clusters never distort core miRNA processing burden:</p>
<ul>
  <li><strong>Core-10 Biogenesis Machinery:</strong> Nuclear Microprocessor (<code>DROSHA</code>, <code>DGCR8</code>), nuclear exportin (<code>XPO5</code>), cytoplasmic Dicer-TRBP-PACT dicing complex (<code>DICER1</code>, <code>TARBP2</code>, <code>PRKRA</code>), and Argonaute effector clade (<code>AGO1</code>, <code>AGO2</code>, <code>AGO3</code>, <code>AGO4</code>).</li>
  <li><strong>Extended-12 (+ Let-7 Terminal Uridylylation Switch):</strong> Adds oncofetal RNA-binding proteins <code>LIN28A</code> (<code>1p36.11</code>) and <code>LIN28B</code> (<code>6q16.3</code>).</li>
  <li><strong>Panel-14 (+ Pri-miRNA Transcriptional Modulators):</strong> Adds R-SMAD/Co-SMAD factors <code>SMAD2</code> and <code>SMAD4</code> (<code>18q21.1</code>).</li>
  <li><strong>15th Mechanistic Benchmark Control:</strong> <code>TP53</code> (<code>17p13.1</code>), tracked in parallel as a somatic positive control and excluded from pathway-level burden totals (<code>Core-10</code>, <code>Extended-12</code>, <code>Panel-14</code>) so <i>TP53</i> prevalence (~37% pan-cancer) does not mask genuine miRNA-machinery alterations.</li>
</ul>

<div class="arch-box arch-warning">
  <div class="arch-box-title">Warning</div>
  <p>Three loci exhibit recurrent chromosomal synteny or arm-level passenger aneuploidy: tandem <code>1p34.3</code> (<code>AGO1</code>/<code>AGO3</code>/<code>AGO4</code> within <code>330 kb</code>), tandem <code>18q21.1</code> (<code>SMAD2</code>/<code>SMAD4</code>), and <code>8q24.3</code> (<code>AGO2</code> co-amplified with <i>MYC</i> on chr8q). Always report <strong>Synteny-Collapsed Strict Burden</strong> (<code>GISTIC2 |CNA| = 2</code> or coding mutation) rather than naive gene sums or broad <code>GISTIC2 &ne; 0</code> frequencies.</p>
</div>

<figure class="manual-shot">
  <img src="assets/manual/01_omnisearch_and_lollipop_track.png" alt="Omni-Search Bar and Interactive Codon Lollipop Track" onclick="openManualLightbox(this)">
  <figcaption><strong>Figure 1.</strong> Top navigation bar, Omni-Search input (<code>&#8984;K</code> or <code>/</code>), preset action chips, and <code>DICER1</code> multi-track lollipop map showing 3D active-pocket codons (&le; 6.0 &Aring; from dsRNA or catalytic Mg<sup>2+</sup>), clickable UniProt domain capsules, and residue-level <code>AlphaMissense</code> constraint.</figcaption>
</figure>"""
    },
    {
        "num": "2",
        "id": "installation",
        "title": "Installation and Deterministic Offline Rebuild",
        "md": """### 2.1 System Requirements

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
```""",
        "html": """<h3 id="install-reqs">2.1 System Requirements</h3>
<ul>
  <li><strong>Web Explorer (<code>docs/index.html</code>):</strong> Any modern Chromium, Firefox, or Safari browser with WebGL enabled (<code>3Dmol.js</code> and <code>KaTeX</code> are bundled locally under <code>docs/vendor/</code>).</li>
  <li><strong>Offline Build &amp; CLI Suite (<code>scripts/</code>):</strong> <code>Python &ge; 3.9</code> using <strong>only the Python standard library</strong> (<code>argparse</code>, <code>bisect</code>, <code>csv</code>, <code>gzip</code>, <code>hashlib</code>, <code>json</code>, <code>math</code>, <code>pathlib</code>, <code>re</code>, <code>unittest</code>). Zero third-party packages are required to rebuild tables, run CLI profilers, or pass unit tests.</li>
  <li><strong>Optional Static Journal Figures (<code>miRBioGenAtlas_figures.R</code>):</strong> <code>R &ge; 4.2</code> with <code>ggplot2</code>, <code>patchwork</code>, <code>dplyr</code>, and <code>scales</code>.</li>
</ul>

<h3 id="install-rebuild">2.2 Rebuilding From Frozen SHA-256 Snapshots</h3>
<p>From the repository root, execute the deterministic build pipeline:</p>
<pre class="arch-code"><code># 1. Verify 48 frozen raw archives (SHA-256) and rebuild core v2 tables (~6 s)
python3 scripts/build_mirbiogen_v2_dataset.py

# 2. Build Saluki metabolic-labeling mRNA half-life (t1/2) &amp; ZSWIM8 TDMD layers (~2 s)
python3 scripts/build_kinetic_halflife_and_tdmd_layers.py

# 3. Compile standalone HTML explorer (docs/index.html) and 20 REST JSON/GMT endpoints (~2 s)
python3 scripts/build_web_explorer.py

# 4. Regenerate this ArchWiki user manual (USER_MANUAL.md + docs/manual.html)
python3 scripts/build_user_manual.py</code></pre>

<h3 id="install-tests">2.3 Verification Test Suite</h3>
<p>Execute the 10-check verification suite (<code>tests/test_atlas_integrity.py</code>) to validate raw SHA-256 checksums, exact sample denominators, syntenic cluster collapsing, kinetic half-life deconfounding, and single-hairpin TDMD paralogue merging:</p>
<pre class="arch-code"><code>python3 -W default -m unittest discover -s tests -v</code></pre>

<h3 id="install-local-server">2.4 Serving the Web Portal Locally</h3>
<div class="arch-box arch-note">
  <div class="arch-box-title">Note</div>
  <p>Opening <code>docs/index.html</code> via <code>file://</code> renders the preloaded <code>DICER1</code> 3D scene and all pan-cancer, small-RNA, and clinical plots, whereas browser security policies block lazy <code>fetch()</code> calls to per-gene saturation shards (<code>docs/sat_shards/*.json</code>) on <code>file://</code> origins. Launch a local static HTTP server for unrestricted offline multi-gene browsing:</p>
</div>
<pre class="arch-code"><code>python3 -m http.server 8000 --directory docs
# Navigate to http://localhost:8000/</code></pre>

<h3 id="install-docker">2.5 Running via Cross-OS Container (Docker or Podman)</h3>
<p>A zero-dependency <code>Dockerfile</code> is included at the repository root so both the web application and CLI profilers run across Linux, macOS, and Windows without local software installation:</p>
<pre class="arch-code"><code>docker build -t mirbiogenatlas:2.0.2 .
docker run --rm -p 8000:8000 mirbiogenatlas:2.0.2
# Execute CLI variant lookup inside the container:
docker run --rm mirbiogenatlas:2.0.2 python3 scripts/query_variant.py chr8:140544242:C&gt;T</code></pre>"""
    },
    {
        "num": "3",
        "id": "interactive-plots",
        "title": "Dynamic Plot Engine, HUD Controls and Keyboard Shortcuts",
        "md": """Every `.SVG` plot across all five portal workspaces is wired into a client-side **Universal Dynamic Plot Engine** with zero-latency floating HUD tooltips (`#dyn-plot-tip`), interactive coordinate zoom/pan, live parameter recalculation, and publication vector/raster export.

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
*Figure 2. Dynamic multi-axis scatter (`#exp-tcga`) contrasting `ESM-2` evolutionary sequence constraint against `ESM-IF1` 3D inverse-folding stability (`Delta log P`), showing live cutoff sliders, quadrant counts, top-right HUD export bar, and instant hover readout on `DICER1 E1705K`.*""",
        "html": """<p>Every <code>.SVG</code> figure across all five portal tabs runs on a unified <strong>Universal Dynamic Plot Engine</strong> providing zero-latency dark HUD tooltips (<code>#dyn-plot-tip</code>), pointer-centred coordinate zoom/pan, live parameter recalculation, and one-click vector/retina export.</p>

<h3 id="plots-shortcuts">3.1 Keyboard, Pointer, and Plot HUD Reference</h3>
<table class="wikitable">
  <thead>
    <tr>
      <th>Input / Control</th>
      <th>Context</th>
      <th>Action</th>
    </tr>
  </thead>
  <tbody>
    <tr><td><code>&#8984;K</code> (macOS) or <code>/</code></td><td>Global</td><td>Focus the Omni-Search input (<code>Gene</code>, <code>HGVSp</code>, <code>cDNA</code>, <code>VCF</code>, <code>rsID</code>, or equation ID)</td></tr>
    <tr><td><code>&larr;</code> / <code>&rarr;</code> or <code>&lsaquo;</code> / <code>&rsaquo;</code></td><td>Explorer Codon Stepper</td><td>Step residue-by-residue along the canonical protein backbone in 3D</td></tr>
    <tr><td><code>Hover</code> over point / bar / step</td><td>All 17+ <code>.SVG</code> plots</td><td>Show instant dark HUD tooltip (<code>#dyn-plot-tip</code>) with exact coordinates &amp; <i>p</i>-values</td></tr>
    <tr><td><code>Shift + Scroll</code></td><td>Any <code>.SVG</code> plot canvas</td><td>Smooth <code>viewBox</code> zoom centred on cursor position (<code>1&times;</code> to <code>8&times;</code>)</td></tr>
    <tr><td><code>Click + Drag</code></td><td>Zoomed <code>.SVG</code> plot</td><td>Pan viewport across dense mutation clusters or multi-study axes</td></tr>
    <tr><td><code>Double-Click</code> or HUD <code>1:1</code></td><td>Any <code>.SVG</code> plot</td><td>Reset <code>viewBox</code> zoom and pan to exact <code>1:1</code> bounds</td></tr>
    <tr><td>HUD <code>+</code> / <code>&minus;</code></td><td>Top-right <code>.plot-hud-bar</code></td><td>Stepwise zoom in (<code>1.28&times;</code>) or zoom out</td></tr>
    <tr><td>HUD <code>PNG</code></td><td>Top-right <code>.plot-hud-bar</code></td><td>Rasterise current plot view to <strong>2&times; Retina <code>.PNG</code></strong> on white background</td></tr>
    <tr><td>HUD <code>SVG</code></td><td>Top-right <code>.plot-hud-bar</code></td><td>Download editable publication vector <code>.SVG</code> reflecting current slider state</td></tr>
    <tr><td>HUD <code>&#10530;</code> (Lightbox)</td><td>Top-right <code>.plot-hud-bar</code></td><td>Expand plot into full-screen modal inspection view (<code>Esc</code> to dismiss)</td></tr>
  </tbody>
</table>

<h3 id="plots-live-controls">3.2 Live Per-Plot Parameter Controls</h3>
<p>Six primary discovery plots expose dedicated <strong>Live Plot Controls</strong> bars (<code>.dyn-ctrl-strip</code>) directly above the SVG canvas:</p>
<ol>
  <li><strong>Observed TCGA Variants (<code>#tcga-plm-if1-plot</code>):</strong> Switch X-axis across <code>ESM-2 (3B)</code>, <code>ESM-1v</code>, <code>AlphaMissense</code>, or <code>3D Pocket Distance (&Aring;)</code>; drag <code>ESM-IF1 Fold Cutoff</code> and <code>Seq Constraint Cutoff</code> sliders to recompute biophysical quadrant counts live; click any point to inspect its 3D rotamer.</li>
  <li><strong>Pan-Cancer Pathway Burden (<code>#pc-burden-plot</code>):</strong> Re-rank 32 TCGA cohorts live by <code>Core-10 Strict %</code>, <code>Extended-12 %</code>, <code>Panel-14 %</code>, <code>Arm-Level CNA Inflation &Delta;</code>, or <code>Cohort Sample Size (N)</code>, and toggle individual burden layers or <code>Exclude N &lt; 100</code>.</li>
  <li><strong>Kinetic mRNA Half-Life Decay (<code>#kinetic-hl-svg</code>):</strong> Switch between <code>Lineage + cis-CNA Deconfounded (Eq. F20)</code>, <code>cis-CNA Adjusted Only</code>, and <code>Raw Unadjusted</code>; scrub <strong>Simulated miRNA Dose (<code>0.5&times;</code> to <code>2.5&times;</code>)</strong> to project effective <i>t</i><sub>1/2</sub> shifts; toggle Panel B between <code>Conserved Seed Sites</code> and <code>3'UTR Length (nt)</code>.</li>
  <li><strong><code>ZSWIM8</code> TDMD Surveillance (<code>#tdmd-zswim8-svg</code>):</strong> Toggle between <code>Guide : Passenger* Depletion Shift (&Delta;log2)</code> and <code>Absolute Median Guide/Passenger Ratio</code>, plus <code>10q22.2 ZSWIM8-Loss Rescue Diamonds</code>.</li>
  <li><strong>ClinVar ROC Calibration (<code>#clinvar-roc-plot</code>):</strong> Scrub the live operating threshold across any predictor to read empirical <code>Sensitivity</code>, <code>Specificity</code>, <code>LR+</code>, and <code>ClinGen SVI</code> tier (<code>PP3_Strong</code>, <code>PP3_Moderate</code>, <code>BP4</code>).</li>
  <li><strong>Survival Time Scrubber (<code>#surv-km-forest-plot</code>) &amp; HRD Scar Cutoff (<code>#hrd-gistic-plot</code>):</strong> Scrub follow-up months (<code>6m..120m</code>) on the Kaplan-Meier curve to inspect <code>S(t)</code> and <code>&Delta;Survival(t)</code>, click any Cox forest row to switch cohorts, or slide the clinical <code>HRD Scar Cutoff</code> (default <code>&ge; 42</code>) across <code>AGO2</code> GISTIC2 states.</li>
</ol>

<figure class="manual-shot">
  <img src="assets/manual/03_tcga_dynamic_scatter_hud.png" alt="Observed TCGA Somatic Variants Dynamic Scatter With HUD" onclick="openManualLightbox(this)">
  <figcaption><strong>Figure 2.</strong> Dynamic multi-axis scatter (<code>#exp-tcga</code>) contrasting <code>ESM-2</code> evolutionary constraint against <code>ESM-IF1</code> 3D fold stability (<code>&Delta;logP</code>), illustrating live threshold sliders, quadrant counts, top-right HUD export controls, and zero-latency hover readout on <code>DICER1 E1705K</code>.</figcaption>
</figure>"""
    },
    {
        "num": "4",
        "id": "structural-explorer",
        "title": "3D Structural Explorer, DMS Matrix and Clinical .VCF Triage",
        "md": """### 4.1 Inspecting 3D Mutant Side-Chain Rotamers and Biophysical Regimes

1. Open the **Explorer** tab and type a variant in any standard nomenclature into the Omni-Search box (for example `DICER1 E1705K`, `DROSHA c.3439G>A`, `chr14:95094139:C>T`, or `rs121909225`), or click any lollipop stem / UniProt domain capsule.
2. In the dark WebGL viewport (`3Dmol.js`), toggle:
   * `Overlay: WT + Mutant` vs `Experimental PDB` (superimposing human Cryo-EM/X-ray structures such as `7XW2` for `DICER1` or `6V5B` for `DROSHA-DGCR8` when the residue is resolved).
   * `Color: pLDDT`, `Color: Domains`, `Color: AlphaMissense`, or `Color: Active Pocket`.
   * `8A Focus` (centres camera on the `8.0 A` heavy-atom neighbourhood shell), `Surface` (renders translucent Van der Waals pocket volume), `2D Map` (interactive `<= 24 A` $C_\\alpha$ contact matrix), and `PDB` (exports mutant atomic coordinates).
3. Read the right-hand **Scorecard** to distinguish the three mechanistic missense regimes (Eq. `F11`-`F15`):
   * **Fold-Preserving Catalytic / Interface (`AlphaMissense >= 0.564` or `ESM-2 <= -5.0`, with `ESM-IF1 > -1.5`):** Retains global 3D scaffold while abolishing `Mg2+` catalysis or dsRNA recognition (classic RNase IIIb hotspot mechanism: `DICER1 E1705K/D1709N/D1810Y`, `DROSHA E1147K`).
   * **Thermodynamic Core-Unfolding (`ESM-IF1 <= -1.5` or steric clash `< 2.4 A`):** Destabilises hydrophobic core packing, mimicking haploinsufficient loss of protein dosage.
   * **Tolerated / Passenger (`AlphaMissense < 0.34` and `ESM-2 > -5.0`):** Evolutionarily and structurally neutral (`BP4`).

![3D WebGL Mutant Rotamer Pocket, 2D Contact Map, and ClinGen ACMG Scorecard](docs/assets/manual/02_3d_rotamer_and_acmg_scorecard.png)
*Figure 3. Interactive 3D atomic workbench (`DICER1 E1705K`, RNase IIIb catalytic metal-binding pocket, `1.89 A` from `Mg2+` in Cryo-EM `7XW2`), showing the 2D $C_\\alpha$ contact map overlay, `ClinGen SVI` `PP3_Strong+PM1 (+6 pts)` badge, 19-AA substitution strip, and 5-axis biophysical impact radar.*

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
*Figure 4. Client-side `GRCh38`/`GRCh37` `.VCF` triage workspace demonstrating compound `DICER1 Q84*` (`PVS1_LoF +8`) + `DICER1 E1705K` (`PP3_Strong+PM1 +6`) Two-Hit syndrome detection.*""",
        "html": """<h3 id="explorer-3d">4.1 Inspecting 3D Mutant Side-Chain Rotamers and Biophysical Regimes</h3>
<ol>
  <li>Select the <strong>Explorer</strong> tab and enter a variant in any clinical or structural syntax in the Omni-Search bar (for example <code>DICER1 E1705K</code>, <code>DROSHA c.3439G&gt;A</code>, <code>chr14:95094139:C&gt;T</code>, or <code>rs121909225</code>), or click any lollipop stem / UniProt domain capsule.</li>
  <li>Use the WebGL toolbar (<code>3Dmol.js</code>) to toggle:
    <ul>
      <li><code>Overlay: WT + Mutant</code> vs <code>Experimental PDB</code> (loading Cryo-EM/X-ray structures such as <code>7XW2</code> for <code>DICER1</code> or <code>6V5B</code> for <code>DROSHA-DGCR8</code> where resolved).</li>
      <li><code>Color: pLDDT</code>, <code>Color: Domains</code>, <code>Color: AlphaMissense</code>, or <code>Color: Active Pocket</code>.</li>
      <li><code>8&Aring; Focus</code> (centres on the 8.0 &Aring; atomic contact shell), <code>Surface</code> (translucent pocket surface), <code>2D Map</code> (&le; 24 &Aring; C&alpha; packing matrix), and <code>PDB</code> (atomic coordinate export).</li>
    </ul>
  </li>
  <li>Inspect the right-hand <strong>Scorecard</strong> to separate the three biophysical missense classes (Eq. <code>F11</code>-<code>F15</code>):
    <ul>
      <li><strong>Fold-Preserving Catalytic / Interface (<code>AlphaMissense &ge; 0.564</code> or <code>ESM-2 &le; &minus;5.0</code>, with <code>ESM-IF1 &gt; &minus;1.5</code>):</strong> Preserves the global 3D fold while disrupting Mg<sup>2+</sup> coordination or dsRNA binding (canonical RNase IIIb hotspot mechanism: <code>DICER1 E1705K/D1709N/D1810Y</code>, <code>DROSHA E1147K</code>).</li>
      <li><strong>Thermodynamic Core-Unfolding (<code>ESM-IF1 &le; &minus;1.5</code> or steric clash <code>&lt; 2.4 &Aring;</code>):</strong> Destabilises core packing and reduces steady-state protein abundance.</li>
      <li><strong>Tolerated / Passenger (<code>AlphaMissense &lt; 0.34</code> and <code>ESM-2 &gt; &minus;5.0</code>):</strong> Evolutionarily and structurally benign (<code>BP4</code>).</li>
    </ul>
  </li>
</ol>

<figure class="manual-shot">
  <img src="assets/manual/02_3d_rotamer_and_acmg_scorecard.png" alt="3D WebGL Mutant Rotamer Pocket and ClinGen ACMG Scorecard" onclick="openManualLightbox(this)">
  <figcaption><strong>Figure 3.</strong> 3D atomic rotamer workbench (<code>DICER1 E1705K</code>, RNase IIIb active site <code>1.89 &Aring;</code> from catalytic metal in PDB <code>7XW2</code>) paired with the 2D C&alpha; packing matrix, <code>ClinGen SVI</code> <code>PP3_Strong+PM1 (+6 pts)</code> evidence card, 19-AA substitution strip, and 5-axis biophysical radar.</figcaption>
</figure>

<h3 id="explorer-dms">4.2 2D Deep Mutational Scanning (DMS) Landscape</h3>
<p>Select <strong>2D DMS Landscape</strong> below the 3D viewer to inspect the <code>20 amino acids &times; sequence window</code> saturation matrix across all <code>11,260</code> canonical codons (<code>213,940</code> missense variants). Switch between <code>AlphaMissense Pathogenicity</code>, <code>ESM-IF1 3D Fold &Delta;logP</code>, and <code>ESM-2 (3B) &Delta;&ell;</code>; click any cell to render its 3D rotamer immediately.</p>

<h3 id="explorer-vcf">4.3 Clinical <code>.VCF</code> Batch Triage and Two-Hit <i>DICER1</i> Syndrome Detection</h3>
<ol>
  <li>Open <strong><code>.VCF Variant Triage</code></strong> (<code>#exp-batch</code>) and upload an uncompressed <code>.vcf</code> file or paste <code>GRCh38</code> / <code>GRCh37</code> (<code>hg19</code>) VCF rows, <code>HGVSc</code>, or <code>HGVSp</code> strings.</li>
  <li>The browser-native MANE Select CDS mapper auto-detects genome build (<code>GRCh38</code> vs <code>GRCh37</code>), complements minus-strand transcripts, and computes <strong>ClinGen SVI ACMG/AMP Bayesian points</strong> (Eq. <code>F17</code>, calibrated against <code>612</code> ClinVar controls):
    <ul>
      <li><code>PVS1_LoF (+8 pts)</code>: Nonsense, frameshift, or canonical splice-site LoF in constrained biogenesis genes.</li>
      <li><code>PP3_Strong (+4 pts)</code>: <code>AlphaMissense &ge; 0.86</code> (<code>LR+ = 21.8</code>); <code>PP3_Moderate (+2 pts)</code>: <code>0.80 - 0.86</code> (<code>LR+ = 4.8</code>); <code>+PM1 (+2 pts)</code>: experimental 3D pocket &le; 6.0 &Aring; from RNA/metal without benign ClinVar assertion; <code>BP4_Moderate (-2 pts)</code>: <code>0.15 - 0.34</code>; <code>BP4_Strong (-4 pts)</code>: <code>&lt; 0.15</code>.</li>
    </ul>
  </li>
  <li><strong>Two-Hit <i>DICER1</i> Syndrome Rule:</strong> Co-occurrence of a truncating first hit (<code>PVS1_LoF</code>) with a fold-preserving RNase IIIb/IIIa catalytic missense hotspot triggers an explicit clinical syndrome alert banner.</li>
  <li>Click <strong><code>Export .ipynb</code></strong> to download a reproducible Python Jupyter notebook pre-loaded with your triaged variants.</li>
</ol>

<figure class="manual-shot">
  <img src="assets/manual/04_vcf_clingen_acmg_twohit_triage.png" alt="Batch VCF Clinical Triage and Two-Hit DICER1 Alert" onclick="openManualLightbox(this)">
  <figcaption><strong>Figure 4.</strong> Client-side <code>GRCh38</code>/<code>GRCh37</code> <code>.VCF</code> triage engine illustrating compound <code>DICER1 Q84*</code> (<code>PVS1_LoF +8</code>) + <code>DICER1 E1705K</code> (<code>PP3_Strong+PM1 +6</code>) Two-Hit syndrome detection.</figcaption>
</figure>"""
    },
    {
        "num": "5",
        "id": "pancancer-deconfounding",
        "title": "Pan-Cancer Cohort Deconfounding and Syntenic Burden",
        "md": """### 5.1 Arm-Level CNA Inflation and Hypermutator Stratification

Naive pan-cancer summaries that count low-level `GISTIC2 = +-1` calls or sum tandem paralogues inflate apparent miRNA biogenesis alteration prevalence to **76.4%** pan-cancer (`Core-10 Broad`). Applying strict focal CNA (`GISTIC2 = +-2`) + coding somatic mutation criteria reduces true **Synteny-Aware Core-10 Strict Burden** to **20.87%** (`2,128 / 10,195` TCGA tumours; **18.08%** non-hypermutated), exposing massive arm-level passenger inflation at `8q24.3` (`AGO2` co-gained with *MYC* in `OV`, `UCS`, `BRCA`, `LIHC`) and `20q` (`XPO5` in `COADREAD`).

### 5.2 Exploring the 32-Cohort Matrix and Dumbbell Ranking

1. Open **Pan-Cancer** (`#tab-heatmap`):
   * **Cohort x Gene Matrix (`#pc-matrix`):** Switch metric modes between `Strict Focal +-2 + Coding Mut` (default), `Coding Somatic Mutation Only`, `Non-Hypermutated Strict`, and `Broad GISTIC2 != 0 (Inflated Comparison)`.
   * **32-Study Pathway Burden (`#pc-ranking`):** Compare `Core-10`, `Extended-12`, `Panel-14`, and hollow `Broad CNA` inflation lollipops side by side; use `Live Ranking & Layers` to sort by inflation delta or exclude small studies (`N < 100`).
   * **Co-Occurrence & Exclusivity (`#pc-codes`):** Inspect exact Fisher/BH-FDR co-alteration odds ratios, distinguishing true biological mutual exclusivity from tandem `1p34.3` (`AGO1/3/4`) and `18q21.1` (`SMAD2/4`) chromosomal co-deletion.

### 5.3 Deconfounding Your Own Cohort (`#pc-custom`)

Switch to **Deconfound Custom Cohort (`#pc-custom`)** (or run `python3 scripts/standalone_profiler.py deconfound --input cohort.tsv`) to upload any cBioPortal, GISTIC2, or institutional sample-by-gene table. The engine removes `GISTIC2 = +-1` shallow arm noise, flags `TMB >= 10 mut/Mb` hypermutator passenger calls, collapses syntenic `1p34.3` and `18q21.1` double-counting, and exports patient-level deconfounded flags as `.CSV` or `.SVG`.

![32-Cohort Synteny-Aware Pathway Burden vs Arm-Level CNA Inflation](docs/assets/manual/05_pancancer_synteny_pathway_burden.png)
*Figure 5. Interactive 32-cohort synteny-aware pathway burden plot (`#pc-ranking`) contrasting strict `Core-10` (crimson), `Extended-12` (amber), and `Panel-14` (blue) patient frequencies against broad `GISTIC2 != 0` arm-level passenger inflation (hollow grey circles).*""",
        "html": """<h3 id="pancan-inflation">5.1 Arm-Level CNA Inflation and Hypermutator Stratification</h3>
<p>Unfiltered queries that include shallow <code>GISTIC2 = &plusmn;1</code> arm gains/losses or sum tandem paralogues inflate apparent miRNA pathway prevalence to <strong>76.4%</strong> pan-cancer (<code>Core-10 Broad</code>). Restricting to focal <code>GISTIC2 = &plusmn;2</code> + coding somatic mutations establishes a <strong>Synteny-Aware Core-10 Strict Burden</strong> of <strong>20.87%</strong> (<code>2,128 / 10,195</code> TCGA tumours; <strong>18.08%</strong> in non-hypermutated tumours), isolating chr8q (<code>AGO2</code>) and chr20q (<code>XPO5</code>) aneuploidy artefacts.</p>

<h3 id="pancan-views">5.2 Exploring the 32-Cohort Matrix and Dumbbell Ranking</h3>
<ul>
  <li><strong>Cohort &times; Gene Matrix (<code>#pc-matrix</code>):</strong> Toggle between <code>Strict Focal &plusmn;2 + Coding Mut</code>, <code>Coding Somatic Mutation Only</code>, <code>Non-Hypermutated Strict</code>, and <code>Broad GISTIC2 &ne; 0</code>.</li>
  <li><strong>32-Study Pathway Burden (<code>#pc-ranking</code>):</strong> Compare <code>Core-10</code>, <code>Extended-12</code>, <code>Panel-14</code>, and hollow <code>Broad CNA</code> inflation markers; use <code>Live Ranking &amp; Layers</code> to sort by inflation magnitude or filter <code>N &lt; 100</code> cohorts.</li>
  <li><strong>Co-Occurrence &amp; Exclusivity (<code>#pc-codes</code>):</strong> Separate functional mutual exclusivity from syntenic <code>1p34.3</code> (<code>AGO1/3/4</code>) and <code>18q21.1</code> (<code>SMAD2/4</code>) co-deletions.</li>
</ul>

<h3 id="pancan-custom">5.3 Deconfounding Your Own Cohort (<code>#pc-custom</code>)</h3>
<p>Open <strong>Deconfound Custom Cohort</strong> (or run <code>python3 scripts/standalone_profiler.py deconfound --input cohort.tsv</code>) to process any institutional or cBioPortal sample-by-gene TSV/CSV. The engine strips shallow <code>|GISTIC2| = 1</code> calls, stratifies <code>TMB &ge; 10 mut/Mb</code> hypermutators, collapses tandem <code>1p34.3</code> and <code>18q21.1</code> hits per patient, and exports clean per-sample indicators.</p>

<figure class="manual-shot">
  <img src="assets/manual/05_pancancer_synteny_pathway_burden.png" alt="32-Cohort Synteny-Aware Pathway Burden Plot" onclick="openManualLightbox(this)">
  <figcaption><strong>Figure 5.</strong> 32-cohort synteny-aware pathway burden ranking (<code>#pc-ranking</code>) contrasting strict <code>Core-10</code> (crimson), <code>Extended-12</code> (amber), and <code>Panel-14</code> (blue) frequencies against broad <code>GISTIC2 &ne; 0</code> arm-level inflation (hollow circles).</figcaption>
</figure>"""
    },
    {
        "num": "6",
        "id": "small-rna-kinetics-tdmd",
        "title": "Small-RNA Cleavage (5p:3p), Kinetic mRNA Half-Life and ZSWIM8 TDMD",
        "md": """### 6.1 Within-Hairpin `5p:3p` Strand Ratio vs *AGO2*-Dependent `miR-451a` Control

In **Small-RNA -> Functional Benchmarks (`#mir-bench`)** and **DICER1 Domain Series (`#mir-dicer`)**, endogenous catalytic impairment is quantified across `N = 9,578` TCGA tumours using the batch-corrected within-hairpin ratio across `192` canonical duplexes (Eq. `F8`):

$$S_{\\text{5p:3p}}(s) = \\frac{1}{|\\mathcal{D}|}\\sum_{d \\in \\mathcal{D}} \\log_2\\!\\left(\\frac{\\text{RPM}_{d,\\text{5p}}(s) + 1}{\\text{RPM}_{d,\\text{3p}}(s) + 1}\\right)$$

* **Selective `5p` Collapse in *DICER1* RNase IIIb Pocket Mutants:** Tumours with 3D RNase IIIb active-pocket mutations exhibit a `-0.59 log2` collapse in `5p:3p` ratio ($p = 1.46 \\times 10^{-15}$), whereas likely benign *DICER1* missense calls show zero shift ($p = 0.35$).
* **Internal Negative Control (`hsa-miR-451a`):** Because `pre-miR-451a` (`42 nt` stem) bypasses Dicer completely and is cleaved by **AGO2 catalytic slicer**, `miR-451a - miR-144` remains invariant ($p = 0.97$) in *DICER1* RNase IIIb mutants.

### 6.2 Kinetic mRNA Half-Life ($t_{1/2}$) Decay and Lineage/*cis*-CNA Deconfounding (Eq. `F20`)

Steady-state tumour `miRNA x mRNA` correlations are confounded by tissue lineage programmes and host-gene copy-number gains/losses. In **Small-RNA -> Kinetic Half-Life & TDMD (`#mir-tdmd`)**, miRBioGenAtlas integrates **21,324 calibrated human metabolic-labeling mRNA half-lives** (Saluki 4sU/TimeLapse-seq compendium; Agarwal & Kelley, *Genome Biol.* 2022) with **TargetScan `v8.0` conserved `3'UTR` seed counts** across `N = 9,353` dual-profiled TCGA tumours, applying Frisch-Waugh-Lovell residualisation against both **32 cancer-type lineage intercepts** ($\\alpha_{c(i)}$) and **target-locus *cis*-`log2CNA`** ($\\gamma \\cdot \\text{CNA}_{g,i}$):

$$y_{g,i}^{\\perp} = \\log_2(\\text{RSEM}_{g,i}+1) - \\hat{\\alpha}_{c(i)} - \\hat{\\gamma}_g\\,\\text{CNA}_{g,i}, \\qquad t_{1/2,\\text{eff}}(m) = \\frac{\\ln 2}{k_{\\text{deg},0} + \\Delta k_{\\text{miRNA}}(m)}$$

> **Tip:** Why does `MYC` (`7` conserved `let-7` sites) show almost zero steady-state mRNA shift ($r_{\\text{deconf}} = +0.015$, $p = 0.153$) while `ZEB1` (`r = -0.299`, $p = 3.2 \\times 10^{-201}$, $t_{1/2}: 2.68\\text{ h} \\to 1.44\\text{ h}$) and `HMGA2`/`IGF2BP1` collapse steeply? Because `MYC` has an ultra-short basal half-life ($t_{1/2} = 1.18\\text{ h}$, intrinsic $k_{\\text{deg},0} = 0.59\\text{ h}^{-1}$), so additive Ago2-RISC deadenylation represents a small fractional perturbation compared to transcriptionally buffered promoter bursts. All `13/13` moderate-to-long half-life `5p`/`3p` seed targets remain significantly negative after lineage + *cis*-CNA deconfounding.

![Saluki Metabolic-Labeling mRNA Half-Life Shifts and 3'UTR Seed Architecture](docs/assets/manual/06_kinetic_mrna_halflife_decay.png)
*Figure 6. Kinetic mRNA half-life decay panel (`#kinetic-hl-svg`) showing (A) lineage- and `cis`-CNA-deconfounded half-life shifts ($t_{1/2}$, hours) across 15 canonical `miRNA -> target` benchmarks and (B) basal human 4sU half-life vs TargetScan `v8.0` conserved `3'UTR` seed sites across 126 biogenesis, TDMD, and target transcripts.*

### 6.3 Mature miRNA Turnover: `ZSWIM8` and Endogenous Trigger-RNA TDMD (Eq. `F21`)

Whereas `DICER1` RNase IIIb hotspots collapse `5p` strands globally across all duplexes, **Target-Directed miRNA Degradation (TDMD)** destroys specific mature guide strands post-biogenesis when extensively base-paired `3'` trigger RNAs recruit the **ZSWIM8-CUL3-ELOB/C** ubiquitin ligase to polyubiquitinate Argonaute, exposing the guide miRNA while leaving the co-transcribed passenger (`*`) strand intact:

$$\\Delta_{\\text{TDMD}}(g,p^*) = \\text{median}_{\\text{Trigger}^{\\text{high}} \\cap \\text{ZSWIM8}^{\\text{WT}}}\\!\\left[\\log_2\\frac{\\text{RPM}_g+1}{\\text{RPM}_{p^*}+1}\\right] - \\text{median}_{\\text{Trigger}^{\\text{low}}}\\!\\left[\\log_2\\frac{\\text{RPM}_g+1}{\\text{RPM}_{p^*}+1}\\right]$$

All five canonical mammalian TDMD substrates (`NREP -> miR-29b-3p`, `CYRANO/OIP5-AS1 -> miR-7-5p`, `SERPINE1 -> miR-30c-5p`, `BCL2L11 -> miR-221-3p / miR-222-3p`) show highly significant selective guide depletion across `9,353` TCGA tumours ($p = 6.95 \\times 10^{-10}$ to $5.23 \\times 10^{-69}$) with partial rescue upon `10q22.2 ZSWIM8` deletion or somatic LoF (amber diamonds in Figure 7), whereas non-TDMD `let-7a-5p` negative controls show no depletion.

![ZSWIM8 and Endogenous Trigger-RNA TDMD Guide:Passenger Depletion Benchmarks](docs/assets/manual/07_zswim8_tdmd_guide_depletion.png)
*Figure 7. Mature miRNA TDMD surveillance plot (`#tdmd-zswim8-svg`) showing selective within-hairpin `Guide : Passenger (*)` depletion under high endogenous trigger RNA expression and partial rescue (amber diamonds) in `10q22.2 ZSWIM8`-depleted tumours.*

### 6.4 Scoring Custom Small-RNA Matrices & Offline Hypergeometric ORA (`#mir-custom`)

Open **Small-RNA -> Score Custom miRNA & ORA (`#mir-custom`)** (or use `scripts/standalone_profiler.py mirna` / `enrich`):
1. Upload or paste a `miRNA_ID x Sample` RPM or raw-count matrix (`.tsv` or `.csv`). The scorer automatically merges split-locus miRBase precursors (`hsa-mir-7-1-3p` + `hsa-mir-7-2-3p` -> `hsa-mir-7`), projects each sample onto the empirical **`N = 9,578` TCGA `5p:3p` distribution**, checks the `miR-451a - miR-144` slicer control, and flags selective single-hairpin **TDMD guide depletion**.
2. Below the small-RNA scorer, paste any differential mRNA gene list into the **Offline Hypergeometric Regulon ORA** box to compute exact log-gamma hypergeometric *p*-values, Benjamini-Hochberg FDR, and **median Saluki target mRNA half-life ($t_{1/2}$, h)** across `19` curated miRNA/biogenesis/TDMD gene sets (`docs/api/v2/miRBioGenAtlas_gene_sets.gmt`).

![Standalone User Small-RNA Scorer Projected Onto N = 9,578 TCGA Reference](docs/assets/manual/08_standalone_mirna_scorer_overlay.png)
*Figure 8. Client-side small-RNA cleavage and TDMD scorer (`#mir-custom`) projecting user transcriptomes onto the `N = 9,578` TCGA reference histogram and flagging `CYRANO`/`NREP`/`SERPINE1` TDMD guide depletion.*""",
        "html": """<h3 id="mirna-cleavage">6.1 Within-Hairpin <code>5p:3p</code> Strand Ratio vs <i>AGO2</i>-Dependent <code>miR-451a</code> Control</h3>
<p>In <strong>Small-RNA &rarr; Functional Benchmarks (<code>#mir-bench</code>)</strong> and <strong>DICER1 Domain Series (<code>#mir-dicer</code>)</strong>, catalytic asymmetric cleavage is quantified across <code>N = 9,578</code> TCGA tumours using the mean within-hairpin log<sub>2</sub> ratio across <code>192</code> canonical duplexes (Eq. <code>F8</code>):</p>
<div class="arch-math">$$S_{\\text{5p:3p}}(s) = \\frac{1}{|\\mathcal{D}|}\\sum_{d \\in \\mathcal{D}} \\log_2\\!\\left(\\frac{\\text{RPM}_{d,\\text{5p}}(s) + 1}{\\text{RPM}_{d,\\text{3p}}(s) + 1}\\right)$$</div>
<ul>
  <li><strong>Selective <code>5p</code> Collapse in <i>DICER1</i> RNase IIIb Mutants:</strong> Tumours harbouring 3D RNase IIIb pocket mutations exhibit a <code>&minus;0.59 log2</code> shift (<i>p</i> = 1.46 &times; 10<sup>&minus;15</sup>), whereas likely benign <i>DICER1</i> missense variants remain indistinguishable from wild-type (<i>p</i> = 0.35).</li>
  <li><strong>Internal Slicer Control (<code>hsa-miR-451a</code>):</strong> Because <code>pre-miR-451a</code> bypasses Dicer and requires <strong>AGO2</strong> endonucleolytic slicing, <code>miR-451a &minus; miR-144</code> stays flat (<i>p</i> = 0.97) in <i>DICER1</i> RNase IIIb mutants.</li>
</ul>

<h3 id="mirna-halflife">6.2 Kinetic mRNA Half-Life (<i>t</i><sub>1/2</sub>) Decay and Lineage/<i>cis</i>-CNA Deconfounding (Eq. <code>F20</code>)</h3>
<p>Raw tumour <code>miRNA &times; mRNA</code> correlations conflate post-transcriptional decay with tissue-of-origin lineage programmes and local copy-number changes. In <strong>Small-RNA &rarr; Kinetic Half-Life &amp; TDMD (<code>#mir-tdmd</code>)</strong>, the atlas pairs <strong>21,324 calibrated human metabolic-labeling mRNA half-lives</strong> (Saluki 4sU/TimeLapse-seq compendium; Agarwal &amp; Kelley, <i>Genome Biol.</i> 2022) with <strong>TargetScan <code>v8.0</code> conserved <code>3'UTR</code> seed counts</strong> across <code>N = 9,353</code> dual-profiled TCGA tumours, regressing out 32 cancer-type intercepts (&alpha;<sub><i>c</i></sub>) and target-gene <i>cis</i>-<code>log2CNA</code> (&gamma;<sub><i>g</i></sub>):</p>
<div class="arch-math">$$y_{g,i}^{\\perp} = \\log_2(\\text{RSEM}_{g,i}+1) - \\hat{\\alpha}_{c(i)} - \\hat{\\gamma}_g\\,\\text{CNA}_{g,i}, \\qquad t_{1/2,\\text{eff}}(m) = \\frac{\\ln 2}{k_{\\text{deg},0} + \\Delta k_{\\text{miRNA}}(m)}$$</div>

<div class="arch-box arch-tip">
  <div class="arch-box-title">Tip</div>
  <p>Why does <code>MYC</code> (<code>7</code> conserved <code>let-7</code> seed sites) exhibit a near-zero steady-state mRNA correlation (<i>r</i><sub>deconf</sub> = +0.015, <i>p</i> = 0.153) while <code>ZEB1</code> (<i>r</i> = &minus;0.299, <i>p</i> = 3.2 &times; 10<sup>&minus;201</sup>, <i>t</i><sub>1/2</sub>: 2.68 h &rarr; 1.44 h) and <code>HMGA2</code>/<code>IGF2BP1</code> drop sharply? <code>MYC</code> mRNA turns over rapidly at baseline (<i>t</i><sub>1/2</sub> = 1.18 h, intrinsic <i>k</i><sub>deg,0</sub> = 0.59 h<sup>&minus;1</sup>), rendering steady-state mRNA levels insensitive to moderate RISC deadenylation increments compared with stable mesenchymal/oncofetal transcripts (<i>t</i><sub>1/2</sub> = 2.7 - 19.6 h).</p>
</div>

<figure class="manual-shot">
  <img src="assets/manual/06_kinetic_mrna_halflife_decay.png" alt="Kinetic mRNA Half-Life Decay and 3'UTR Seed Architecture" onclick="openManualLightbox(this)">
  <figcaption><strong>Figure 6.</strong> Kinetic mRNA half-life decay panel (<code>#kinetic-hl-svg</code>) displaying (A) lineage- and <i>cis</i>-CNA-deconfounded half-life shifts (<i>t</i><sub>1/2</sub>, hours) across 15 benchmarks and (B) human 4sU mRNA half-life vs TargetScan <code>v8.0</code> conserved <code>3'UTR</code> seed counts across 126 transcripts.</figcaption>
</figure>

<h3 id="mirna-tdmd">6.3 Mature miRNA Turnover: <code>ZSWIM8</code> and Endogenous Trigger-RNA TDMD (Eq. <code>F21</code>)</h3>
<p>Whereas <i>DICER1</i> RNase IIIb mutations collapse <code>5p</code> strands globally, <strong>Target-Directed miRNA Degradation (TDMD)</strong> selectively eliminates individual mature guide strands when extensively paired endogenous trigger RNAs recruit the <strong>ZSWIM8-CUL3-ELOB/C</strong> E3 ubiquitin ligase to degrade Argonaute while sparing the co-processed passenger (<code>*</code>) strand:</p>
<div class="arch-math">$$\\Delta_{\\text{TDMD}}(g,p^*) = \\text{median}_{\\text{Trigger}^{\\text{high}} \\cap \\text{ZSWIM8}^{\\text{WT}}}\\!\\left[\\log_2\\frac{\\text{RPM}_g+1}{\\text{RPM}_{p^*}+1}\\right] - \\text{median}_{\\text{Trigger}^{\\text{low}}}\\!\\left[\\log_2\\frac{\\text{RPM}_g+1}{\\text{RPM}_{p^*}+1}\\right]$$</div>
<p>All five canonical human TDMD triggers (<code>NREP &rarr; miR-29b-3p</code>, <code>OIP5-AS1/CYRANO &rarr; miR-7-5p</code>, <code>SERPINE1 &rarr; miR-30c-5p</code>, <code>BCL2L11 &rarr; miR-221-3p / miR-222-3p</code>) exhibit steep guide-to-passenger depletion across <code>9,353</code> TCGA tumours (<i>p</i> = 6.95 &times; 10<sup>&minus;10</sup> to 5.23 &times; 10<sup>&minus;69</sup>) and partial rescue upon <code>10q22.2 ZSWIM8</code> loss (amber diamonds in Figure 7).</p>

<figure class="manual-shot">
  <img src="assets/manual/07_zswim8_tdmd_guide_depletion.png" alt="ZSWIM8 and Trigger-RNA TDMD Benchmarks" onclick="openManualLightbox(this)">
  <figcaption><strong>Figure 7.</strong> Mature miRNA TDMD surveillance plot (<code>#tdmd-zswim8-svg</code>) showing within-hairpin <code>Guide : Passenger (*)</code> depletion shifts and <code>10q22.2 ZSWIM8</code>-loss rescue diamonds.</figcaption>
</figure>

<h3 id="mirna-custom">6.4 Scoring Custom Small-RNA Matrices &amp; Offline Hypergeometric ORA (<code>#mir-custom</code>)</h3>
<p>In <strong>Small-RNA &rarr; Score Custom miRNA &amp; ORA (<code>#mir-custom</code>)</strong> (mirrored in CLI by <code>scripts/standalone_profiler.py mirna</code> and <code>enrich</code>):</p>
<ol>
  <li>Paste or upload a <code>miRNA_ID &times; Sample</code> matrix (<code>.tsv</code>/<code>.csv</code>). Split-locus paralogue stems (such as <code>hsa-mir-7-1-3p</code> + <code>hsa-mir-7-2-3p</code>) are automatically consolidated onto their canonical stem, scored against the empirical <code>N = 9,578</code> TCGA distribution, checked for <code>miR-451a</code> slicer integrity, and screened for single-hairpin TDMD guide depletion.</li>
  <li>Run exact offline log-gamma hypergeometric enrichment (<code>BH-FDR</code>) on any differential gene list across all <code>19</code> curated regulons and machinery sets, complete with median Saluki target mRNA half-life (<i>t</i><sub>1/2</sub>, h) annotation.</li>
</ol>

<figure class="manual-shot">
  <img src="assets/manual/08_standalone_mirna_scorer_overlay.png" alt="Standalone User Small-RNA Scorer Overlay" onclick="openManualLightbox(this)">
  <figcaption><strong>Figure 8.</strong> Standalone small-RNA cleavage and TDMD scorer (<code>#mir-custom</code>) overlaying user samples onto <code>N = 9,578</code> TCGA transcriptomes and reporting per-sample TDMD guide depletion.</figcaption>
</figure>"""
    },
    {
        "num": "7",
        "id": "clinical-survival-mtb",
        "title": "Clinical Survival, HRD Scar and Preclinical Multi-Omics Explorer",
        "md": """### 7.1 Kaplan-Meier Survival Scrubber and Multivariable Breslow Cox Regression (`#clin-surv`)

Unstratified pan-cancer survival curves create severe Simpson's paradox artefacts whenever an alteration is enriched in aggressive histologies (for example `AGO2 +2` in `OV` or `LIN28B` reactivation in `ESCA`/`OV`). In **Clinical & Biology -> Survival & HRD (`#clin-surv`)**:
* Every cohort (`S1` through `S9` in TCGA-CDR `OS`/`DSS`/`PFI`, plus independent `MSK-IMPACT` `OS` cohorts) is evaluated via **cancer-type-stratified Mantel-Haenszel log-rank** and **multivariable Breslow Cox proportional hazards** adjusting simultaneously for **age at diagnosis, biological sex, AJCC pathological stage, and hypermutator status** (Eq. `F18`-`F19`).
* Move your cursor horizontally across Panel A (or drag `Time Cursor`) to read exact survival probabilities `S(t)` and absolute survival differences `Delta Survival(t)` at any follow-up horizon (`6m` to `120m`), and click any row in Panel B to load its paired Kaplan-Meier step curve and Greenwood 95% confidence ribbon.

![Kaplan-Meier Live Survival Scrubber and Paired Multivariable Cox Forest Plot](docs/assets/manual/09_kaplan_meier_scrubber_and_cox_forest.png)
*Figure 9. Interactive Kaplan-Meier survival scrubber (`60m` cursor readout) with Greenwood 95% CI ribbons and number-at-risk table paired with cancer-type-stratified vs multivariable Breslow Cox hazard ratios (`#clin-surv`).*

### 7.2 8q24.3 `AGO2` Amplification, HRD Scar, and 266-Drug Pharmacogenomics (`#clin-drug`)

* **HRD Scar Coupling (`#hrd-gistic-plot`):** Focal `AGO2 +2` amplification tracks homologous recombination deficiency (`HRD` median `32.0` vs `13.0` diploid; $p = 3.23 \\times 10^{-128}$), consistent with both Rad51/small-RNA DSB repair coupling and chr8q24 co-amplification in `BRCA1/2`-deficient high-grade serous carcinomas. Use the live `HRD Scar Cutoff` slider (clinical reference `>= 42`) to inspect `% >= cutoff` per `GISTIC2` state.
* **DepMap Collateral Vulnerability & 266-Compound Screen (`#clin-drug`):** Homozygous/hemizygous `1p34.3` *AGO1/3/4* co-deletion increases *AGO2* CRISPR dependency (`DepMap Chronos` $p = 5.4 \\times 10^{-4}$). Across `224,202` `CCLE/GDSC` dose-response curves (`266` oncology drugs), lineage-residualised $\\ln(\\text{IC}_{50})$ values prevent haematopoietic/solid-tumour baseline IC50 differences from masquerading as biomarker hits.

### 7.3 Preclinical Multi-Omics & Cell-Line Pharmacogenomic Explorer (`#clin-mtb`)

Open **Clinical & Biology -> Preclinical Multi-Omics (`#clin-mtb`)** to integrate coding variants (`.VCF`/HGVS), focal CNAs (`LIN28B_GAIN`, `AGO2_AMP_1P34_DEL`), `LIN28A/B` Z-score, `5p:3p` cleavage ratio, and `HRD` score for non-clinical research hypothesis generation, returning:
1. Variant-level `ClinGen SVI` ACMG point classification and Two-Hit *DICER1* screening.
2. Multivariable prognostic context, `1p34.3 -> AGO2` synthetic-lethality status, and `HRD` context.
3. Top lineage-deconfounded *in vitro* cell-line sensitivities from the `266`-compound GDSC/CCLE screen, exportable as `.JSON` or `.SVG`.

> **Warning:** **Non-Therapeutic Research Use Only.** `ClinGen SVI` computational point calibrations (`PP3`/`BP4`/`PM1`), survival hazard ratios, and *in vitro* cell-line `IC50` associations in miRBioGenAtlas are intended strictly for basic and preclinical research hypothesis generation and must never be used in a clinical therapeutic setting.

![Preclinical Multi-Omics and Cell-Line Pharmacogenomic Explorer](docs/assets/manual/10_patient_mtb_and_pharmacogenomics.png)
*Figure 10. Preclinical Multi-Omics and Cell-Line Pharmacogenomic Explorer (`#clin-mtb`) integrating `DROSHA E1147K` (`PP3_Strong+PM1`), `6q16.3 LIN28B` gain, prognostic Cox context, and matched lineage-deconfounded compound sensitivities.*""",
        "html": """<h3 id="clin-survival">7.1 Kaplan-Meier Survival Scrubber and Multivariable Breslow Cox Regression (<code>#clin-surv</code>)</h3>
<p>Pooling heterogeneous tumour types into unstratified pan-cancer survival curves introduces Simpson's paradox whenever an alteration concentrates in lethal histologies. In <strong>Clinical &amp; Biology &rarr; Survival &amp; HRD (<code>#clin-surv</code>)</strong>:</p>
<ul>
  <li>All TCGA-CDR (<code>OS</code>/<code>DSS</code>/<code>PFI</code>) and <code>MSK-IMPACT</code> (<code>OS</code>) benchmarks are evaluated using both <strong>cancer-type-stratified Mantel-Haenszel log-rank</strong> and <strong>multivariable Breslow Cox proportional hazards</strong> adjusting simultaneously for <strong>age, sex, AJCC stage, and hypermutator status</strong> (Eq. <code>F18</code>-<code>F19</code>).</li>
  <li>Move the pointer across Panel A (or scrub <code>Time Cursor</code>) to read exact <code>S(t)</code> and <code>&Delta;Survival(t)</code> at any follow-up month (<code>6m..120m</code>); click any row in Panel B to load its corresponding Kaplan-Meier curve.</li>
</ul>

<figure class="manual-shot">
  <img src="assets/manual/09_kaplan_meier_scrubber_and_cox_forest.png" alt="Kaplan-Meier Survival Scrubber and Multivariable Cox Forest Plot" onclick="openManualLightbox(this)">
  <figcaption><strong>Figure 9.</strong> Interactive Kaplan-Meier survival scrubber (at <code>60m</code> follow-up) with Greenwood 95% CIs and risk table paired with stratified vs multivariable Breslow Cox hazard ratios (<code>#clin-surv</code>).</figcaption>
</figure>

<h3 id="clin-drug">7.2 8q24.3 <code>AGO2</code> Amplification, HRD Scar, and 266-Drug Pharmacogenomics (<code>#clin-drug</code>)</h3>
<ul>
  <li><strong>HRD Genomic Scar (<code>#hrd-gistic-plot</code>):</strong> Focal <code>AGO2 +2</code> amplification associates strongly with homologous recombination deficiency (median HRD <code>32.0</code> vs <code>13.0</code> diploid; <i>p</i> = 3.23 &times; 10<sup>&minus;128</sup>). Drag the live <code>HRD Scar Cutoff</code> slider (clinical threshold <code>&ge; 42</code>) to recompute HRD positivity per <code>GISTIC2</code> class.</li>
  <li><strong>DepMap &amp; GDSC/CCLE Pharmacogenomics (<code>#clin-drug</code>):</strong> <code>1p34.3</code> <i>AGO1/3/4</i> co-loss heightens <i>AGO2</i> CRISPR dependency (<i>p</i> = 5.4 &times; 10<sup>&minus;4</sup>), and all <code>266</code> oncology compounds (<code>224,202</code> curves) are tested on lineage-deconfounded <code>ln(IC50)</code> residuals.</li>
</ul>

<h3 id="clin-mtb">7.3 Preclinical Multi-Omics &amp; Cell-Line Pharmacogenomic Explorer (<code>#clin-mtb</code>)</h3>
<p>Open <strong>Clinical &amp; Biology &rarr; Preclinical Multi-Omics (<code>#clin-mtb</code>)</strong> to combine coding variants, focal CNA state, <code>LIN28A/B</code> expression Z-score, <code>5p:3p</code> cleavage shift, and HRD scar into an integrated non-clinical variant/prognostic/cell-line pharmacogenomic summary exportable as <code>.JSON</code> or <code>.SVG</code>.</p>

<div class="arch-box arch-warning">
  <div class="arch-box-title">Warning (Non-Therapeutic Research Use Only)</div>
  <p><code>ClinGen SVI</code> computational point calibrations (<code>PP3</code>/<code>BP4</code>/<code>PM1</code>), survival hazard ratios, and <i>in vitro</i> cell-line <code>IC50</code> sensitivities in miRBioGenAtlas are provided strictly for preclinical research and hypothesis generation and must never be used for clinical therapy selection.</p>
</div>

<figure class="manual-shot">
  <img src="assets/manual/10_patient_mtb_and_pharmacogenomics.png" alt="Preclinical Multi-Omics and Cell-Line Pharmacogenomic Explorer" onclick="openManualLightbox(this)">
  <figcaption><strong>Figure 10.</strong> Preclinical Multi-Omics and Cell-Line Pharmacogenomic Explorer (<code>#clin-mtb</code>) integrating <code>DROSHA E1147K</code> (<code>PP3_Strong+PM1</code>), <code>6q16.3 LIN28B</code> gain, multivariable survival context, and lineage-deconfounded cell-line compound sensitivities.</figcaption>
</figure>"""
    },
    {
        "num": "8",
        "id": "cli-reference",
        "title": "Command-Line Interface Reference (man Style)",
        "md": """Both command-line utilities execute offline with zero external Python dependencies and emit machine-readable JSON for Snakemake, Nextflow, or shell pipelines.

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
```""",
        "html": """<p>Both CLI tools execute 100% offline using only the Python standard library and output structured JSON for integration into Nextflow, Snakemake, WDL, or shell pipelines.</p>

<h3 id="cli-query">8.1 <code>scripts/query_variant.py</code> (213,940-Variant Lookup)</h3>
<p><strong>SYNOPSIS</strong></p>
<pre class="arch-code"><code>python3 scripts/query_variant.py [--json] &lt;GENE|VCF&gt; [VARIANT|HGVSc]
python3 scripts/query_variant.py [--json] --codon &lt;GENE&gt; &lt;CODON_POS&gt;</code></pre>
<p><strong>SUPPORTED GRAMMARS</strong></p>
<ul>
  <li><strong>1-letter / 3-letter HGVSp:</strong> <code>DICER1 E1705K</code> or <code>DICER1 p.Glu1705Lys</code></li>
  <li><strong>MANE Select cDNA HGVSc:</strong> <code>DROSHA c.3439G&gt;A</code> or <code>DICER1 c.5113G&gt;A</code></li>
  <li><strong>GRCh38 / GRCh37 VCF Coordinate:</strong> <code>chr14:95094139:C&gt;T</code> or <code>hg19:chr14:95560386:C&gt;T</code></li>
  <li><strong>19-AA Codon Saturation Scan:</strong> <code>--codon DICER1 1705</code></li>
</ul>
<p><strong>EXAMPLES</strong></p>
<pre class="arch-code"><code># Human-readable biophysical, 3D PDB distance, ClinVar, and TCGA summary
python3 scripts/query_variant.py DICER1 E1705K

# Resolve a minus-strand GRCh38 VCF coordinate directly to JSON
python3 scripts/query_variant.py chr14:95094139:C&gt;T --json

# Enumerate all 19 single-AA substitutions at DROSHA catalytic E1147
python3 scripts/query_variant.py --codon DROSHA 1147</code></pre>

<h3 id="cli-profiler">8.2 <code>scripts/standalone_profiler.py</code> (Deconfounder, Small-RNA &amp; ORA)</h3>
<p><strong>SYNOPSIS</strong></p>
<pre class="arch-code"><code>python3 scripts/standalone_profiler.py deconfound --input &lt;COHORT_TSV_OR_CSV&gt;
python3 scripts/standalone_profiler.py mirna      --input &lt;MIRNA_MATRIX_TSV_OR_CSV&gt;
python3 scripts/standalone_profiler.py enrich     --genes "&lt;GENE1,GENE2,...&gt;"</code></pre>
<p><strong>SUBCOMMANDS</strong></p>
<ul>
  <li><code>deconfound</code>: Removes <code>|GISTIC2| = 1</code> arm-level passenger CNAs, flags <code>TMB &ge; 10 mut/Mb</code> hypermutators, collapses syntenic <code>1p34.3</code> (<code>AGO1/3/4</code>) and <code>18q21.1</code> (<code>SMAD2/4</code>) clusters, and writes JSON to <code>stdout</code>.</li>
  <li><code>mirna</code>: Computes within-hairpin <code>5p:3p</code> duplex <code>log2</code> ratios, empirical <code>N = 9,578</code> TCGA percentiles, <code>miR-451a &minus; miR-144</code> AGO2-slicer controls, and single-hairpin <code>ZSWIM8</code> TDMD guide-depletion flags as JSON.</li>
  <li><code>enrich</code>: Runs exact log-gamma hypergeometric enrichment (<code>BH-FDR</code>) across <code>19</code> curated miRNA/biogenesis/TDMD regulons with median Saluki mRNA half-life (<i>t</i><sub>1/2</sub>, h) annotations.</li>
</ul>
<pre class="arch-code"><code># Score an institutional small-RNA RPM matrix
python3 scripts/standalone_profiler.py mirna --input my_smallrna_rpm.tsv &gt; mirna_scores.json

# Test upregulated mRNAs for de-repressed 5p let-7 target enrichment
python3 scripts/standalone_profiler.py enrich --genes "HMGA2,IGF2BP1,IGF2BP2,IGF2BP3,LIN28B,NRAS"</code></pre>"""
    },
    {
        "num": "9",
        "id": "schemas-and-api",
        "title": "Input File Schemas and Static REST JSON/GMT API (v2)",
        "md": """### 9.1 Input File Format Specifications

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
```""",
        "html": """<h3 id="schemas-files">9.1 Input File Format Specifications &amp; Downloadable Sample Data</h3>
<p>Downloadable reference input files are provided so users can verify exact column and delimiter conventions prior to uploading their own data:</p>
<ol>
  <li><strong>Mendelian, Cellular &amp; Somatic <code>.VCF</code> (<code>#exp-batch</code> &middot; <a href="examples/sample_variants_grch38.vcf" download><code>examples/sample_variants_grch38.vcf</code></a>):</strong> Uncompressed <code>VCFv4.1</code>/<code>v4.2</code> (<code>#CHROM POS ID REF ALT ...</code>) in <code>GRCh38</code> or <code>GRCh37</code>/<code>hg19</code>, or line-separated <code>chr:pos:ref&gt;alt</code> / <code>HGVSc</code> / <code>HGVSp</code> strings.</li>
  <li><strong>Custom Cohort CNA + Mutation Table (<code>#pc-custom</code> &middot; <a href="examples/sample_cohort_cna_mut.tsv" download><code>examples/sample_cohort_cna_mut.tsv</code></a>):</strong> TSV or CSV containing:
    <ul>
      <li><code>sampleId</code> (aliases: <code>Sample_ID</code>, <code>sample</code>)</li>
      <li><code>geneSymbol</code> (aliases: <code>Gene</code>, <code>Hugo_Symbol</code>)</li>
      <li><code>gistic2</code> discrete value in <code>{-2, -1, 0, 1, 2}</code> (aliases: <code>CNA</code>, <code>gistic2DiscreteCNA</code>)</li>
      <li><code>nonsynMut</code> indicator or variant label (aliases: <code>Mutation</code>, <code>nonsynMutationCount</code>)</li>
      <li>Optional <code>tmb</code> in <code>mut/Mb</code> or binary <code>isHypermutated</code></li>
    </ul>
  </li>
  <li><strong>Custom Mature Small-RNA Matrix (<code>#mir-custom</code> &middot; <a href="examples/sample_smallrna_rpm.tsv" download><code>examples/sample_smallrna_rpm.tsv</code></a>):</strong> Wide TSV or CSV with mature miRBase IDs in column 1 (<code>hsa-let-7a-5p</code>, <code>hsa-let-7a-3p</code>, <code>hsa-miR-7-5p</code>, <code>hsa-miR-7-1-3p</code>, <code>hsa-miR-451a</code>, ...) and linear RPM or read counts in columns <code>2..K</code>.</li>
  <li><strong>Target Gene List for Offline Hypergeometric ORA (<code>#mir-custom</code> &middot; <a href="examples/sample_target_genes.txt" download><code>examples/sample_target_genes.txt</code></a>):</strong> Newline-, space-, or comma-separated HGNC human gene symbols.</li>
</ol>

<h3 id="schemas-api">9.2 Web Services Directory (<code>/api/v2/</code>) &amp; Modifiable Python Template Script</h3>
<p>All 21 static CORS-open endpoints are served over HTTPS from <code>https://siddugayam.github.io/miRBioGenAtlas/api/v2/</code> with zero login or rate limits. Download the modifiable Python 3 client template directly at <a href="examples/mirbiogen_webservice_client.py" download><strong><code>examples/mirbiogen_webservice_client.py</code></strong></a>.</p>
<table class="wikitable">
  <thead>
    <tr><th>Access URL (Relative to <code>https://siddugayam.github.io/miRBioGenAtlas/</code>)</th><th>Description</th></tr>
  </thead>
  <tbody>
    <tr><td><a href="api/v2/index.json"><code>api/v2/index.json</code></a></td><td>Service directory, version manifest (<code>v2.0.2</code>), and Zenodo DOI</td></tr>
    <tr><td><a href="api/v2/panel.json"><code>api/v2/panel.json</code></a></td><td>15-gene MANE Select metadata, Cryo-EM/X-ray PDB IDs, <code>gnomAD v4</code> constraint, and <code>GTEx</code> &tau;</td></tr>
    <tr><td><a href="api/v2/pancancer.json"><code>api/v2/pancancer.json</code></a></td><td>32-study synteny-aware pathway burden and <code>480</code> gene-study alteration frequencies</td></tr>
    <tr><td><a href="api/v2/kinetic_decay_and_tdmd.json"><code>api/v2/kinetic_decay_and_tdmd.json</code></a></td><td><code>126</code>-gene Saluki 4sU half-life catalog, <code>15</code> kinetic decay benchmarks, and <code>8</code> <code>ZSWIM8</code> TDMD benchmarks</td></tr>
    <tr><td><a href="api/v2/pediatric_and_drugs.json"><code>api/v2/pediatric_and_drugs.json</code></a></td><td><code>3,511</code>-sample pediatric replication and <code>266</code>-compound GDSC/CCLE cell-line pharmacogenomic benchmarks</td></tr>
    <tr><td><a href="api/v2/miRBioGenAtlas_gene_sets.gmt"><code>api/v2/miRBioGenAtlas_gene_sets.gmt</code></a></td><td>MSigDB/GSEA/<code>fgsea</code>-ready <code>.GMT</code> gene sets (<code>19</code> biogenesis, <code>5p</code>/<code>3p</code> regulon &amp; TDMD sets)</td></tr>
    <tr><td><code>api/v2/genes/&lt;GENE&gt;.json</code> (15 endpoints)</td><td>Per-gene <code>GRCh38</code>/<code>GRCh37</code> CDS exons, ClinVar P/LP assertions, somatic calls &amp; full codon biophysical track: <a href="api/v2/genes/DROSHA.json"><code>DROSHA</code></a>, <a href="api/v2/genes/DGCR8.json"><code>DGCR8</code></a>, <a href="api/v2/genes/XPO5.json"><code>XPO5</code></a>, <a href="api/v2/genes/DICER1.json"><code>DICER1</code></a>, <a href="api/v2/genes/TARBP2.json"><code>TARBP2</code></a>, <a href="api/v2/genes/PRKRA.json"><code>PRKRA</code></a>, <a href="api/v2/genes/AGO1.json"><code>AGO1</code></a>, <a href="api/v2/genes/AGO2.json"><code>AGO2</code></a>, <a href="api/v2/genes/AGO3.json"><code>AGO3</code></a>, <a href="api/v2/genes/AGO4.json"><code>AGO4</code></a>, <a href="api/v2/genes/LIN28A.json"><code>LIN28A</code></a>, <a href="api/v2/genes/LIN28B.json"><code>LIN28B</code></a>, <a href="api/v2/genes/SMAD2.json"><code>SMAD2</code></a>, <a href="api/v2/genes/SMAD4.json"><code>SMAD4</code></a>, <a href="api/v2/genes/TP53.json"><code>TP53</code></a></td></tr>
  </tbody>
</table>
<pre class="arch-code"><code># Download and run the modifiable Python Web-Services client template
curl -sLO https://siddugayam.github.io/miRBioGenAtlas/examples/mirbiogen_webservice_client.py
python3 mirbiogen_webservice_client.py --gene DROSHA --codon 1147</code></pre>"""
    },
    {
        "num": "10",
        "id": "troubleshooting",
        "title": "Troubleshooting, Common Pitfalls and Citation",
        "md": """### 10.1 Diagnostic Symptom-Cause-Resolution Matrix

| Symptom / Observation | Underlying Cause | Resolution |
| :--- | :--- | :--- |
| Switching genes in 3D Explorer fails when opened via `file:///.../docs/index.html` | Browser security blocks `fetch()` to `docs/sat_shards/*.json` on `file://` URLs | Run `python3 -m http.server 8000 --directory docs` and open `http://localhost:8000/` (or use the live GitHub Pages URL) |
| Custom cohort shows `> 50%` `AGO2` or `XPO5` alteration frequency | Input `GISTIC2` column includes shallow `+-1` whole-arm gains (`8q`, `20q`) | Use `Strict Focal +-2 + Coding Mut` output (`core10_strict_pct`) from `#pc-custom` or `standalone_profiler.py deconfound` |
| `hsa-miR-7-5p` shows missing duplex partner in custom scripts | miRBase annotates passenger arms under split paralogue loci (`hsa-mir-7-1-3p`, `hsa-mir-7-2-3p`) while guide is `hsa-miR-7-5p` | Use miRBioGenAtlas scorer (`#mir-custom` or `standalone_profiler.py mirna`), which strips `-[1-9]$` precursor suffixes automatically |
| Known `let-7` target `MYC` shows flat steady-state mRNA correlation ($p = 0.15$) | Ultra-short basal mRNA half-life ($t_{1/2} = 1.18\\text{ h}$, high intrinsic $k_{\\text{deg},0}$) buffers steady-state abundance against RISC deadenylation | Evaluate longer-lived `let-7` targets (`HMGA2`, `IGF2BP1/2/3`, $t_{1/2} = 3.2 - 6.8\\text{ h}$) in `#mir-tdmd` |
| `.bgz` or `.vcf.gz` upload rejected in `#exp-batch` | Browser `.VCF` reader parses uncompressed UTF-8 text streams | Decompress locally (`gunzip -k sample.vcf.gz`) and drop the `.vcf` file (no data leaves your machine) |
| 3D viewport shows dark empty stage on headless/virtual desktop | Browser hardware WebGL acceleration disabled | Enable `Use graphics acceleration when available` in browser settings or inspect `chrome://gpu` |

### 10.2 See Also and Permanent Identifiers

* **Live Interactive Portal:** https://siddugayam.github.io/miRBioGenAtlas/
* **ArchWiki-Style Web Manual:** https://siddugayam.github.io/miRBioGenAtlas/manual.html
* **Frozen Zenodo Archive (`v2.0.2`):** https://doi.org/10.5281/zenodo.24455067
* **Source Code & CI Pipeline:** https://github.com/siddugayam/miRBioGenAtlas (`MIT` code / `CC BY 4.0` data)""",
        "html": """<h3 id="trouble-matrix">10.1 Diagnostic Symptom-Cause-Resolution Matrix</h3>
<table class="wikitable">
  <thead>
    <tr>
      <th>Symptom / Observation</th>
      <th>Underlying Cause</th>
      <th>Resolution</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <td>Switching genes in 3D Explorer stalls on <code>file:///.../docs/index.html</code></td>
      <td>Browsers block <code>fetch()</code> requests to <code>docs/sat_shards/*.json</code> on <code>file://</code> origins</td>
      <td>Run <code>python3 -m http.server 8000 --directory docs</code> and open <code>http://localhost:8000/</code>, or use the hosted GitHub Pages URL</td>
    </tr>
    <tr>
      <td>Custom cohort reports &gt; 50% <code>AGO2</code> or <code>XPO5</code> CNA prevalence</td>
      <td>Shallow <code>GISTIC2 = &plusmn;1</code> chr8q / chr20q aneuploidy included in raw count</td>
      <td>Use <code>core10_strict_pct</code> (<code>|GISTIC2| = 2</code> or coding mutation) from <code>#pc-custom</code> or <code>standalone_profiler.py deconfound</code></td>
    </tr>
    <tr>
      <td><code>hsa-miR-7-5p</code> lacks a paired passenger arm in ad-hoc scripts</td>
      <td>miRBase names passengers by genomic locus (<code>hsa-mir-7-1-3p</code>, <code>hsa-mir-7-2-3p</code>) while mature guide is <code>hsa-miR-7-5p</code></td>
      <td>Use <code>#mir-custom</code> or <code>standalone_profiler.py mirna</code>, which normalises <code>-[1-9]$</code> paralogue suffixes automatically</td>
    </tr>
    <tr>
      <td>Canonical <code>let-7</code> target <code>MYC</code> shows flat steady-state mRNA shift (<i>p</i> = 0.15)</td>
      <td>Rapid basal turnover (<i>t</i><sub>1/2</sub> = 1.18 h, high intrinsic <i>k</i><sub>deg,0</sub>) buffers steady-state mRNA against additive RISC decay</td>
      <td>Benchmark against moderate/long-lived <code>let-7</code> targets (<code>HMGA2</code>, <code>IGF2BP1/2/3</code>, <i>t</i><sub>1/2</sub> = 3.2 - 6.8 h) in <code>#mir-tdmd</code></td>
    </tr>
    <tr>
      <td>Compressed <code>.vcf.gz</code> upload rejected in <code>#exp-batch</code></td>
      <td>Client-side parser reads plain-text UTF-8 <code>.vcf</code> files</td>
      <td>Run <code>gunzip -k sample.vcf.gz</code> locally and upload <code>sample.vcf</code> (zero network upload occurs)</td>
    </tr>
    <tr>
      <td>3D canvas appears blank on remote desktop / VM</td>
      <td>WebGL hardware acceleration disabled in browser profile</td>
      <td>Enable hardware acceleration in browser settings (verify via <code>chrome://gpu</code>)</td>
    </tr>
  </tbody>
</table>

<h3 id="trouble-cite">10.2 See Also and Permanent Identifiers</h3>
<ul>
  <li><strong>Live Interactive Portal:</strong> <a href="https://siddugayam.github.io/miRBioGenAtlas/">https://siddugayam.github.io/miRBioGenAtlas/</a></li>
  <li><strong>ArchWiki Web Manual:</strong> <a href="https://siddugayam.github.io/miRBioGenAtlas/manual.html">https://siddugayam.github.io/miRBioGenAtlas/manual.html</a></li>
  <li><strong>Frozen Zenodo Deposit (<code>v2.0.2</code>):</strong> <a href="https://doi.org/10.5281/zenodo.24455067" target="_blank" rel="noopener">https://doi.org/10.5281/zenodo.24455067</a></li>
  <li><strong>GitHub Source &amp; Automated Tests:</strong> <a href="https://github.com/siddugayam/miRBioGenAtlas" target="_blank" rel="noopener">https://github.com/siddugayam/miRBioGenAtlas</a> (<code>MIT</code> code / <code>CC BY 4.0</code> data)</li>
</ul>"""
    },
]


def build_markdown() -> str:
    toc_lines = []
    body_blocks = []
    for sec in SECTIONS:
        toc_lines.append(f"{sec['num']}. [{sec['title']}](#{sec['id']})")
        body_blocks.append(f"<a id=\"{sec['id']}\"></a>\n\n## {sec['num']}. {sec['title']}\n\n{sec['md']}")

    header = """# miRBioGenAtlas (`v2.0.2`): User Manual (ArchWiki Reference Edition)

> **Portal:** https://siddugayam.github.io/miRBioGenAtlas/  
> **Web Manual:** https://siddugayam.github.io/miRBioGenAtlas/manual.html  
> **Frozen Archive DOI:** https://doi.org/10.5281/zenodo.24455067  
> **License:** Code `MIT` / Data & Figures `CC BY 4.0`

This manual follows the **ArchWiki technical reference standard** combined with **Diataxis task recipes** and **Unix `man(1)` CLI synopses**. Every figure below is a direct `1440 x 940` live screen grab of `miRBioGenAtlas (v2.0.2)`.

## Contents

"""
    return header + "\n".join(toc_lines) + "\n\n---\n\n" + "\n\n---\n\n".join(body_blocks) + "\n"


def build_html() -> str:
    toc_items = []
    sec_html = []
    for sec in SECTIONS:
        toc_items.append(
            f'<li><a href="#{html.escape(sec["id"])}"><span class="tocnumber">{sec["num"]}</span> '
            f'<span class="toctext">{html.escape(sec["title"])}</span></a></li>'
        )
        sec_html.append(
            f'<section class="wiki-sec" id="{html.escape(sec["id"])}">\n'
            f'  <h2><span class="mw-headline">{sec["num"]} {html.escape(sec["title"])}</span>'
            f'<a class="sec-anchor" href="#{html.escape(sec["id"])}" title="Permalink to section">&para;</a></h2>\n'
            f'{sec["html"]}\n'
            f'</section>'
        )

    toc_joined = "\n          ".join(toc_items)
    sections_joined = "\n\n".join(sec_html)

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>miRBioGenAtlas (v2.0.2): User Manual (ArchWiki Reference Edition)</title>
<meta name="description" content="Concise ArchWiki-style technical user manual, interactive plot guide, CLI man-page synopses, and REST API schema reference for miRBioGenAtlas (v2.0.2).">
<link rel="canonical" href="https://siddugayam.github.io/miRBioGenAtlas/manual.html">
<link rel="icon" type="image/svg+xml" href="data:image/svg+xml,%3Csvg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 32 32'%3E%3Crect width='32' height='32' rx='8' fill='%23111315'/%3E%3Ccircle cx='11.5' cy='16' r='5' fill='%23009f4d'/%3E%3Ccircle cx='20.5' cy='16' r='5' fill='%2300709b'/%3E%3C/svg%3E">
<link rel="stylesheet" href="vendor/katex/katex.min.css">
<script src="vendor/katex/katex.min.js"></script>
<script src="vendor/katex/contrib/auto-render.min.js" onerror="window.__noAutoRender=true"></script>
<style>
  :root {{
    --arch-bg: #f6f9fc;
    --arch-sheet: #ffffff;
    --arch-border: #c7d0d9;
    --arch-bar: #333333;
    --arch-blue: #0088cc;
    --arch-link: #0077bb;
    --arch-link-hover: #005588;
    --arch-ink: #222222;
    --arch-muted: #555c66;
    --arch-code-bg: #f4f6f9;
    --arch-code-border: #d6dee6;
    --mono: "SF Mono", "JetBrains Mono", "DejaVu Sans Mono", ui-monospace, Menlo, Consolas, monospace;
    --sans: "Inter", -apple-system, BlinkMacSystemFont, "Segoe UI", "Liberation Sans", Roboto, Arial, sans-serif;
  }}
  * {{ box-sizing: border-box; }}
  html {{ scroll-behavior: smooth; }}
  body {{
    margin: 0;
    background: var(--arch-bg);
    color: var(--arch-ink);
    font-family: var(--sans);
    font-size: 14.5px;
    line-height: 1.62;
  }}
  a {{ color: var(--arch-link); text-decoration: none; }}
  a:hover {{ color: var(--arch-link-hover); text-decoration: underline; }}

  /* ArchWiki-inspired top bar */
  .arch-navbar {{
    background: var(--arch-bar);
    border-bottom: 5px solid var(--arch-blue);
    color: #ffffff;
    padding: 0 22px;
    position: sticky;
    top: 0;
    z-index: 100;
  }}
  .arch-navbar-inner {{
    max-width: 1240px;
    margin: 0 auto;
    min-height: 48px;
    display: flex;
    align-items: center;
    justify-content: space-between;
    gap: 16px;
    flex-wrap: wrap;
  }}
  .arch-brand {{
    display: flex;
    align-items: center;
    gap: 9px;
    color: #ffffff;
    font-weight: 700;
    font-size: 16px;
    letter-spacing: -0.01em;
  }}
  .arch-brand:hover {{ color: #ffffff; text-decoration: none; }}
  .arch-brand-badge {{
    background: var(--arch-blue);
    color: #ffffff;
    font-family: var(--mono);
    font-size: 11px;
    font-weight: 600;
    padding: 2px 7px;
    border-radius: 3px;
  }}
  .arch-navlinks {{
    display: flex;
    align-items: center;
    gap: 16px;
    flex-wrap: wrap;
    font-size: 13px;
    font-weight: 600;
  }}
  .arch-navlinks a {{ color: #d7e2ec; }}
  .arch-navlinks a:hover {{ color: #ffffff; text-decoration: underline; }}
  .arch-navlinks .active-pill {{
    color: #ffffff;
    border-bottom: 2px solid #59c2ff;
    padding-bottom: 2px;
  }}

  /* Main Wiki Content Sheet */
  .wiki-wrap {{
    max-width: 1240px;
    margin: 20px auto 44px;
    padding: 0 18px;
  }}
  .wiki-sheet {{
    background: var(--arch-sheet);
    border: 1px solid var(--arch-border);
    padding: 26px 34px 40px;
    box-shadow: 0 1px 2px rgba(15, 23, 42, 0.03);
  }}
  .wiki-title-row {{
    display: flex;
    align-items: baseline;
    justify-content: space-between;
    gap: 12px;
    flex-wrap: wrap;
    border-bottom: 1px solid #aaaaaa;
    padding-bottom: 8px;
    margin-bottom: 16px;
  }}
  .wiki-title-row h1 {{
    margin: 0;
    font-size: 26px;
    font-weight: 600;
    letter-spacing: -0.015em;
    color: #111111;
  }}
  .wiki-print-btn {{
    font-family: var(--sans);
    font-size: 12.5px;
    font-weight: 600;
    color: #1e293b;
    background: #f1f5f9;
    border: 1px solid #cbd5e1;
    border-radius: 3px;
    padding: 5px 11px;
    cursor: pointer;
  }}
  .wiki-print-btn:hover {{ background: #e2e8f0; }}

  /* Right-floated Related Articles box */
  .arch-related {{
    float: right;
    width: 270px;
    margin: 0 0 16px 22px;
    background: #f9faff;
    border: 1px solid #cbd7e6;
    font-size: 12.8px;
  }}
  .arch-related-head {{
    background: #e6eff8;
    border-bottom: 1px solid #cbd7e6;
    padding: 6px 12px;
    font-weight: 700;
    color: #1b365d;
  }}
  .arch-related ul {{
    margin: 0;
    padding: 8px 12px 10px 26px;
  }}
  .arch-related li {{ margin: 4px 0; }}

  /* Table of Contents (#toc) */
  .arch-toc {{
    display: inline-block;
    min-width: 320px;
    max-width: 100%;
    background: #f8fafd;
    border: 1px solid #cbd5e1;
    padding: 12px 18px;
    margin: 8px 0 20px;
    font-size: 13.3px;
  }}
  .arch-toc-title {{
    font-weight: 700;
    margin-bottom: 6px;
    color: #111827;
  }}
  .arch-toc ul {{
    list-style: none;
    margin: 0;
    padding: 0;
  }}
  .arch-toc li {{ margin: 3px 0; }}
  .tocnumber {{
    color: #475569;
    font-family: var(--mono);
    font-size: 12px;
    margin-right: 5px;
  }}

  /* Headings */
  .wiki-sec {{ margin-top: 30px; clear: both; }}
  .wiki-sec h2 {{
    font-size: 20.5px;
    font-weight: 600;
    color: #111111;
    border-bottom: 1px solid #b8c2cc;
    padding-bottom: 4px;
    margin: 26px 0 12px;
    display: flex;
    align-items: baseline;
    justify-content: space-between;
  }}
  .sec-anchor {{
    font-size: 14px;
    color: #94a3b8;
    opacity: 0.4;
    padding-left: 8px;
  }}
  .wiki-sec h2:hover .sec-anchor {{ opacity: 1; }}
  .wiki-sec h3 {{
    font-size: 16px;
    font-weight: 700;
    color: #1e293b;
    margin: 18px 0 8px;
  }}

  /* Code & Pre blocks */
  code {{
    font-family: var(--mono);
    font-size: 12.6px;
    background: var(--arch-code-bg);
    border: 1px solid #e2e8f0;
    padding: 1px 4px;
    border-radius: 2px;
    color: #0f172a;
  }}
  pre.arch-code {{
    position: relative;
    background: var(--arch-code-bg);
    border: 1px solid var(--arch-code-border);
    border-left: 3px solid var(--arch-blue);
    padding: 11px 14px;
    overflow-x: auto;
    margin: 10px 0 14px;
    border-radius: 2px;
  }}
  pre.arch-code code {{
    background: transparent;
    border: none;
    padding: 0;
    font-size: 12.5px;
    line-height: 1.52;
    display: block;
  }}
  .copy-btn {{
    position: absolute;
    top: 7px;
    right: 8px;
    font-family: var(--sans);
    font-size: 11px;
    font-weight: 600;
    background: #ffffff;
    color: #334155;
    border: 1px solid #cbd5e1;
    border-radius: 2px;
    padding: 2px 8px;
    cursor: pointer;
  }}
  .copy-btn:hover {{ background: #e2e8f0; }}

  /* ArchWiki Note / Tip / Warning Admonitions */
  .arch-box {{
    margin: 14px 0;
    padding: 10px 14px;
    border: 1px solid transparent;
    border-left-width: 5px;
    font-size: 13.6px;
  }}
  .arch-box p {{ margin: 4px 0 0; }}
  .arch-box-title {{ font-weight: 700; font-size: 13.5px; }}
  .arch-note {{
    background: #eaf4fc;
    border-color: #bcd9f2;
    border-left-color: #2b80cf;
  }}
  .arch-note .arch-box-title {{ color: #15538c; }}
  .arch-tip {{
    background: #ebf7ee;
    border-color: #bfe3c8;
    border-left-color: #2e9b47;
  }}
  .arch-tip .arch-box-title {{ color: #186329; }}
  .arch-warning {{
    background: #fdf2f2;
    border-color: #f1c4c4;
    border-left-color: #cc2929;
  }}
  .arch-warning .arch-box-title {{ color: #991b1b; }}

  /* ArchWiki Tables */
  table.wikitable {{
    width: 100%;
    border-collapse: collapse;
    margin: 12px 0 16px;
    font-size: 13.2px;
    background: #ffffff;
  }}
  table.wikitable th, table.wikitable td {{
    border: 1px solid #cbd5e1;
    padding: 7px 10px;
    text-align: left;
    vertical-align: top;
  }}
  table.wikitable th {{
    background: #eef3f8;
    color: #0f172a;
    font-weight: 700;
  }}
  table.wikitable tr:nth-child(even) td {{ background: #fafcfe; }}

  /* Math display */
  .arch-math {{
    background: #fbfcfe;
    border: 1px solid #e2e8f0;
    padding: 8px 14px;
    margin: 10px 0 14px;
    overflow-x: auto;
    text-align: center;
  }}

  /* Screen Grab Figures */
  figure.manual-shot {{
    margin: 16px 0 22px;
    background: #f8fafc;
    border: 1px solid #cbd5e1;
    padding: 10px;
  }}
  figure.manual-shot img {{
    display: block;
    width: 100%;
    height: auto;
    border: 1px solid #dde4ec;
    cursor: zoom-in;
  }}
  figure.manual-shot figcaption {{
    margin-top: 8px;
    font-size: 12.6px;
    color: var(--arch-muted);
    line-height: 1.48;
  }}

  /* Footer */
  .wiki-footer {{
    margin-top: 34px;
    padding-top: 14px;
    border-top: 1px solid #cbd5e1;
    font-size: 12.5px;
    color: var(--arch-muted);
    display: flex;
    justify-content: space-between;
    flex-wrap: wrap;
    gap: 8px;
  }}

  /* Screenshot Lightbox */
  #manual-lightbox {{
    display: none;
    position: fixed;
    inset: 0;
    background: rgba(15, 23, 42, 0.86);
    z-index: 999;
    align-items: center;
    justify-content: center;
    padding: 24px;
    cursor: zoom-out;
  }}
  #manual-lightbox img {{
    max-width: 96vw;
    max-height: 92vh;
    border: 2px solid #ffffff;
    box-shadow: 0 20px 50px rgba(0, 0, 0, 0.55);
    background: #ffffff;
  }}

  @media (max-width: 820px) {{
    .arch-related {{ float: none; width: 100%; margin: 0 0 16px 0; }}
    .wiki-sheet {{ padding: 18px 16px 28px; }}
  }}
  @media print {{
    body {{ background: #ffffff; font-size: 11.5pt; }}
    .arch-navbar, .wiki-print-btn, .copy-btn {{ display: none !important; }}
    .wiki-wrap {{ max-width: 100%; margin: 0; padding: 0; }}
    .wiki-sheet {{ border: none; padding: 0; box-shadow: none; }}
    figure.manual-shot {{ break-inside: avoid; page-break-inside: avoid; }}
    .arch-box {{ break-inside: avoid; page-break-inside: avoid; }}
  }}
</style>
</head>
<body>

<header class="arch-navbar">
  <div class="arch-navbar-inner">
    <a class="arch-brand" href="index.html">
      <span>miRBioGenAtlas</span>
      <span class="arch-brand-badge">v2.0.2 Wiki Manual</span>
    </a>
    <nav class="arch-navlinks" aria-label="Manual navigation">
      <a href="index.html">&larr; Interactive Explorer</a>
      <a href="manual.html" class="active-pill">User Manual</a>
      <a href="index.html#tab=docs">Formulas (F1&ndash;F21)</a>
      <a href="api/v2/index.json" target="_blank" rel="noopener">REST API v2</a>
      <a href="https://doi.org/10.5281/zenodo.24455067" target="_blank" rel="noopener">Zenodo DOI</a>
      <a href="https://github.com/siddugayam/miRBioGenAtlas" target="_blank" rel="noopener">GitHub</a>
    </nav>
  </div>
</header>

<main class="wiki-wrap">
  <article class="wiki-sheet">
    <div class="wiki-title-row">
      <h1>miRBioGenAtlas (v2.0.2): User Manual</h1>
      <button class="wiki-print-btn" onclick="window.print()">Print / Save PDF</button>
    </div>

    <aside class="arch-related" aria-label="Related resources">
      <div class="arch-related-head">Interactive Sample Outputs</div>
      <ul>
        <li><a href="index.html#variant=AGO2:G604R">Sample 3D: <code>AGO2 G604R</code> (Mendelian)</a></li>
        <li><a href="index.html#variant=DICER1:E1705K">Sample 3D: <code>DICER1 E1705K</code> (7XW2)</a></li>
        <li><a href="index.html#example=mendelian">Sample Output: <code>.VCF</code> ACMG Triage</a></li>
        <li><a href="index.html#example=tdmd">Sample Output: <code>5p:3p</code> &amp; <code>ZSWIM8</code> TDMD</a></li>
        <li><a href="index.html#example=deconfound">Sample Output: Cohort Deconfounder</a></li>
        <li><a href="index.html#example=ora">Sample Output: Offline Regulon ORA</a></li>
        <li><a href="examples/mirbiogen_webservice_client.py" download>Download Python Client (<code>.py</code>)</a></li>
        <li><a href="examples/sample_variants_grch38.vcf" download>Download Sample <code>.VCF</code></a></li>
      </ul>
    </aside>

    <p>This document is the canonical technical manual for <strong>miRBioGenAtlas (<code>v2.0.2</code>)</strong>, structured after the <strong>ArchWiki</strong> concise reference standard and paired with step-by-step laboratory workflows, Unix <code>man(1)</code> command-line synopses, and input/output schema specifications. Click any embedded screenshot to inspect it at full <code>1440 &times; 940</code> resolution.</p>

    <nav class="arch-toc" aria-label="Table of contents">
      <div class="arch-toc-title">Contents</div>
      <ul>
        {toc_joined}
      </ul>
    </nav>

    {sections_joined}

    <footer class="wiki-footer">
      <span><strong>miRBioGenAtlas (v2.0.2)</strong> &middot; Code: <code>MIT</code> &middot; Data &amp; Figures: <code>CC BY 4.0</code></span>
      <span>DOI: <a href="https://doi.org/10.5281/zenodo.24455067" target="_blank" rel="noopener">10.5281/zenodo.24455067</a></span>
    </footer>
  </article>
</main>

<div id="manual-lightbox" onclick="this.style.display='none'">
  <img id="manual-lightbox-img" src="" alt="Full-resolution manual screenshot">
</div>

<script>
function openManualLightbox(imgEl) {{
  var box = document.getElementById('manual-lightbox');
  var target = document.getElementById('manual-lightbox-img');
  if (!box || !target) return;
  target.src = imgEl.src;
  target.alt = imgEl.alt || '';
  box.style.display = 'flex';
}}
document.addEventListener('keydown', function(e) {{
  if (e.key === 'Escape') {{
    var box = document.getElementById('manual-lightbox');
    if (box) box.style.display = 'none';
  }}
}});
document.querySelectorAll('pre.arch-code').forEach(function(pre) {{
  var btn = document.createElement('button');
  btn.className = 'copy-btn';
  btn.type = 'button';
  btn.textContent = 'Copy';
  btn.onclick = function() {{
    var code = pre.querySelector('code');
    if (!code || !navigator.clipboard) return;
    navigator.clipboard.writeText(code.innerText).then(function() {{
      btn.textContent = 'Copied';
      setTimeout(function() {{ btn.textContent = 'Copy'; }}, 1400);
    }});
  }};
  pre.appendChild(btn);
}});
window.addEventListener('DOMContentLoaded', function() {{
  if (window.katex) {{
    document.querySelectorAll('.arch-math').forEach(function(el) {{
      var raw = el.textContent.trim();
      if (raw.startsWith('$$') && raw.endsWith('$$')) {{
        raw = raw.slice(2, -2).trim();
      }}
      try {{
        window.katex.render(raw, el, {{ displayMode: true, throwOnError: false }});
      }} catch (err) {{}}
    }});
  }}
}});
</script>
</body>
</html>
"""


def main() -> None:
    DOCS_DIR.mkdir(parents=True, exist_ok=True)
    md_text = build_markdown()
    html_text = build_html()
    MD_OUT.write_text(md_text, encoding="utf-8")
    HTML_OUT.write_text(html_text, encoding="utf-8")
    print(f"Wrote {MD_OUT.name} ({len(md_text):,} bytes) and docs/{HTML_OUT.name} ({len(html_text):,} bytes)")


if __name__ == "__main__":
    main()
