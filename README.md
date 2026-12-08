# 🧬 Iostrack: Automated Viral Genomics & Mutational Surveillance Engine

![Python](https://img.shields.io/badge/Python-3.11-blue?logo=python)
![Snakemake](https://img.shields.io/badge/Workflow-Snakemake-brightgreen?logo=snakemake)
![Streamlit](https://img.shields.io/badge/Dashboard-Streamlit-FF4B4B?logo=streamlit)
![Minimap2](https://img.shields.io/badge/Aligner-Minimap2-orange)
[![Iostrack CI](https://github.com/StephOverratedMage/iostrack/actions/workflows/ci.yml/badge.svg)](https://github.com/StephOverratedMage/iostrack/actions/workflows/ci.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24983517.svg)](https://doi.org/10.5281/zenodo.24983517)

**Iostrack** is an end-to-end bioinformatics workflow and interactive surveillance GUI for fetching, quality-filtering, aligning, and annotating viral isolate genomes. "Ios" comes from the Greek word meaning "virus".

It supports **NCBI Entrez**, **European Nucleotide Archive (ENA)** and **BV-BRC** as data sources.

Built with **Snakemake** for reproducible workflow orchestration and **Streamlit + Plotly** for real-time visual analytics, Iostrack transforms raw unaligned FASTA sequences into actionable epidemiological metrics—including **GenBank CDS amino acid consequences**, **$Ti/Tv$ mutational signatures**, **structural split-alignment coordinates**, **pairwise SNP distance matrices**, and **standards-compliant multi-sample VCFv4.2 exports**.

Iostrack is open source and free to use. It includes custom Dark and Light themes and supports Linux and WSL2 environments.

> **Status:** Research prototype. Suitable for exploratory analysis; not intended for clinical or diagnostic use.

---
## 📋 Contents
- [Definitions](#-definitions)
- [Features](#️-features)
- [GUI Environment](#️-gui-environment)
- [Pipeline Architecture](#️-pipeline-architecture)
- [Requirements](#-requirements)
- [Installation](#-installation)
- [Example Run](#-example-run)
- [Results](#-results)
- [Roadmap](#-roadmap)
- [License](#-license)

---

## 🔎 Definitions

* N content / N%: Ambiguous base call percentage.
* Ti/Tv: The ratio of transitions to transversions. Transitions are A↔G and C↔T substitutions; transversions are substitutions between a purine and a pyrimidine.
* CDS: Coding DNA Sequence. A segment of DNA that is transcribed and eventually translated into a protein molecule.
* Missense / Synonymous Ratio (dN/dS proxy): The ratio of amino-acid-altering (non-synonymous) SNPs to silent (synonymous) SNPs across coding regions. This is a simple mutation-count proxy and is not equivalent to a formal dN/dS estimate.
* PAF: Pairwise Alignment Format, a tab-delimited format for storing sequence alignment information.
* HGVS: Human Genome Variation Society nomenclature used for describing genetic variants.
* VCF: Variant Call Format, a standard text file format for storing DNA sequence variations.
* AF: Info field for VCF files, displaying allele frequency for each alternative allele.
* GT: Genotype

---
## 🛠️ Features

### Surveillance Modes

| Feature | 🧬 Deep Genomic Mode | 🌍 Macro-Epidemiological Mode |
| :--- | :--- | :--- |
| **Target Scale** | 1–50 isolates (+ local FASTA uploads) | 100–5,000 isolates |
| **Databases** | NCBI, ENA, BV-BRC, Local FASTA | NCBI, ENA, BV-BRC |
| **Pipeline Engine** | Snakemake + `minimap2` + variant calling | Lightweight metadata-only API fetcher |
| **Core Outputs** | SNP/Indel tables, Ti/Tv & dN/dS, Hotspot maps, Neighbor-Joining tree, VCF, Newick | Global Choropleth map, 3-scale Epidemic Timeline, Country breakdown, CSV & Deep-mode accession export |
| **Isolated Storage** | `results/raw`, `qc`, `align`, `summary` | `results/macro/macro_metadata.csv` |

> **Note on Public Repository Counts:** In Macro Mode, isolate counts reflect genomic sequencing capacity and laboratory batch-upload schedules in addition to underlying clinical incidence. Records lacking verifiable sample-origin metadata (including engineered lab clones) are intentionally preserved as `Unknown` rather than inferred from submitting institution addresses.

* Allows for querying the NCBI, ENA or BV-BRC databases to fetch DNA sequences based on search terms (Organism, title terms) or accession numbers.
* Aligns all results to a reference genome specified by the user.
* Filters sequences by minimum length and maximum ambiguous-base percentage, provides configurable Minimap2 alignment presets for different expected divergence levels and limits the maximum number of sequences downloaded, displayed, and analyzed.
* Displays mutation summary tables and matrices detailing total mutations per accession or per primary segment based on the Minimap2 alignments. Mutation types (transition/transversion) as well as their ratio are also included.
* Visualizes total SNPs and GC content per accession.
* Produces a heatmap of mutations across the reference genome, with the option to overlay coding region limits over the heatmap.
* Visualizes the pairwise SNP distance between all analyzed genomes.
* Generates VCF, CSV and alignment reports.
### New features
#### version 0.1.5
* Added support for BV-BRC queries. BV-BRC summary table links lead to the equivalent NCBI entries.
* Added a large list of virus names for drop-down box recommendations.
* Added a button to auto-suggest a reference entry based on organism name.
* Added single-nucleotide resolution mutation summaries.
* Added a button to flush previous results from the previous run. It should be pressed before running the next one.

#### version 0.2.0
* Added support for uploading custom local FASTA files, either standalone ("Local FASTA Only" mode) or alongside database queries.
* Added coding and noncoding indel classification (Frameshift vs. In-Frame insertions and deletions) and a dedicated Indel Explorer in Tab 2.
* Added an interactive Neighbor-Joining (NJ) phylogenetic tree in Tab 3 with customizable tip coloring (by SNP burden, specific mutation, or sample origin) and Newick (.nwk) export.
* Updated the Flush button to automatically clear temporary local FASTA uploads and reset the sidebar uploader.

#### version 0.3.0
* **🌍 Macro-Epidemiological Surveillance Mode (Metadata-Only):** Added a dedicated sidebar mode switch separating **Deep Genomic Analysis** ($N = 1\text{--}50$, full alignment & variant calling) from **Macro-Epidemiological Surveillance** ($N = 100\text{--}5{,}000$, metadata-only). By bypassing FASTA downloads and Snakemake alignment, Macro Mode fetches spatiotemporal metadata for thousands of isolates across **NCBI**, **ENA**, and **BV-BRC** in seconds.
* **🗺️ Global Choropleth Mapping & Spatiotemporal Analytics:** Added an interactive ISO-3 Plotly world Choropleth map with a **Log10 / Linear** color scale toggle, paired with KPI coverage metrics, interactive **Country & Date Range** cohort filters, a 3-scale **Epidemic Timeline** (*Continuous Daily*, *Active Days Only*, *Monthly Bins*), and a **Geographic Distribution** donut chart (*Top 12 + Other* or *Show All*).
* **🧬 Macro-to-Deep Drill-Down Bridge:** Added an intelligent **Row-Range Selector** (supporting syntax like `0-5, 10, 156-255` or `all`) locked to the filtered metadata table index. Users can isolate a specific geographic or temporal cluster in Macro Mode and copy a deduplicated accession list straight into **Deep Genomic Mode → By Accession List** for alignment, variant calling, and Neighbor-Joining phylogenetics.
* **⏳ Live Progress Monitoring:** Replaced blocking waits in Macro Mode with a streaming `subprocess.Popen` architecture driving a live `st.status` + `st.progress` bar with stage-by-stage completion percentages, elapsed-time tracking, and persistent fetch logs.
* **🧹 Scoped Flush & Auto-Flush Controls:** Isolated Macro outputs (`results/macro/`) from Deep Genomic outputs (`results/raw`, `qc`, `align`, `summary`) so flushing one mode never deletes the other. Added a manual **Flush Macro Results** button and an optional **Auto-flush previous results on Run** toggle (with an explicit data-loss warning banner) in both modes.
* **🔎 Automated Metadata Enrichment Pipelines:**
  * **ENA BioSample Enrichment:** Automatically performs batched `result=sample` lookups via linked `sample_accession` IDs to recover authentic sample-origin country and collection dates omitted on sequence records.
  * **Batched NCBI `esummary` Fallback:** Automatically enriches BV-BRC and ENA records missing country/date tags when a valid INSDC accession is present (resolving post-2024 `/geo_loc_name` ingestion gaps).

### Bug Fixes & Reliability
* **ENA Portal Stability & Determinism:** Removed unsupported `offset` parameters that caused HTTP 400 stalls during stratified ENA sampling (replacing them with deterministic 3-day/monthly `first_public` windows), and expanded binary-search convergence in **Longest Sequences First** so ENA returns the complete upper-length tail deterministically instead of oscillating across backend replicas.
* **BV-BRC Query & ID Integrity:** URL-encoded timestamp colons (`%3A`) in RQL `date_inserted` filters to fix HTTP 400 parse errors in **Oldest First** searches, added `geographic_location` parsing alongside `isolation_country`, and updated `parse_mutations.py` to preserve numeric BV-BRC genome/contig IDs (`2697049.xxxxxx`) instead of truncating and collapsing isolates at the first dot.
* **Strict Geographic & Date Sanitization:** Replaced the greedy title-splitting regex fallback with strict country/region whitelist matching (eliminating false country labels such as lab/prefecture abbreviations like `Kng` while accurately resolving Diamond Princess `/DP/Kng/` isolates to Japan), and filtered Unix epoch-0 (`1969-12-31` / `1970-01-01`) sentinel timestamps.
* **Resilient Reference Fetching:** Added automatic retries, `gbwithparts` $\rightarrow$ `gb` fallback, and diagnostic error logging to NCBI reference retrieval.
* **Automated Unit Test Suite:** Added `tests/test_macro.py` for offline `pytest` verification of accession handling, date sanitization, spatiotemporal normalization, mocked NCBI enrichment, row-range selection parsing, Choropleth rendering, and flush isolation.

#### version 0.3.1
* Several bug fixes including reference accession being cleared when switching to and from Macro mode.
* Flush previous results checkbox in Macro mode moved below the "Run" and "Flush" buttons.
* Updated README with new video demos showcasing both modes. They are not required for the pipeline to run and may be replaced in future versions.

### version 0.3.2
* Added dynamic test banner to the README.
* Added Zenodo repository syncronization and a CITATION file.


## Running Tests
```bash
pytest -v
```


## 🖼️ GUI Environment

Configure search and filtering through the sidebar:

### Sidebar config
![Iostrack Macro-to-Deep Workflow](assets/sidebar_config_demo.gif)

### Results explorer
![Iostrack Macro-to-Deep Workflow](assets/deep_mode_demo.gif)

**New:**
### Epidemiology mode sidebar
![Iostrack Macro-to-Deep Workflow](assets/macro_sidebar_config.gif)

### Epidemiology mode explorer
![Iostrack Macro-to-Deep Workflow](assets/macro_mode_demo.gif)

The dashboard includes interactive plots that visualize SNP counts and mutation types across multiple sequences compared with the reference genome.

<img width="930" height="793" alt="iostrack mutation summary tab" src="https://github.com/user-attachments/assets/5a99b093-3cb0-4dae-a09d-c9c7a465876b" />
<img width="942" height="805" alt="iostrack mutation heatmap and smaller segment mutation table" src="https://github.com/user-attachments/assets/d3d82461-c8c9-44b6-80aa-ee723271f9b7" />
<img width="966" height="822" alt="iostrack pairwise SNP distance visualization" src="https://github.com/user-attachments/assets/d3947a3a-6be2-4479-b2db-eb9be2759066" />


## 🏗️ Pipeline Architecture

```mermaid
flowchart LR
    UI["🖥️ Streamlit GUI\n(config.yaml)"] --> SM["🐍 Snakemake Router"]
    SM -->|data_source: NCBI| NCBI["fetch_ncbi.py\n(Entrez E-Utilities)"]
    SM -->|data_source: ENA| ENA["fetch_ena.py\n(ENA Portal & Browser API)"]
    SM -->|data_source: BV-BRC| BV-BRC["fetch_bvbrc.py\n(BV-BRC Portal & API)"]
    NCBI --> RAW["results/raw/\nreference.gb & .fasta\nisolates.fasta\nmetadata.csv"]
    ENA --> RAW
    BV-BRC --> RAW
    
    RAW --> QC["qc_filter.py\nLength & Ambiguous Base (N%) QC"]
    QC --> MM2["minimap2 --cs --secondary=no\nPairwise Reference Alignment"]
    
    MM2 --> PARSE["parse_mutations.py\ncs-Tag State Machine & CDS Translator"]
    RAW --> PARSE
    
    PARSE --> OUT1["📊 sample_report.csv\n(Burden, Ti/Tv, Missense/Syn)"]
    PARSE --> OUT2["🧬 snp_coordinates.csv\n(HGVS p. AA Changes & Loci)"]
    PARSE --> OUT3["✂️ split_alignments.csv\n(Structural Segments)"]
    PARSE --> OUT4["📄 variants.vcf\n(Multi-Sample VCFv4.2)"]
```

---
## ✅ Requirements

* **Linux or WSL2** due to Minimap2 and Snakemake being intended for Linux. Native Windows is untested.
* Conda, Miniconda, Mamba or Miniforge. IDEs such as VSCode with WSL access also work.
* Python 3.11 (other versions not tested yet).
* Internet access for NCBI, ENA or BV-BRC queries. If results are already present, it is not required.

---
## 📥 Installation

From your preferred Linux/WSL command prompt: 

```bash
git clone https://github.com/StephOverratedMage/iostrack.git
cd iostrack

conda env create -f environment.yml
conda activate iostrack

#Run the automated tests to verify installation
python -m pytest -v

#Open the interactive GUI dashboard
streamlit run app.py
```
On WSL2, you may see a harmless *gio: Operation not supported* message—just open http://localhost:8501 in your Windows browser (or launch with *streamlit run app.py --server.headless true* to suppress the browser check).
## 💡 Example Run

1. Select `NCBI` as the data source.
2. Enter a reference accession, such as `NC_001781.1`.
3. Select **By Organism & Keyword**.
4. Enter the organism and sequence title filter. Leave the title filter empty to automatically disable it.
5. Provide an NCBI email address.
6. Set quality-control thresholds.
7. Click **🚀 Run Pipeline**.

> **Note:** NCBI Entrez queries require a valid email address for API identification and responsible usage.

---
## 📊 Results

Iostrack organizes its outputs hierarchically inside the `results/` directory. Below is the reference guide for every file generated during a pipeline execution:

| Directory / File | Category | Description & Downstream Purpose |
| :--- | :--- | :--- |
| **`results/raw/reference.fasta`** | Reference | Raw nucleotide sequence of the baseline reference genome used by `minimap2`. |
| **`results/raw/reference.gb`** | Reference | GenBank flat file (`.gb`) parsed by Biopython to extract viral gene boundaries (`CDS`) and reading frames. |
| **`results/raw/isolates.fasta`** | Raw Input | Pre-screened isolate genomes retained by the NCBI/ENA/BV-BRC fetcher after length, ambiguous-base, duplicate, and reference-exclusion checks. |
| **`results/raw/metadata.csv`** | Metadata | Cohort metadata (`Accession`, `Title`, `Length_bp`, `UpdateDate`) mapped to GUI dataframes. |
| **`results/qc/clean_isolates.fasta`** | Quality Control | Final QC output passed to Minimap2 after the workflow’s QC rule. |
| **`results/qc/qc_report.csv`** | Quality Control | Per-sample QC metrics table tracking `Length_bp`, `GC_Percent`, `N_Percent`, and pass/fail `Status`. |
| **`results/align/alignments.paf`** | Alignment | Raw Pairwise Alignment Format (`.paf`) containing high-resolution mapping coordinates and `cs:Z:` tags. |
| **`results/summary/split_alignments.csv`** | Structural | Detailed coordinate breakdown of primary mapped segments. Secondary and supplementary alignment records are excluded. |
| **`results/summary/gene_features.csv`** | Annotation | Structured table of reference viral genes (`Gene`, `Product`, `Start`, `End`, `Strand`) for CDS track overlays. |
| **`results/summary/sample_report.csv`** | Summary Report | Aggregated cohort report combining mutational burdens, Ti/Tv ratios, and missense/synonymous mutation-count proxy metrics. |
| **`results/summary/snp_coordinates.csv`** | Variant Loci | Granular locus-by-locus table of every SNP, tracking base changes, mutational classes, and HGVS protein changes. |
| **`results/summary/variants.vcf`** | Interoperable | **Multi-Sample VCF v4.2** file with `NS`, `AF`, `GENE`, `CONSEQ`, `AA`, and binary sample genotypes (`GT`). |
| **`results/summary/indel_coordinates.csv`** | Indels | Coding and noncoding insertion/deletion table classifying Frameshift vs. In-Frame indels by gene. |
| **`results/macro/macro_metadata.csv`** | Macro Surveillance | High-volume spatiotemporal metadata table (`Accession`, `Country`, `ISO3`, `Collection_Date`, `UpdateDate`, `Length_bp`, `Title`, `Data_Source`) isolated from Deep Mode. |

> **Note on Re-running Queries:** Clicking **🚀 Run Pipeline** invokes Snakemake with `--forceall`, forcing all workflow rules to execute again using the current configuration. Existing output files may be overwritten if the rules complete successfully. The previous run's output files can be deleted fully by running:
```bash
rm -rf results/summary/* results/align/* results/raw/* results/qc/*
```
> **Warning:** This will permanently delete generated pipeline outputs and local FASTA uploads. Do not run if you need to preserve previous results. Instead, save them to another folder before cleaning up.

---
## 🔜 Roadmap

**Note: Iostrack is a prototype and work in progress. Results should be independently reviewed before being used in publications, clinical workflows, or public-health decisions.
Features coming soon include: More customizability within plots, as well as more diverse and useful visualizations. More ways to query, filter, analyze and sort results. 
Any feedback is appreciated!**

## 📝 License
This project is licensed under the MIT License. See [LICENSE](LICENSE).
