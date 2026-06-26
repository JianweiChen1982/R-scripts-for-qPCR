# R-scripts-for-qPCR (PCR Machine of Biorad CFX384 or CFX96)
An R pipeline for qPCR data analysis, including ΔCt calculation, relative quantification, Excel reports, and heatmap visualization.
# qPCR Analysis Pipeline in R

An R-based workflow for automated quantitative PCR (qPCR) data analysis, including average Cq calculation, ΔCt normalization, relative quantification (RQ), group-specific normalization, Excel report generation, and heatmap visualization.

---

## Features

* Import qPCR data directly from an Excel workbook from PCR Machine of Biorad CFX384 or CFX96
* Calculate average Cq values from technical replicates
* Normalize gene expression using a reference gene (default: **18S**)
* Calculate ΔCt values
* Calculate raw relative quantity (RQ = 2^-ΔCt)
* Normalize expression relative to user-defined group-specific untreated controls
* Export comprehensive results to a multi-sheet Excel workbook
* Generate publication-quality heatmaps of gene expression

---

## Workflow

```text
Raw qPCR Excel File
          │
          ▼
 Import and clean data
          │
          ▼
 Average technical replicates
          │
          ▼
 Calculate ΔCt
          │
          ▼
 Calculate raw RQ (2^-ΔCt)
          │
          ▼
 Normalize to untreated controls
          │
          ▼
 Export Excel tables
          │
          ▼
 Generate heatmap
```

---

## Repository Structure

```text
.
├── qpcr_analysis.R          # Main analysis script
├── README.md
├── LICENSE
├── .gitignore
└── example_sample_map.csv
```

---

## Required Packages

Install the required R packages before running the script.

```r
install.packages(c(
  "tidyverse",
  "readxl",
  "openxlsx",
  "pheatmap",
  "ggrepel"
))
```

---

## Input Data

The input file should be an Excel workbook containing at least the following columns:

| Column | Description       |
| ------ | ----------------- |
| Target | Gene name         |
| Sample | Sample identifier |
| Cq     | Raw Cq (Ct) value |

Example

| Target | Sample   | Cq    |
| ------ | -------- | ----- |
| 18s    | Sample 1 | 12.46 |
| TNF    | Sample 1 | 24.87 |
| IL6    | Sample 1 | 27.54 |

---

## Configuration

Edit the following variables in **qpcr_analysis.R** before running the analysis.

```r
INPUT_FILE <- "Example.xlsx"
OUT_DIR    <- "qpcr_results_yikun"
REF_GENE   <- "18s"
```

Specify the sample names:

```r
SAMPLES <- c(
  "Sample 1",
  "Sample 2",
  ...
)
```

Define the untreated control for each experimental group:

```r
CONTROLS_MAP <- data.frame(
  sample = SAMPLES,
  ctrl_sample = c(...)
)
```

This allows multiple experimental groups to be normalized independently.

---

## Running the Analysis

Run the script in RStudio

```r
source("qpcr_analysis.R")
```

or from the command line

```bash
Rscript qpcr_analysis.R
```

---

## Output

The script automatically creates an output directory containing

### Excel workbook

**result_all.xlsx**

Worksheets include

* qpcr_full_results
* qpcr_raw
* delta_Ct
* RQ_raw
* RQ_table

### Figures

* plot_heatmap.png

---

## Mathematical Background

Average Cq

```text
Average Cq = mean(technical replicates)
```

ΔCt

```text
ΔCt = Target Cq − Reference Gene Cq
```

Raw Relative Quantity

```text
RQ = 2^(-ΔCt)
```

Group-normalized Relative Quantity

```text
Normalized RQ = RQsample / RQuntreated
```

---

## Applications

This workflow is suitable for

* RT-qPCR experiments
* Gene expression studies
* Validation of RNA-seq results
* Biomarker analysis
* Molecular biology research
* Cell biology experiments
* Immunology studies

---

## Future Improvements

Potential future features include

* Statistical testing (t-test, ANOVA)
* Biological replicate handling
* Boxplots and bar plots with error bars
* Automatic significance annotation
* Volcano plots for large qPCR panels
* Interactive HTML reports
* Support for multiple reference genes
* Support for Pfaffl efficiency correction

---

## Citation

If this workflow contributes to your research, please cite this repository.

---

## License

This project is distributed under the MIT License.

---

## Author

**Jianwei (Joe) Chen**

PhD Candidate

Centre for Transplant and Renal Research

The Westmead Institute for Medical Research

The University of Sydney
