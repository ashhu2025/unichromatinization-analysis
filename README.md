# Unichromatinization Gene Analysis Pipeline

## Molecular Mechanisms of Unichromatinization in Vertebrate Retinal Neurons

<!-- BADGES: Update DOI badge after Zenodo release -->
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25731645.svg)](https://doi.org/10.5281/zenodo.25731645)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Python 3.8+](https://img.shields.io/badge/python-3.8+-blue.svg)](https://www.python.org/downloads/)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0000--8579--058X-green.svg)](https://orcid.org/0009-0000-8579-058X)

> **Author:** Ashraf Hussain, PhD

This repository contains computational analysis pipelines for identifying candidate genes responsible for **unichromatinization** - the uniform chromatin architecture observed in inner retinal neurons (retinal ganglion cells, amacrine cells, horizontal cells) compared to the conventional heterochromatin-euchromatin organization (dualchromatin) in photoreceptors.

## Background

Based on the findings from Wei et al., vertebrate retinas display geographically distinct chromatin architectures:
- **Dualchromatin**: Conventional heterochromatin-euchromatin segregation in photoreceptors (rods, cones)
- **Unichromatin**: Uniform chromatin without visible heterochromatin domains in inner retinal cells

This analysis uses single-cell RNA-seq differential expression data from CELLxGENE to identify molecular drivers of this chromatin architectural difference.

## Repository Structure

```
unichromatinization-analysis/
├── README.md                # This file
├── METHODS.md               # Detailed computational methods
├── WSL_SETUP.md             # Windows WSL installation guide
├── CITATION.cff             # Citation information for DOI
├── requirements.txt         # Python dependencies
├── LICENSE                  # MIT License
├── run_analysis.py          # Master pipeline script
│
├── example_data/            # Synthetic demo data for testing
│   └── demo_human_*.csv     # 21 genes × 3 comparisons
│
└── scripts/
    ├── 01_differential_expression_analysis.py
    ├── 02_venn_diagram_generator.py
    ├── 03_chromatin_gene_analysis.py
    ├── 04_candidate_gene_filter.py
    ├── 05_create_summary_figures.py
    └── utils/
        ├── __init__.py
        ├── data_loader.py
        └── visualization.py
```

## Installation

### Prerequisites
- Python 3.8 or higher
- pip package manager
- **Windows users**: Use WSL (see `WSL_SETUP.md` for instructions)

### Setup

```bash
# Clone the repository
git clone https://github.com/ashhu2025/unichromatinization-analysis.git
cd unichromatinization-analysis

# Create virtual environment (recommended)
python3 -m venv venv
source venv/bin/activate

# Install dependencies
pip install -r requirements.txt
```

## Data Acquisition

### CELLxGENE Census Data

1. Navigate to [CELLxGENE](https://cellxgene.cziscience.com/differential-expression)
2. Download differential expression results for the following comparisons:

**Human (Cowan et al. 2020, Cell):**
- Amacrine cell vs Rod photoreceptor
- Retinal ganglion cell vs Rod photoreceptor
- Horizontal cell vs Rod photoreceptor
- Amacrine cell vs Retinal ganglion cell (control)
- Cone cell vs Rod photoreceptor (control)

**Mouse (Li et al. 2024, iScience):**
- Amacrine cell vs Rod photoreceptor
- Retinal ganglion cell vs Rod photoreceptor
- Horizontal cell vs Rod photoreceptor
- Amacrine cell vs Retinal ganglion cell (control)
- Cone cell vs Rod photoreceptor (control)

3. Place all CSV files in your working directory

## Quick Test (Demo Data)

Test the pipeline with included synthetic data (21 genes × 3 comparisons):

```bash
python scripts/01_differential_expression_analysis.py --input example_data/
```

## Quick Start (Full Analysis)

```bash
# Run the complete analysis pipeline
python scripts/01_differential_expression_analysis.py
python scripts/02_venn_diagram_generator.py
python scripts/03_chromatin_gene_analysis.py
python scripts/04_candidate_gene_filter.py
python scripts/05_create_summary_figures.py
```

Or run the master script:
```bash
python run_analysis.py
```

## Analysis Pipeline Overview

### Step 1: Differential Expression Analysis
Reads CELLxGENE CSV files and categorizes genes as upregulated, downregulated, or unchanged based on:
- |Log2 Fold Change| > 0.5
- Adjusted P-value < 0.05

### Step 2: Venn Diagram Generation
Creates Venn diagrams showing overlap between:
- Three inner retinal cell types within each species
- Cross-species conservation (human vs mouse)

### Step 3: Chromatin Gene Analysis
Searches for expression changes in curated lists of chromatin-related genes:
- H3K9 methyltransferases (SUV39H1/2, SETDB1, EHMT1/2)
- HP1 proteins (CBX1/3/5)
- Nuclear lamina components (LMNA/B1/B2, TMPO, EMD)
- HDACs and Sirtuins
- BAF/SWI-SNF complex subunits
- Polycomb complex members
- And more...

### Step 4: Candidate Filtering
Removes genes that are:
- Differentially expressed between unichromatic cell types (amacrine vs RGC)
- Not specific to the unichromatic vs dualchromatic comparison

### Step 5: Figure Generation
Creates publication-ready figures summarizing key findings.

## Key Results

### Cross-Species Conserved Genes
- **24 genes** upregulated in unichromatic cells
- **91 genes** downregulated in unichromatic cells

### Top Unichromatinization Candidates

| Category | Key Genes | Direction |
|----------|-----------|-----------|
| Chromatin Architecture | HMGN1, HMGN2, HMGB2, DEK | ↓ Down |
| Cohesin Complex | SMC3, STAG2, NIPBL, RAD21 | ↓ Down |
| Nuclear Lamina | LMNB1, TMPO, BANF1 | ↓ Down |
| BAF Complex | ACTL6A ↓, ACTL6B ↑, SMARCA4 ↑ | Switch |
| Heterochromatin Writers | SUV39H1/2, HDACs, EZH1/2 | ↓ Down |

## Output Files

| File | Description |
|------|-------------|
| `Unichromatinization_DE_Analysis_Results.xlsx` | Complete DE analysis results |
| `Chromatin_Genes_Deep_Analysis.xlsx` | All chromatin genes expression data |
| `Complete_Analysis_Summary.png` | Venn diagrams overview |
| `Unichromatinization_Mechanism_Summary.png` | Molecular mechanism figure |
| `conserved_upregulated_genes.txt` | Gene list (cross-species up) |
| `conserved_downregulated_genes.txt` | Gene list (cross-species down) |

## Citation

If you use this pipeline, please cite:

```bibtex
@software{hussain2027unichromatinization,
  author       = {Hussain, Ashraf},
  title        = {Unichromatinization Gene Analysis Pipeline},
  year         = 2026,
  publisher    = {Zenodo},
  version      = {v1.0.0},
  doi          = {10.5281/zenodo.25731645},
  url          = {https://doi.org/10.5281/zenodo.25731645}
}
```

**Or in text format:**
> Hussain, A. (2026). Unichromatinization Gene Analysis Pipeline (v1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25731645

**Original data sources:**
- Cowan CS, et al. (2020) Cell Types of the Human Retina and Its Organoids at Single-Cell Resolution. *Cell*. DOI: [10.1016/j.cell.2020.08.013](https://doi.org/10.1016/j.cell.2020.08.013)
- Wei et al. (manuscript) Unichromatinization in Vertebrate Retinal Cells

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

## Contact

For questions or issues, please open a GitHub issue or contact ashrafusm2017@gmail.com.
