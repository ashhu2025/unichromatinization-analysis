# Computational Methods

## Detailed Description of Analysis Pipeline for Unichromatinization Gene Discovery

---

## Table of Contents
1. [Overview](#overview)
2. [Data Sources](#data-sources)
3. [Software and Dependencies](#software-and-dependencies)
4. [Analysis Pipeline](#analysis-pipeline)
5. [Statistical Thresholds](#statistical-thresholds)
6. [Chromatin Gene Categories](#chromatin-gene-categories)
7. [Output Specifications](#output-specifications)

---

## Overview

This pipeline identifies molecular candidates responsible for unichromatinization by performing differential gene expression analysis between inner retinal cells (unichromatic: RGC, amacrine, horizontal) and rod photoreceptors (dualchromatic). The analysis leverages single-cell RNA sequencing data from the CELLxGENE Census database.

### Analytical Strategy

1. **Primary Comparisons**: Compare each unichromatic cell type to rod photoreceptors
2. **Conservation Analysis**: Identify genes consistently changed across all three inner retinal cell types
3. **Cross-Species Validation**: Require conservation between human and mouse
4. **Control Filtering**: Remove genes differentially expressed in control comparisons
5. **Functional Annotation**: Focus on chromatin-related gene categories

---

## Data Sources

### CELLxGENE Census Database

Data was obtained from the CELLxGENE Differential Expression tool:
- URL: https://cellxgene.cziscience.com/differential-expression
- Access Date: [Insert date]

### Human Dataset
- **Publication**: Cowan et al. (2020) Cell
- **DOI**: 10.1016/j.cell.2020.08.013
- **Tissue**: Eye/Retina
- **Disease Status**: Normal
- **Cell Types**: Amacrine cell, Retinal ganglion cell, Retina horizontal cell, Retinal rod cell, Retinal cone cell

### Mouse Dataset
- **Publication**: Li et al. (2024) iScience
- **Tissue**: Eye/Retina
- **Disease Status**: Normal
- **Cell Types**: Amacrine cell, Retinal ganglion cell, Retina horizontal cell, Retinal rod cell, Retinal cone cell

### Required Comparisons

| Comparison ID | Group 1 | Group 2 | Species | Purpose |
|--------------|---------|---------|---------|---------|
| H_AM_ROD | Amacrine | Rod | Human | Primary |
| H_RGC_ROD | RGC | Rod | Human | Primary |
| H_HOR_ROD | Horizontal | Rod | Human | Primary |
| M_AM_ROD | Amacrine | Rod | Mouse | Primary |
| M_RGC_ROD | RGC | Rod | Mouse | Primary |
| M_HOR_ROD | Horizontal | Rod | Mouse | Primary |
| H_AM_RGC | Amacrine | RGC | Human | Control |
| H_CONE_ROD | Cone | Rod | Human | Control |
| M_AM_RGC | Amacrine | RGC | Mouse | Control |
| M_CONE_ROD | Cone | Rod | Mouse | Control |

### CELLxGENE Parameters
- **Overlap Behavior**: "Remove overlapping cells from group 2"
- **Rationale**: Prioritizes the experimental group (inner retinal cells) while maintaining a clean reference population

---

## Software and Dependencies

### Python Version
- Python 3.8 or higher

### Required Packages

```
pandas>=1.5.0          # Data manipulation
numpy>=1.21.0          # Numerical operations
matplotlib>=3.5.0      # Visualization
openpyxl>=3.0.0        # Excel file handling
scipy>=1.7.0           # Statistical functions (optional)
```

### Installation

```bash
pip install pandas numpy matplotlib openpyxl scipy
```

### Optional Packages (for extended analysis)

```
mygene>=3.2.0          # Gene annotation (requires internet)
matplotlib-venn>=0.11  # Advanced Venn diagrams
seaborn>=0.11.0        # Statistical visualization
```

---

## Analysis Pipeline

### Step 1: Data Loading and Preprocessing

**Script**: `01_differential_expression_analysis.py`

#### Input Format
CELLxGENE exports CSV files with the following structure:
```
# Query Group 1 Filters: [metadata]
# Query Group 2 Filters: [metadata]
Gene,Log Fold Change,Effect Size,Adjusted P-Value
GENE1,1.234,2.345,1.23e-10
...
```

#### Processing Steps
1. Read CSV files, skipping comment lines (starting with `#`)
2. Rename columns to standardized names: `Gene`, `LogFC`, `EffectSize`, `AdjPValue`
3. Convert numeric columns to appropriate data types
4. Handle scientific notation in p-values

#### Code Implementation
```python
def read_de_file(filepath):
    """
    Read differential expression CSV file from CELLxGENE.
    
    Parameters:
    -----------
    filepath : str
        Path to the CSV file
        
    Returns:
    --------
    pandas.DataFrame
        DataFrame with columns: Gene, LogFC, EffectSize, AdjPValue
    """
    df = pd.read_csv(filepath, comment='#')
    df.columns = ['Gene', 'LogFC', 'EffectSize', 'AdjPValue']
    df['AdjPValue'] = pd.to_numeric(df['AdjPValue'], errors='coerce')
    df['LogFC'] = pd.to_numeric(df['LogFC'], errors='coerce')
    return df
```

### Step 2: Gene Categorization

**Thresholds Applied**:
- Log2 Fold Change threshold: |LogFC| > 0.5
- Adjusted P-value threshold: AdjPValue < 0.05

#### Categorization Logic
```python
def categorize_genes(df, logfc_thresh=0.5, pval_thresh=0.05):
    """
    Categorize genes as upregulated, downregulated, or unchanged.
    
    Upregulated: LogFC > threshold AND AdjPValue < threshold
    Downregulated: LogFC < -threshold AND AdjPValue < threshold
    Unchanged: All other genes
    """
    significant = df['AdjPValue'] < pval_thresh
    
    upregulated = df[(df['LogFC'] > logfc_thresh) & significant]['Gene'].tolist()
    downregulated = df[(df['LogFC'] < -logfc_thresh) & significant]['Gene'].tolist()
    unchanged = df[~((abs(df['LogFC']) > logfc_thresh) & significant)]['Gene'].tolist()
    
    return {
        'upregulated': set(upregulated),
        'downregulated': set(downregulated),
        'unchanged': set(unchanged)
    }
```

### Step 3: Within-Species Conservation

**Script**: `02_venn_diagram_generator.py`

For each species, identify genes consistently changed across all three inner retinal cell types:

```python
# Human conserved genes
human_conserved_up = (human_amacrine_up & 
                      human_rgc_up & 
                      human_horizontal_up)

human_conserved_down = (human_amacrine_down & 
                        human_rgc_down & 
                        human_horizontal_down)

# Mouse conserved genes
mouse_conserved_up = (mouse_amacrine_up & 
                      mouse_rgc_up & 
                      mouse_horizontal_up)

mouse_conserved_down = (mouse_amacrine_down & 
                        mouse_rgc_down & 
                        mouse_horizontal_down)
```

### Step 4: Cross-Species Conservation

**Ortholog Mapping**:
Mouse gene symbols are converted to uppercase to match human gene symbols (simple ortholog approximation):

```python
def convert_mouse_to_human(mouse_genes):
    """
    Convert mouse gene symbols to human format.
    Mouse genes are typically lowercase (e.g., 'Pax6')
    Human genes are uppercase (e.g., 'PAX6')
    """
    return {gene.upper() for gene in mouse_genes}
```

**Cross-species intersection**:
```python
cross_species_up = human_conserved_up & convert_mouse_to_human(mouse_conserved_up)
cross_species_down = human_conserved_down & convert_mouse_to_human(mouse_conserved_down)
```

### Step 5: Control Comparison Filtering

**Script**: `04_candidate_gene_filter.py`

Genes differentially expressed between unichromatic cell types (amacrine vs RGC) are removed because they represent cell-type-specific differences, not chromatin architecture differences:

```python
# Get control genes (DE between unichromatic cells)
control_genes = set()
control_genes.update(get_de_genes(amacrine_vs_rgc_human, 'up'))
control_genes.update(get_de_genes(amacrine_vs_rgc_human, 'down'))
control_genes.update(convert_mouse_to_human(get_de_genes(amacrine_vs_rgc_mouse, 'up')))
control_genes.update(convert_mouse_to_human(get_de_genes(amacrine_vs_rgc_mouse, 'down')))

# Filter candidates
filtered_up = cross_species_up - control_genes
filtered_down = cross_species_down - control_genes
```

### Step 6: Chromatin Gene Analysis

**Script**: `03_chromatin_gene_analysis.py`

A curated list of chromatin-related genes is searched in the differential expression data, regardless of significance thresholds:

```python
def search_chromatin_genes(df, chromatin_gene_list):
    """
    Search for chromatin-related genes at any expression level.
    Returns expression data for all chromatin genes found.
    """
    results = []
    gene_upper_map = {g.upper(): g for g in chromatin_gene_list}
    
    for _, row in df.iterrows():
        gene_upper = row['Gene'].upper()
        if gene_upper in gene_upper_map:
            results.append({
                'Gene': row['Gene'],
                'Canonical_Name': gene_upper_map[gene_upper],
                'LogFC': row['LogFC'],
                'EffectSize': row['EffectSize'],
                'AdjPValue': row['AdjPValue']
            })
    
    return pd.DataFrame(results)
```

### Step 7: Visualization

**Script**: `05_create_summary_figures.py`

#### Venn Diagrams
Custom Venn diagram implementation using matplotlib circles:

```python
def create_venn3_diagram(sets, labels, title, filename):
    """
    Create a 3-way Venn diagram using matplotlib.
    
    Parameters:
    -----------
    sets : list of 3 sets
        The three sets to compare
    labels : list of 3 strings
        Labels for each set
    title : str
        Figure title
    filename : str
        Output file path
    """
    fig, ax = plt.subplots(figsize=(12, 10))
    
    s1, s2, s3 = sets
    
    # Calculate all regions
    only_1 = len(s1 - s2 - s3)
    only_2 = len(s2 - s1 - s3)
    only_3 = len(s3 - s1 - s2)
    only_12 = len((s1 & s2) - s3)
    only_13 = len((s1 & s3) - s2)
    only_23 = len((s2 & s3) - s1)
    all_three = len(s1 & s2 & s3)
    
    # Draw circles and add labels...
    # [See full implementation in script]
```

#### Bar Charts
Horizontal bar charts showing mean Log2 fold change across comparisons:

```python
def create_chromatin_bar_chart(gene_data, title, filename):
    """
    Create horizontal bar chart of chromatin gene expression.
    """
    fig, ax = plt.subplots(figsize=(10, 12))
    
    genes = gene_data['Gene'].tolist()
    values = gene_data['Mean_LogFC'].tolist()
    colors = ['red' if v < 0 else 'green' for v in values]
    
    ax.barh(genes, values, color=colors, edgecolor='black')
    ax.axvline(x=0, color='black', linestyle='-', lw=1)
    ax.set_xlabel('Mean Log2 Fold Change')
    ax.set_title(title)
    
    plt.savefig(filename, dpi=150, bbox_inches='tight')
```

---

## Statistical Thresholds

### Primary Analysis
| Parameter | Value | Rationale |
|-----------|-------|-----------|
| Log2 FC threshold | 0.5 | ~1.4-fold change, balances sensitivity/specificity |
| Adjusted P-value | 0.05 | Standard significance threshold |

### Consistency Requirements
| Criterion | Requirement |
|-----------|-------------|
| Within-species | Present in all 3 cell types (3/3) |
| Cross-species | Present in both human AND mouse |
| Direction | Same direction (up or down) in all comparisons |

### Chromatin Gene Analysis
For the focused chromatin analysis, genes are evaluated at any expression level to capture modest but consistent effects across the heterochromatin machinery.

---

## Chromatin Gene Categories

### Curated Gene Lists

```python
CHROMATIN_GENE_CATEGORIES = {
    'H3K9_methyltransferases': [
        'SUV39H1', 'SUV39H2', 'SETDB1', 'SETDB2', 
        'EHMT1', 'EHMT2', 'PRDM2', 'PRDM3', 'PRDM16'
    ],
    'HP1_proteins': ['CBX1', 'CBX3', 'CBX5'],
    'nuclear_lamina': [
        'LMNA', 'LMNB1', 'LMNB2', 'LBR', 'LEMD2', 'LEMD3', 
        'EMD', 'TMPO', 'TOR1AIP1', 'SUN1', 'SUN2', 'SYNE1', 
        'SYNE2', 'BANF1'
    ],
    'HDACs': [
        'HDAC1', 'HDAC2', 'HDAC3', 'HDAC4', 'HDAC5', 
        'HDAC6', 'HDAC7', 'HDAC8', 'HDAC9', 'HDAC10', 
        'HDAC11', 'SIRT1', 'SIRT2', 'SIRT6', 'SIRT7'
    ],
    'BAF_SWI_SNF_complex': [
        'SMARCA2', 'SMARCA4', 'SMARCB1', 'SMARCC1', 'SMARCC2',
        'SMARCD1', 'SMARCD2', 'SMARCD3', 'SMARCE1', 'ARID1A',
        'ARID1B', 'ARID2', 'ACTL6A', 'ACTL6B', 'DPF1', 'DPF2',
        'DPF3', 'PHF10', 'BRD7', 'BRD9', 'BCL7A', 'BCL7B',
        'BCL7C', 'BCL11A', 'BCL11B', 'SS18', 'SS18L1'
    ],
    'Polycomb_complex': [
        'EZH1', 'EZH2', 'EED', 'SUZ12', 'RING1', 'RNF2', 
        'BMI1', 'PCGF1', 'PCGF2', 'PCGF3', 'PCGF5', 'PCGF6',
        'CBX2', 'CBX4', 'CBX6', 'CBX7', 'CBX8'
    ],
    'DNA_methylation': [
        'DNMT1', 'DNMT3A', 'DNMT3B', 'DNMT3L', 'TET1', 
        'TET2', 'TET3', 'UHRF1', 'UHRF2', 'MBD1', 'MBD2',
        'MBD3', 'MBD4', 'MECP2'
    ],
    'cohesin_condensin': [
        'SMC1A', 'SMC1B', 'SMC3', 'RAD21', 'STAG1', 'STAG2',
        'NIPBL', 'MAU2', 'SMC2', 'SMC4', 'NCAPD2', 'NCAPD3',
        'NCAPG', 'NCAPG2', 'NCAPH', 'NCAPH2'
    ],
    'HMGN_proteins': ['HMGN1', 'HMGN2', 'HMGN3', 'HMGN4', 'HMGN5'],
    'heterochromatin_structural': [
        'ATRX', 'DAXX', 'HIRA', 'ASF1A', 'ASF1B', 
        'CHAF1A', 'CHAF1B', 'NAP1L1', 'NAP1L4', 'DEK',
        'HMGA1', 'HMGA2', 'ANP32A', 'ANP32B', 'ANP32E'
    ]
}
```

---

## Output Specifications

### Excel Files

#### Unichromatinization_DE_Analysis_Results.xlsx
| Sheet | Contents |
|-------|----------|
| Summary Statistics | Gene counts per cell type and species |
| Conserved Upregulated | Cross-species conserved upregulated genes |
| Conserved Downregulated | Cross-species conserved downregulated genes |
| Human-Specific Up/Down | Genes only in human |
| Mouse-Specific Up/Down | Genes only in mouse |

#### Chromatin_Genes_Deep_Analysis.xlsx
| Column | Description |
|--------|-------------|
| Gene | Gene symbol |
| Human_Amacrine_vs_Rod | LogFC in human amacrine comparison |
| Human_RGC_vs_Rod | LogFC in human RGC comparison |
| Human_Horizontal_vs_Rod | LogFC in human horizontal comparison |
| Mouse_* | Same for mouse |
| Human_Mean | Mean LogFC across human comparisons |
| Mouse_Mean | Mean LogFC across mouse comparisons |
| Overall_Mean | Mean across all comparisons |

### Figure Files

| File | Format | Resolution | Contents |
|------|--------|------------|----------|
| venn_human_upregulated.png | PNG | 150 DPI | Human 3-way Venn (up) |
| venn_human_downregulated.png | PNG | 150 DPI | Human 3-way Venn (down) |
| venn_mouse_upregulated.png | PNG | 150 DPI | Mouse 3-way Venn (up) |
| venn_mouse_downregulated.png | PNG | 150 DPI | Mouse 3-way Venn (down) |
| venn_cross_species_*.png | PNG | 150 DPI | Human vs Mouse Venn |
| Unichromatinization_Mechanism_Summary.png | PNG | 150 DPI | Summary figure |

### Text Files

| File | Contents |
|------|----------|
| conserved_upregulated_genes.txt | One gene per line |
| conserved_downregulated_genes.txt | One gene per line |
| unichromatinization_upregulated.txt | Filtered candidates (up) |
| unichromatinization_downregulated.txt | Filtered candidates (down) |

---

## Reproducibility Notes

### Random Seed
No random operations are used in this pipeline; results are fully deterministic.

### Version Control
All analysis scripts are version controlled. Results can be reproduced with:
1. Same input data files
2. Same software versions
3. Same threshold parameters

### Validation
Results were validated by:
1. Manual inspection of top candidates
2. Cross-referencing with known chromatin biology
3. Comparison with published retinal transcriptomics

---

## References

1. Cowan CS, et al. (2020). Cell types of the human retina and its organoids at single-cell resolution. Cell, 182(6), 1623-1640.

2. Li et al. (2024). [Mouse retinal single-cell atlas]. iScience.

3. CELLxGENE Census: https://cellxgene.cziscience.com/

4. Wei et al. Conservation in geographical utilization of distinct nuclear chromatin architectures in the vertebrate retinas. [Manuscript]
