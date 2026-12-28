#!/usr/bin/env python3
"""
Script 03: Deep Chromatin Gene Analysis
========================================

This script performs a comprehensive analysis of chromatin-related gene 
expression in unichromatic vs dualchromatic cells. It searches for expression 
changes in curated lists of genes involved in:

- Heterochromatin establishment and maintenance
- Nuclear lamina and heterochromatin anchoring
- Chromatin remodeling complexes
- Histone modifications
- DNA methylation

Author: [Your Name]
Date: [Date]
Version: 1.0

Usage:
------
    python 03_chromatin_gene_analysis.py

Input:
------
    CELLxGENE differential expression CSV files in data/raw/

Output:
-------
    - results/tables/Chromatin_Genes_Deep_Analysis.xlsx
    - Console output with key findings

Dependencies:
-------------
    - pandas
    - numpy
    - openpyxl
"""

import pandas as pd
import numpy as np
import os
from pathlib import Path

# =============================================================================
# CONFIGURATION
# =============================================================================

BASE_DIR = Path(__file__).parent.parent
DATA_DIR = BASE_DIR / 'data' / 'raw'
OUTPUT_DIR = BASE_DIR / 'results'
TABLES_DIR = OUTPUT_DIR / 'tables'

# File mapping
FILE_MAPPING = {
    'Human_Amacrine_vs_Rod': 'differential_expression_results_Human_amacrine_cell_vs_rod_cell_cell_Cowan_et_al___2020__Cell.csv',
    'Human_RGC_vs_Rod': 'differential_expression_results_retinal_ganglion_cell_vs_rod_cell_Cowan_et_al___2020__Cell.csv',
    'Human_Horizontal_vs_Rod': 'differential_expression_results_Humanretina_horizontal_cell_vs_Rod_cell_Cowan_et_al___2020__Cell.csv',
    'Mouse_Amacrine_vs_Rod': 'differential_expression_results_Mice_amacrine_cell_vs_rod_cell_SS.csv',
    'Mouse_RGC_vs_Rod': 'differential_expression_results_Mice_retinal_ganglion_cell_vs_Rod_cell_SS.csv',
    'Mouse_Horizontal_vs_Rod': 'differential_expression_results_Mice_retina_horizontal_cell_vs_Rod_cell_SS.csv',
}

# =============================================================================
# CURATED CHROMATIN GENE LISTS
# =============================================================================

CHROMATIN_GENE_CATEGORIES = {
    # H3K9 methyltransferases - write heterochromatin marks
    'H3K9_methyltransferases': [
        'SUV39H1', 'SUV39H2',  # H3K9me3 writers (constitutive heterochromatin)
        'SETDB1', 'SETDB2',    # H3K9me3 writers
        'EHMT1', 'EHMT2',      # G9a/GLP - H3K9me1/me2 writers
        'PRDM2', 'PRDM3', 'PRDM16',  # H3K9 methyltransferases
    ],
    
    # HP1 proteins - read H3K9me3, structural heterochromatin
    'HP1_proteins': [
        'CBX1',   # HP1β
        'CBX3',   # HP1γ
        'CBX5',   # HP1α
    ],
    
    # H4K20 methyltransferases - heterochromatin marks
    'H4K20_methyltransferases': [
        'KMT5A', 'SETD8',      # H4K20me1 writer
        'KMT5B', 'SUV420H1',   # H4K20me2/me3 writer
        'KMT5C', 'SUV420H2',   # H4K20me2/me3 writer
    ],
    
    # Nuclear lamina - anchors heterochromatin at nuclear periphery
    'nuclear_lamina': [
        'LMNA',      # Lamin A/C
        'LMNB1',     # Lamin B1 - major heterochromatin anchor
        'LMNB2',     # Lamin B2
        'LBR',       # Lamin B receptor
        'LEMD2',     # LEM domain protein
        'LEMD3',     # LEM domain protein
        'EMD',       # Emerin
        'TMPO',      # LAP2 (thymopoietin)
        'TOR1AIP1',  # LAP1
        'SUN1', 'SUN2',  # SUN domain proteins
        'SYNE1', 'SYNE2',  # Nesprin 1/2
        'BANF1',     # BAF - bridges lamina to chromatin
    ],
    
    # Histone deacetylases - chromatin compaction
    'HDACs': [
        'HDAC1', 'HDAC2', 'HDAC3',  # Class I HDACs
        'HDAC4', 'HDAC5', 'HDAC6', 'HDAC7', 'HDAC8', 'HDAC9', 'HDAC10',  # Class II
        'HDAC11',  # Class IV
        'SIRT1', 'SIRT2', 'SIRT6', 'SIRT7',  # Sirtuins (Class III)
    ],
    
    # BAF/SWI-SNF complex - chromatin remodeling
    # Key: ACTL6A (proliferative) vs ACTL6B (neuronal) switch
    'BAF_SWI_SNF_complex': [
        'SMARCA2', 'SMARCA4',  # ATPase subunits (BRM, BRG1)
        'SMARCB1',  # SNF5/INI1
        'SMARCC1', 'SMARCC2',  # BAF155, BAF170
        'SMARCD1', 'SMARCD2', 'SMARCD3',  # BAF60a/b/c
        'SMARCE1',  # BAF57
        'ARID1A', 'ARID1B',  # BAF250a/b
        'ARID2',    # BAF200
        'ACTL6A',   # BAF53a - PROLIFERATIVE (downregulated in neurons)
        'ACTL6B',   # BAF53b - NEURONAL (upregulated in neurons)
        'DPF1', 'DPF2', 'DPF3',  # BAF45b/d/c
        'PHF10',    # BAF45a
        'BRD7', 'BRD9',  # Bromodomain proteins
        'BCL7A', 'BCL7B', 'BCL7C',
        'BCL11A', 'BCL11B',
        'SS18', 'SS18L1',
    ],
    
    # Polycomb complex - H3K27me3, gene silencing
    'Polycomb_complex': [
        'EZH1', 'EZH2',  # H3K27 methyltransferases (PRC2)
        'EED', 'SUZ12',  # PRC2 core subunits
        'RING1', 'RNF2',  # PRC1 E3 ligases
        'BMI1',   # PRC1 component
        'PCGF1', 'PCGF2', 'PCGF3', 'PCGF5', 'PCGF6',
        'CBX2', 'CBX4', 'CBX6', 'CBX7', 'CBX8',  # Chromobox proteins (PRC1)
    ],
    
    # DNA methylation machinery
    'DNA_methylation': [
        'DNMT1',    # Maintenance methyltransferase
        'DNMT3A', 'DNMT3B',  # De novo methyltransferases
        'DNMT3L',   # Regulatory factor
        'TET1', 'TET2', 'TET3',  # DNA demethylases
        'UHRF1', 'UHRF2',  # DNMT1 recruiters
        'MBD1', 'MBD2', 'MBD3', 'MBD4',  # Methyl-CpG binding
        'MECP2',    # Major heterochromatin protein
    ],
    
    # Histone demethylases - can remove heterochromatin marks
    'histone_demethylases': [
        'KDM1A', 'KDM1B',  # LSD1/2 - H3K4/K9 demethylases
        'KDM3A', 'KDM3B',  # JMJD1A/B - H3K9me1/2 demethylases
        'KDM4A', 'KDM4B', 'KDM4C', 'KDM4D',  # H3K9me3 demethylases
        'KDM5A', 'KDM5B', 'KDM5C', 'KDM5D',  # H3K4 demethylases
        'KDM6A', 'KDM6B',  # H3K27 demethylases
        'KDM7A', 'PHF2', 'PHF8',
        'JMJD1C',
    ],
    
    # Cohesin complex - 3D chromatin organization
    'cohesin_complex': [
        'SMC1A', 'SMC1B',  # Cohesin core
        'SMC3',    # Cohesin core
        'RAD21',   # Cohesin core (kleisin)
        'STAG1', 'STAG2',  # Cohesin accessory
        'NIPBL',   # Cohesin loader
        'MAU2',    # Cohesin loader
    ],
    
    # Condensin complex - chromosome condensation
    'condensin_complex': [
        'SMC2', 'SMC4',  # Condensin core
        'NCAPD2', 'NCAPD3',
        'NCAPG', 'NCAPG2',
        'NCAPH', 'NCAPH2',
    ],
    
    # HMGN proteins - nucleosome binding, chromatin architecture
    'HMGN_proteins': [
        'HMGN1', 'HMGN2', 'HMGN3', 'HMGN4', 'HMGN5',
    ],
    
    # High mobility group proteins
    'HMG_proteins': [
        'HMGB1', 'HMGB2', 'HMGB3',  # DNA bending
        'HMGA1', 'HMGA2',  # AT-hook proteins
    ],
    
    # Heterochromatin structural proteins
    'heterochromatin_structural': [
        'ATRX',    # H3.3 chaperone, heterochromatin
        'DAXX',    # H3.3 chaperone
        'HIRA',    # H3.3 chaperone (euchromatin)
        'ASF1A', 'ASF1B',  # Histone chaperones
        'CHAF1A', 'CHAF1B',  # CAF-1 complex
        'NAP1L1', 'NAP1L4',  # Nucleosome assembly
        'DEK',     # Chromatin architectural
        'ANP32A', 'ANP32B', 'ANP32E',  # Histone chaperones
    ],
    
    # NuRD complex - nucleosome remodeling and deacetylase
    'NuRD_complex': [
        'CHD3', 'CHD4', 'CHD5',  # ATPase subunits
        'MTA1', 'MTA2', 'MTA3',
        'GATAD2A', 'GATAD2B',
        'RBBP4', 'RBBP7',
    ],
    
    # INO80 complex - chromatin remodeling
    'INO80_complex': [
        'INO80', 'INO80B', 'INO80C', 'INO80D', 'INO80E',
        'ACTR5', 'ACTR8',
    ],
    
    # Topoisomerases - DNA topology
    'topoisomerases': [
        'TOP1',    # Topoisomerase I
        'TOP2A', 'TOP2B',  # Topoisomerase II
    ],
    
    # CTCF and chromatin boundaries
    'chromatin_boundaries': [
        'CTCF',    # Major insulator protein
        'CTCFL',   # BORIS
        'YY1',     # Yin Yang 1
        'ZNF143',
    ],
    
    # Photoreceptor transcription factors (control)
    'photoreceptor_TFs': [
        'CRX',     # Cone-rod homeobox
        'NRL',     # Neural retina leucine zipper
        'NR2E3',   # Photoreceptor-specific nuclear receptor
        'OTX2',    # Orthodenticle homeobox 2
        'RORB',    # RAR-related orphan receptor beta
    ],
}

# Flatten all genes into a single set
ALL_CHROMATIN_GENES = set()
for genes in CHROMATIN_GENE_CATEGORIES.values():
    ALL_CHROMATIN_GENES.update(genes)

print(f"Total chromatin-related genes in database: {len(ALL_CHROMATIN_GENES)}")

# =============================================================================
# FUNCTIONS
# =============================================================================

def read_de_file(filepath):
    """Read differential expression CSV file."""
    df = pd.read_csv(filepath, comment='#')
    df.columns = ['Gene', 'LogFC', 'EffectSize', 'AdjPValue']
    df['AdjPValue'] = pd.to_numeric(df['AdjPValue'], errors='coerce')
    df['LogFC'] = pd.to_numeric(df['LogFC'], errors='coerce')
    return df


def search_chromatin_genes(df, gene_list):
    """
    Search for chromatin genes in differential expression data.
    
    Searches at ANY expression level (not just significant) to capture
    modest but potentially biologically meaningful changes.
    
    Parameters:
    -----------
    df : pandas.DataFrame
        Differential expression data
    gene_list : set
        Set of gene symbols to search for
        
    Returns:
    --------
    pandas.DataFrame
        Expression data for found chromatin genes
    """
    results = []
    gene_upper_map = {g.upper(): g for g in gene_list}
    
    for _, row in df.iterrows():
        gene_upper = str(row['Gene']).upper()
        if gene_upper in gene_upper_map:
            results.append({
                'Gene': row['Gene'],
                'Canonical_Name': gene_upper_map[gene_upper],
                'LogFC': row['LogFC'],
                'EffectSize': row['EffectSize'],
                'AdjPValue': row['AdjPValue']
            })
    
    return pd.DataFrame(results)


def categorize_gene(gene_symbol):
    """
    Get the functional category for a gene.
    
    Parameters:
    -----------
    gene_symbol : str
        Gene symbol to categorize
        
    Returns:
    --------
    str
        Category name or 'Unknown'
    """
    gene_upper = gene_symbol.upper()
    for category, genes in CHROMATIN_GENE_CATEGORIES.items():
        if gene_upper in [g.upper() for g in genes]:
            return category
    return 'Unknown'


def analyze_consistency(pivot_df):
    """
    Analyze consistency of expression changes across comparisons.
    
    Parameters:
    -----------
    pivot_df : pandas.DataFrame
        Pivoted expression data with genes as rows, comparisons as columns
        
    Returns:
    --------
    pandas.DataFrame
        DataFrame with consistency metrics added
    """
    human_cols = [c for c in pivot_df.columns if c.startswith('Human_')]
    mouse_cols = [c for c in pivot_df.columns if c.startswith('Mouse_')]
    
    # Count consistent direction
    def count_direction(row, cols, direction):
        if direction == 'up':
            return sum(1 for c in cols if pd.notna(row.get(c)) and row[c] > 0)
        else:
            return sum(1 for c in cols if pd.notna(row.get(c)) and row[c] < 0)
    
    # Calculate means
    pivot_df['Human_Mean'] = pivot_df[human_cols].mean(axis=1)
    pivot_df['Mouse_Mean'] = pivot_df[mouse_cols].mean(axis=1)
    pivot_df['Overall_Mean'] = pivot_df[['Human_Mean', 'Mouse_Mean']].mean(axis=1)
    
    # Count consistency
    pivot_df['Human_Up_Count'] = pivot_df.apply(
        lambda r: count_direction(r, human_cols, 'up'), axis=1)
    pivot_df['Human_Down_Count'] = pivot_df.apply(
        lambda r: count_direction(r, human_cols, 'down'), axis=1)
    pivot_df['Mouse_Up_Count'] = pivot_df.apply(
        lambda r: count_direction(r, mouse_cols, 'up'), axis=1)
    pivot_df['Mouse_Down_Count'] = pivot_df.apply(
        lambda r: count_direction(r, mouse_cols, 'down'), axis=1)
    
    return pivot_df


def print_category_analysis(pivot_df):
    """
    Print analysis results organized by gene category.
    """
    print("\n" + "=" * 70)
    print("ANALYSIS BY GENE CATEGORY")
    print("=" * 70)
    
    for category, genes in CHROMATIN_GENE_CATEGORIES.items():
        print(f"\n{category.replace('_', ' ').upper()}:")
        print("-" * 50)
        
        for gene in genes:
            gene_upper = gene.upper()
            if gene_upper in pivot_df.index:
                row = pivot_df.loc[gene_upper]
                human_mean = row.get('Human_Mean', np.nan)
                mouse_mean = row.get('Mouse_Mean', np.nan)
                overall = row.get('Overall_Mean', np.nan)
                
                if pd.notna(overall):
                    direction = '↑' if overall > 0 else '↓' if overall < 0 else '–'
                    h_str = f"{human_mean:.2f}" if pd.notna(human_mean) else "N/A"
                    m_str = f"{mouse_mean:.2f}" if pd.notna(mouse_mean) else "N/A"
                    print(f"  {gene:12s}: Human={h_str:>6s}, Mouse={m_str:>6s}  [{direction}]")
                else:
                    print(f"  {gene:12s}: No data")
            else:
                print(f"  {gene:12s}: Not detected")


def identify_key_candidates(pivot_df):
    """
    Identify key unichromatinization candidate genes.
    """
    print("\n" + "=" * 70)
    print("KEY UNICHROMATINIZATION CANDIDATES")
    print("=" * 70)
    
    # Consistently downregulated (3/3 human AND 3/3 mouse)
    print("\n>>> CONSISTENTLY DOWNREGULATED (potential heterochromatin drivers):")
    consistent_down = pivot_df[
        (pivot_df['Human_Down_Count'] == 3) & 
        (pivot_df['Mouse_Down_Count'] == 3)
    ].sort_values('Overall_Mean')
    
    for gene in consistent_down.index[:20]:
        mean_lfc = consistent_down.loc[gene, 'Overall_Mean']
        category = categorize_gene(gene)
        print(f"    {gene:12s}: {mean_lfc:>6.2f}  ({category})")
    
    # Consistently upregulated
    print("\n>>> CONSISTENTLY UPREGULATED (potential chromatin remodelers):")
    consistent_up = pivot_df[
        (pivot_df['Human_Up_Count'] == 3) & 
        (pivot_df['Mouse_Up_Count'] == 3)
    ].sort_values('Overall_Mean', ascending=False)
    
    for gene in consistent_up.index[:10]:
        mean_lfc = consistent_up.loc[gene, 'Overall_Mean']
        category = categorize_gene(gene)
        print(f"    {gene:12s}: {mean_lfc:>6.2f}  ({category})")
    
    return consistent_down, consistent_up


# =============================================================================
# MAIN EXECUTION
# =============================================================================

def main():
    """Main execution function."""
    print("=" * 70)
    print("DEEP CHROMATIN GENE ANALYSIS")
    print("Searching for chromatin machinery changes in unichromatic cells")
    print("=" * 70)
    
    # Setup
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    
    # Load all data and search for chromatin genes
    print("\n[STEP 1] Loading data and searching for chromatin genes...")
    
    all_chromatin_results = []
    
    for name, filename in FILE_MAPPING.items():
        filepath = DATA_DIR / filename
        if filepath.exists():
            df = read_de_file(filepath)
            chromatin_df = search_chromatin_genes(df, ALL_CHROMATIN_GENES)
            chromatin_df['Comparison'] = name
            all_chromatin_results.append(chromatin_df)
            print(f"  {name}: Found {len(chromatin_df)} chromatin genes")
        else:
            print(f"  WARNING: {filename} not found")
    
    # Combine results
    combined = pd.concat(all_chromatin_results, ignore_index=True)
    
    # Pivot to create gene x comparison matrix
    print("\n[STEP 2] Creating expression matrix...")
    pivot = combined.pivot_table(
        index='Canonical_Name',
        columns='Comparison',
        values='LogFC',
        aggfunc='first'
    )
    
    # Analyze consistency
    print("\n[STEP 3] Analyzing expression consistency...")
    pivot = analyze_consistency(pivot)
    
    # Add category information
    pivot['Category'] = [categorize_gene(g) for g in pivot.index]
    
    # Print category analysis
    print_category_analysis(pivot)
    
    # Identify key candidates
    consistent_down, consistent_up = identify_key_candidates(pivot)
    
    # Save results
    print("\n[STEP 4] Saving results...")
    
    # Sort by overall mean for output
    pivot_sorted = pivot.sort_values('Overall_Mean')
    pivot_sorted.to_excel(TABLES_DIR / 'Chromatin_Genes_Deep_Analysis.xlsx')
    print(f"  Saved: Chromatin_Genes_Deep_Analysis.xlsx")
    
    # Print final summary
    print("\n" + "=" * 70)
    print("ANALYSIS SUMMARY")
    print("=" * 70)
    print(f"\nTotal chromatin genes analyzed: {len(pivot)}")
    print(f"Consistently downregulated (6/6): {len(consistent_down)}")
    print(f"Consistently upregulated (6/6): {len(consistent_up)}")
    
    # Highlight BAF switch
    print("\n>>> KEY FINDING: BAF COMPLEX SUBUNIT SWITCH")
    for gene in ['ACTL6A', 'ACTL6B', 'SMARCA4']:
        if gene in pivot.index:
            mean = pivot.loc[gene, 'Overall_Mean']
            direction = 'UP' if mean > 0 else 'DOWN'
            print(f"    {gene}: {mean:.2f} ({direction})")
    
    return pivot


if __name__ == "__main__":
    results = main()
