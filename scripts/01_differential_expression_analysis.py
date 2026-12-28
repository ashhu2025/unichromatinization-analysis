#!/usr/bin/env python3
"""
Script 01: Differential Expression Analysis for Unichromatinization Study
============================================================================

This script performs the primary differential expression analysis comparing
inner retinal cells (unichromatic: RGC, amacrine, horizontal) against rod 
photoreceptors (dualchromatic).

Author: [Your Name]
Date: [Date]
Version: 1.0

Usage:
------
    python 01_differential_expression_analysis.py

Input:
------
    CELLxGENE differential expression CSV files in data/raw/

Output:
-------
    - results/tables/Unichromatinization_DE_Analysis_Results.xlsx
    - results/gene_lists/conserved_upregulated_genes.txt
    - results/gene_lists/conserved_downregulated_genes.txt

Dependencies:
-------------
    - pandas
    - numpy
    - openpyxl
"""

import pandas as pd
import numpy as np
import os
import sys
from pathlib import Path

# =============================================================================
# CONFIGURATION
# =============================================================================

# Directories (modify as needed)
BASE_DIR = Path(__file__).parent.parent
DATA_DIR = BASE_DIR / 'data' / 'raw'
OUTPUT_DIR = BASE_DIR / 'results'
TABLES_DIR = OUTPUT_DIR / 'tables'
GENE_LISTS_DIR = OUTPUT_DIR / 'gene_lists'

# Statistical thresholds
LOG_FC_THRESHOLD = 0.5    # |log2 fold change| > 0.5
PVALUE_THRESHOLD = 0.05   # Adjusted p-value < 0.05

# File mapping - UPDATE THESE FILENAMES TO MATCH YOUR DATA
# Use the exact filenames from CELLxGENE downloads
FILE_MAPPING = {
    # Primary comparisons: Inner retinal cells (unichromatic) vs Rod (dualchromatic)
    'human': {
        'amacrine_vs_rod': 'differential_expression_results_Human_amacrine_cell_vs_rod_cell_cell_Cowan_et_al___2020__Cell.csv',
        'rgc_vs_rod': 'differential_expression_results_retinal_ganglion_cell_vs_rod_cell_Cowan_et_al___2020__Cell.csv',
        'horizontal_vs_rod': 'differential_expression_results_Humanretina_horizontal_cell_vs_Rod_cell_Cowan_et_al___2020__Cell.csv',
    },
    'mouse': {
        'amacrine_vs_rod': 'differential_expression_results_Mice_amacrine_cell_vs_rod_cell_SS.csv',
        'rgc_vs_rod': 'differential_expression_results_Mice_retinal_ganglion_cell_vs_Rod_cell_SS.csv',
        'horizontal_vs_rod': 'differential_expression_results_Mice_retina_horizontal_cell_vs_Rod_cell_SS.csv',
    }
}

# =============================================================================
# FUNCTIONS
# =============================================================================

def setup_directories():
    """Create output directories if they don't exist."""
    for directory in [OUTPUT_DIR, TABLES_DIR, GENE_LISTS_DIR]:
        directory.mkdir(parents=True, exist_ok=True)
    print(f"Output directories created/verified")


def read_cellxgene_csv(filepath):
    """
    Read differential expression CSV file from CELLxGENE.
    
    CELLxGENE CSV format:
    - Lines starting with '#' contain metadata
    - Data columns: Gene, Log Fold Change, Effect Size, Adjusted P-Value
    
    Parameters:
    -----------
    filepath : str or Path
        Path to the CSV file
        
    Returns:
    --------
    pandas.DataFrame
        DataFrame with standardized column names
    """
    if not os.path.exists(filepath):
        raise FileNotFoundError(f"File not found: {filepath}")
    
    # Read CSV, skipping comment lines
    df = pd.read_csv(filepath, comment='#')
    
    # Standardize column names
    df.columns = ['Gene', 'LogFC', 'EffectSize', 'AdjPValue']
    
    # Ensure numeric columns
    df['LogFC'] = pd.to_numeric(df['LogFC'], errors='coerce')
    df['EffectSize'] = pd.to_numeric(df['EffectSize'], errors='coerce')
    df['AdjPValue'] = pd.to_numeric(df['AdjPValue'], errors='coerce')
    
    # Remove rows with missing gene names
    df = df.dropna(subset=['Gene'])
    
    return df


def categorize_genes(df, logfc_thresh=LOG_FC_THRESHOLD, pval_thresh=PVALUE_THRESHOLD):
    """
    Categorize genes as upregulated, downregulated, or no change.
    
    Criteria:
    - Upregulated: LogFC > threshold AND AdjPValue < threshold
    - Downregulated: LogFC < -threshold AND AdjPValue < threshold
    - No change: Everything else
    
    Parameters:
    -----------
    df : pandas.DataFrame
        Differential expression data with LogFC and AdjPValue columns
    logfc_thresh : float
        Log2 fold change threshold (default: 0.5)
    pval_thresh : float
        Adjusted p-value threshold (default: 0.05)
        
    Returns:
    --------
    dict
        Dictionary with 'upregulated', 'downregulated', 'no_change' gene sets
        and 'df' containing the original dataframe
    """
    # Create boolean masks
    significant = df['AdjPValue'] < pval_thresh
    up_fc = df['LogFC'] > logfc_thresh
    down_fc = df['LogFC'] < -logfc_thresh
    
    # Get gene sets
    upregulated = set(df[up_fc & significant]['Gene'].tolist())
    downregulated = set(df[down_fc & significant]['Gene'].tolist())
    no_change = set(df[~((up_fc | down_fc) & significant)]['Gene'].tolist())
    
    return {
        'upregulated': upregulated,
        'downregulated': downregulated,
        'no_change': no_change,
        'df': df
    }


def convert_mouse_to_human_symbols(mouse_genes):
    """
    Convert mouse gene symbols to human ortholog format.
    
    Simple conversion: Mouse genes (lowercase, e.g., 'Pax6') 
    to human format (uppercase, e.g., 'PAX6')
    
    Parameters:
    -----------
    mouse_genes : set
        Set of mouse gene symbols
        
    Returns:
    --------
    set
        Set of human-formatted gene symbols
    """
    return {gene.upper() for gene in mouse_genes}


def load_all_data():
    """
    Load all differential expression data files.
    
    Returns:
    --------
    dict
        Nested dictionary with structure: results[species][comparison]
    """
    results = {}
    
    for species, comparisons in FILE_MAPPING.items():
        results[species] = {}
        print(f"\nLoading {species.upper()} data:")
        
        for comparison, filename in comparisons.items():
            filepath = DATA_DIR / filename
            
            try:
                df = read_cellxgene_csv(filepath)
                categorized = categorize_genes(df)
                results[species][comparison] = categorized
                
                n_up = len(categorized['upregulated'])
                n_down = len(categorized['downregulated'])
                n_total = len(df)
                
                print(f"  {comparison}: {n_up} up, {n_down} down, {n_total} total genes")
                
            except FileNotFoundError:
                print(f"  WARNING: {filename} not found - skipping")
                results[species][comparison] = None
    
    return results


def find_conserved_genes(results):
    """
    Find genes conserved across all three inner retinal cell types.
    
    Parameters:
    -----------
    results : dict
        Results dictionary from load_all_data()
        
    Returns:
    --------
    dict
        Dictionary with conserved genes for each species and direction
    """
    conserved = {}
    
    for species in ['human', 'mouse']:
        conserved[species] = {}
        
        # Get gene sets for each cell type
        cell_types = ['amacrine_vs_rod', 'rgc_vs_rod', 'horizontal_vs_rod']
        
        # Check if all data is available
        if any(results[species].get(ct) is None for ct in cell_types):
            print(f"  Warning: Missing data for {species}, skipping conservation analysis")
            conserved[species] = {'upregulated': set(), 'downregulated': set()}
            continue
        
        # Find intersection (genes present in ALL three cell types)
        up_sets = [results[species][ct]['upregulated'] for ct in cell_types]
        down_sets = [results[species][ct]['downregulated'] for ct in cell_types]
        
        conserved[species]['upregulated'] = set.intersection(*up_sets)
        conserved[species]['downregulated'] = set.intersection(*down_sets)
        
        print(f"  {species.capitalize()}: {len(conserved[species]['upregulated'])} conserved up, "
              f"{len(conserved[species]['downregulated'])} conserved down")
    
    return conserved


def find_cross_species_conserved(conserved):
    """
    Find genes conserved between human and mouse.
    
    Parameters:
    -----------
    conserved : dict
        Dictionary from find_conserved_genes()
        
    Returns:
    --------
    dict
        Dictionary with cross-species conserved gene sets
    """
    # Convert mouse genes to human format for comparison
    mouse_up_human = convert_mouse_to_human_symbols(conserved['mouse']['upregulated'])
    mouse_down_human = convert_mouse_to_human_symbols(conserved['mouse']['downregulated'])
    
    # Find intersection
    cross_species = {
        'upregulated': conserved['human']['upregulated'] & mouse_up_human,
        'downregulated': conserved['human']['downregulated'] & mouse_down_human
    }
    
    print(f"\nCross-species conserved:")
    print(f"  Upregulated: {len(cross_species['upregulated'])} genes")
    print(f"  Downregulated: {len(cross_species['downregulated'])} genes")
    
    return cross_species


def generate_summary_statistics(results):
    """
    Generate summary statistics table.
    
    Parameters:
    -----------
    results : dict
        Results dictionary from load_all_data()
        
    Returns:
    --------
    pandas.DataFrame
        Summary statistics table
    """
    summary_data = []
    
    for species in ['human', 'mouse']:
        for comparison, data in results[species].items():
            if data is None:
                continue
                
            summary_data.append({
                'Species': species.capitalize(),
                'Comparison': comparison.replace('_', ' ').title(),
                'Upregulated': len(data['upregulated']),
                'Downregulated': len(data['downregulated']),
                'No Change': len(data['no_change']),
                'Total Genes': len(data['df'])
            })
    
    return pd.DataFrame(summary_data)


def save_results(results, conserved, cross_species, summary_df):
    """
    Save all results to files.
    
    Parameters:
    -----------
    results : dict
        Full results dictionary
    conserved : dict
        Within-species conserved genes
    cross_species : dict
        Cross-species conserved genes
    summary_df : pandas.DataFrame
        Summary statistics
    """
    # Save Excel file with multiple sheets
    excel_path = TABLES_DIR / 'Unichromatinization_DE_Analysis_Results.xlsx'
    
    with pd.ExcelWriter(excel_path, engine='openpyxl') as writer:
        # Summary statistics
        summary_df.to_excel(writer, sheet_name='Summary Statistics', index=False)
        
        # Cross-species conserved genes with expression data
        for direction in ['upregulated', 'downregulated']:
            genes = sorted(cross_species[direction])
            
            # Get expression data for each gene
            gene_data = []
            for gene in genes:
                row = {'Gene': gene}
                
                # Human data
                for ct in ['amacrine_vs_rod', 'rgc_vs_rod', 'horizontal_vs_rod']:
                    if results['human'].get(ct):
                        df = results['human'][ct]['df']
                        gene_row = df[df['Gene'] == gene]
                        if len(gene_row) > 0:
                            row[f'Human_{ct}_LogFC'] = gene_row['LogFC'].values[0]
                
                gene_data.append(row)
            
            if gene_data:
                pd.DataFrame(gene_data).to_excel(
                    writer, 
                    sheet_name=f'Conserved {direction.capitalize()}'[:31],  # Excel sheet name limit
                    index=False
                )
        
        # Species-specific genes
        human_specific_up = conserved['human']['upregulated'] - convert_mouse_to_human_symbols(conserved['mouse']['upregulated'])
        human_specific_down = conserved['human']['downregulated'] - convert_mouse_to_human_symbols(conserved['mouse']['downregulated'])
        
        pd.DataFrame({'Gene': sorted(human_specific_up)}).to_excel(
            writer, sheet_name='Human-Specific Up', index=False)
        pd.DataFrame({'Gene': sorted(human_specific_down)}).to_excel(
            writer, sheet_name='Human-Specific Down', index=False)
    
    print(f"\nSaved: {excel_path}")
    
    # Save gene lists as text files
    for direction, genes in cross_species.items():
        txt_path = GENE_LISTS_DIR / f'conserved_{direction}_genes.txt'
        with open(txt_path, 'w') as f:
            f.write('\n'.join(sorted(genes)))
        print(f"Saved: {txt_path}")


# =============================================================================
# MAIN EXECUTION
# =============================================================================

def main():
    """Main execution function."""
    print("=" * 70)
    print("UNICHROMATINIZATION DIFFERENTIAL EXPRESSION ANALYSIS")
    print("=" * 70)
    
    # Setup
    setup_directories()
    
    # Step 1: Load all data
    print("\n[STEP 1] Loading differential expression data...")
    results = load_all_data()
    
    # Step 2: Find within-species conserved genes
    print("\n[STEP 2] Finding genes conserved across all inner retinal cell types...")
    conserved = find_conserved_genes(results)
    
    # Step 3: Find cross-species conserved genes
    print("\n[STEP 3] Finding cross-species conserved genes...")
    cross_species = find_cross_species_conserved(conserved)
    
    # Step 4: Generate summary statistics
    print("\n[STEP 4] Generating summary statistics...")
    summary_df = generate_summary_statistics(results)
    
    # Step 5: Save results
    print("\n[STEP 5] Saving results...")
    save_results(results, conserved, cross_species, summary_df)
    
    # Print final summary
    print("\n" + "=" * 70)
    print("ANALYSIS COMPLETE")
    print("=" * 70)
    print(f"\nFinal Results:")
    print(f"  Cross-species conserved UPREGULATED: {len(cross_species['upregulated'])} genes")
    print(f"  Cross-species conserved DOWNREGULATED: {len(cross_species['downregulated'])} genes")
    
    return results, conserved, cross_species


if __name__ == "__main__":
    results, conserved, cross_species = main()
