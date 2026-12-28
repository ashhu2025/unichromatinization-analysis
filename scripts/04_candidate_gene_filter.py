#!/usr/bin/env python3
"""
Script 04: Candidate Gene Filter
=================================

This script filters unichromatinization candidate genes by removing:
1. Genes differentially expressed between unichromatic cell types 
   (amacrine vs RGC) - these are cell-type-specific, not architecture-specific
2. Optionally, genes also changed in cone vs rod comparison 
   (both dualchromatic)

The goal is to identify genes SPECIFICALLY associated with the 
unichromatic nuclear architecture, not just inner retinal cell identity.

Author: [Your Name]
Date: [Date]
Version: 1.0

Usage:
------
    python 04_candidate_gene_filter.py

Input:
------
    CELLxGENE differential expression CSV files in data/raw/
    Including control comparisons:
    - Amacrine vs RGC (both unichromatic - negative control)
    - Cone vs Rod (both dualchromatic - negative control)

Output:
-------
    - results/tables/Unichromatinization_Candidate_Genes.xlsx
    - results/gene_lists/unichromatinization_upregulated.txt
    - results/gene_lists/unichromatinization_downregulated.txt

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
GENE_LISTS_DIR = OUTPUT_DIR / 'gene_lists'

# Thresholds
LOG_FC_THRESHOLD = 0.5
PVALUE_THRESHOLD = 0.05

# Primary comparison files (unichromatic vs dualchromatic)
PRIMARY_FILES = {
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

# Control comparison files (for filtering)
CONTROL_FILES = {
    'human': {
        # Amacrine vs RGC: both unichromatic, so DE genes are cell-type specific
        'amacrine_vs_rgc': 'differential_expression_results_Human_amacrine_cell_vs_retinal_ganglion_cell_Cowan_et_al__2020__Cell.csv',
        # Cone vs Rod: both dualchromatic
        'cone_vs_rod': 'differential_expression_results_Human_retinal_cone_cell_vs_rod_cell_Cowan_et_al__2020__Cell.csv',
    },
    'mouse': {
        'amacrine_vs_rgc': 'differential_expression_results_Mice_amacrine_cell_vs_retinal_ganglion_cell_SS_negative_control.csv',
        'cone_vs_rod': 'differential_expression_results_Mice_retinal_cone_cell_vs_Rod_cell_SS_negative_control.csv',
    }
}

# =============================================================================
# FUNCTIONS
# =============================================================================

def read_de_file(filepath):
    """Read differential expression CSV file."""
    if not os.path.exists(filepath):
        return None
    df = pd.read_csv(filepath, comment='#')
    df.columns = ['Gene', 'LogFC', 'EffectSize', 'AdjPValue']
    df['AdjPValue'] = pd.to_numeric(df['AdjPValue'], errors='coerce')
    df['LogFC'] = pd.to_numeric(df['LogFC'], errors='coerce')
    return df


def get_de_genes(df, direction='up'):
    """Get differentially expressed genes."""
    if df is None:
        return set()
    
    significant = df['AdjPValue'] < PVALUE_THRESHOLD
    
    if direction == 'up':
        return set(df[(df['LogFC'] > LOG_FC_THRESHOLD) & significant]['Gene'].tolist())
    else:
        return set(df[(df['LogFC'] < -LOG_FC_THRESHOLD) & significant]['Gene'].tolist())


def convert_mouse_to_human(gene_set):
    """Convert mouse gene symbols to human format."""
    return {g.upper() for g in gene_set}


def load_primary_data():
    """Load primary comparison data (unichromatic vs rod)."""
    data = {}
    
    for species, comparisons in PRIMARY_FILES.items():
        data[species] = {}
        for comparison, filename in comparisons.items():
            filepath = DATA_DIR / filename
            df = read_de_file(filepath)
            if df is not None:
                data[species][comparison] = {
                    'df': df,
                    'up': get_de_genes(df, 'up'),
                    'down': get_de_genes(df, 'down')
                }
            else:
                print(f"  Warning: {filename} not found")
                data[species][comparison] = None
    
    return data


def load_control_data():
    """Load control comparison data for filtering."""
    control_genes = {
        'amacrine_vs_rgc': set(),
        'cone_vs_rod': set()
    }
    
    for species, comparisons in CONTROL_FILES.items():
        for comparison, filename in comparisons.items():
            filepath = DATA_DIR / filename
            df = read_de_file(filepath)
            
            if df is not None:
                up_genes = get_de_genes(df, 'up')
                down_genes = get_de_genes(df, 'down')
                
                # Convert mouse to human format
                if species == 'mouse':
                    up_genes = convert_mouse_to_human(up_genes)
                    down_genes = convert_mouse_to_human(down_genes)
                
                # Add to control set (both directions)
                control_genes[comparison].update(up_genes)
                control_genes[comparison].update(down_genes)
                
                print(f"  {species} {comparison}: {len(up_genes)} up, {len(down_genes)} down")
    
    return control_genes


def get_cross_species_conserved(data):
    """Get genes conserved across all cell types and both species."""
    # Human conserved
    human_up = (data['human']['amacrine_vs_rod']['up'] & 
                data['human']['rgc_vs_rod']['up'] & 
                data['human']['horizontal_vs_rod']['up'])
    
    human_down = (data['human']['amacrine_vs_rod']['down'] & 
                  data['human']['rgc_vs_rod']['down'] & 
                  data['human']['horizontal_vs_rod']['down'])
    
    # Mouse conserved (convert to human format)
    mouse_up = convert_mouse_to_human(
        data['mouse']['amacrine_vs_rod']['up'] & 
        data['mouse']['rgc_vs_rod']['up'] & 
        data['mouse']['horizontal_vs_rod']['up']
    )
    
    mouse_down = convert_mouse_to_human(
        data['mouse']['amacrine_vs_rod']['down'] & 
        data['mouse']['rgc_vs_rod']['down'] & 
        data['mouse']['horizontal_vs_rod']['down']
    )
    
    # Cross-species intersection
    cross_species = {
        'upregulated': human_up & mouse_up,
        'downregulated': human_down & mouse_down
    }
    
    return cross_species, {'human_up': human_up, 'human_down': human_down,
                           'mouse_up': mouse_up, 'mouse_down': mouse_down}


def filter_candidates(cross_species, control_genes, filter_amacrine_rgc=True, filter_cone_rod=False):
    """
    Filter candidate genes by removing control comparison genes.
    
    Parameters:
    -----------
    cross_species : dict
        Cross-species conserved gene sets
    control_genes : dict
        Control comparison gene sets
    filter_amacrine_rgc : bool
        Remove genes DE in amacrine vs RGC (recommended)
    filter_cone_rod : bool
        Remove genes DE in cone vs rod (optional)
        
    Returns:
    --------
    dict
        Filtered gene sets
    """
    filtered = {
        'upregulated': cross_species['upregulated'].copy(),
        'downregulated': cross_species['downregulated'].copy()
    }
    
    genes_to_remove = set()
    
    if filter_amacrine_rgc:
        genes_to_remove.update(control_genes['amacrine_vs_rgc'])
        print(f"  Removing {len(control_genes['amacrine_vs_rgc'])} amacrine-RGC genes")
    
    if filter_cone_rod:
        genes_to_remove.update(control_genes['cone_vs_rod'])
        print(f"  Removing {len(control_genes['cone_vs_rod'])} cone-rod genes")
    
    # Apply filter
    filtered['upregulated'] = filtered['upregulated'] - genes_to_remove
    filtered['downregulated'] = filtered['downregulated'] - genes_to_remove
    
    return filtered


def compile_expression_data(filtered_genes, data):
    """
    Compile detailed expression data for filtered candidates.
    
    Parameters:
    -----------
    filtered_genes : dict
        Filtered gene sets
    data : dict
        Full expression data
        
    Returns:
    --------
    tuple
        (upregulated_df, downregulated_df)
    """
    results_up = []
    results_down = []
    
    for gene in sorted(filtered_genes['upregulated']):
        row = {'Gene': gene}
        
        # Get human expression data
        for ct in ['amacrine_vs_rod', 'rgc_vs_rod', 'horizontal_vs_rod']:
            if data['human'].get(ct):
                df = data['human'][ct]['df']
                gene_data = df[df['Gene'] == gene]
                if len(gene_data) > 0:
                    row[f'Human_{ct}_LogFC'] = gene_data['LogFC'].values[0]
                    row[f'Human_{ct}_Pval'] = gene_data['AdjPValue'].values[0]
        
        results_up.append(row)
    
    for gene in sorted(filtered_genes['downregulated']):
        row = {'Gene': gene}
        
        for ct in ['amacrine_vs_rod', 'rgc_vs_rod', 'horizontal_vs_rod']:
            if data['human'].get(ct):
                df = data['human'][ct]['df']
                gene_data = df[df['Gene'] == gene]
                if len(gene_data) > 0:
                    row[f'Human_{ct}_LogFC'] = gene_data['LogFC'].values[0]
                    row[f'Human_{ct}_Pval'] = gene_data['AdjPValue'].values[0]
        
        results_down.append(row)
    
    return pd.DataFrame(results_up), pd.DataFrame(results_down)


def save_results(cross_species, filtered, df_up, df_down, species_data):
    """Save all results to files."""
    
    # Create output directories
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    GENE_LISTS_DIR.mkdir(parents=True, exist_ok=True)
    
    # Save Excel file
    excel_path = TABLES_DIR / 'Unichromatinization_Candidate_Genes.xlsx'
    
    with pd.ExcelWriter(excel_path, engine='openpyxl') as writer:
        # Summary
        summary = pd.DataFrame({
            'Category': [
                'Cross-species conserved upregulated',
                'Cross-species conserved downregulated',
                'Filtered upregulated (unichromatinization-specific)',
                'Filtered downregulated (unichromatinization-specific)',
            ],
            'Count': [
                len(cross_species['upregulated']),
                len(cross_species['downregulated']),
                len(filtered['upregulated']),
                len(filtered['downregulated']),
            ]
        })
        summary.to_excel(writer, sheet_name='Summary', index=False)
        
        # Filtered candidates with expression data
        if len(df_up) > 0:
            df_up.to_excel(writer, sheet_name='Upregulated_Candidates', index=False)
        if len(df_down) > 0:
            df_down.to_excel(writer, sheet_name='Downregulated_Candidates', index=False)
        
        # Full conserved gene lists
        pd.DataFrame({'Gene': sorted(cross_species['upregulated'])}).to_excel(
            writer, sheet_name='All_Conserved_Up', index=False)
        pd.DataFrame({'Gene': sorted(cross_species['downregulated'])}).to_excel(
            writer, sheet_name='All_Conserved_Down', index=False)
        
        # Species-specific genes
        human_specific_up = species_data['human_up'] - species_data['mouse_up']
        human_specific_down = species_data['human_down'] - species_data['mouse_down']
        mouse_specific_up = species_data['mouse_up'] - species_data['human_up']
        mouse_specific_down = species_data['mouse_down'] - species_data['human_down']
        
        pd.DataFrame({'Gene': sorted(human_specific_up)}).to_excel(
            writer, sheet_name='Human-Specific_Up', index=False)
        pd.DataFrame({'Gene': sorted(mouse_specific_up)}).to_excel(
            writer, sheet_name='Mouse-Specific_Up', index=False)
    
    print(f"  Saved: {excel_path}")
    
    # Save text files
    up_path = GENE_LISTS_DIR / 'unichromatinization_upregulated.txt'
    down_path = GENE_LISTS_DIR / 'unichromatinization_downregulated.txt'
    
    with open(up_path, 'w') as f:
        f.write('\n'.join(sorted(filtered['upregulated'])))
    
    with open(down_path, 'w') as f:
        f.write('\n'.join(sorted(filtered['downregulated'])))
    
    print(f"  Saved: {up_path}")
    print(f"  Saved: {down_path}")


# =============================================================================
# MAIN EXECUTION
# =============================================================================

def main():
    """Main execution function."""
    print("=" * 70)
    print("UNICHROMATINIZATION CANDIDATE GENE FILTERING")
    print("=" * 70)
    
    # Step 1: Load primary data
    print("\n[STEP 1] Loading primary comparison data...")
    primary_data = load_primary_data()
    
    # Step 2: Load control data
    print("\n[STEP 2] Loading control comparison data...")
    control_genes = load_control_data()
    
    # Step 3: Get cross-species conserved genes
    print("\n[STEP 3] Identifying cross-species conserved genes...")
    cross_species, species_data = get_cross_species_conserved(primary_data)
    
    print(f"  Cross-species upregulated: {len(cross_species['upregulated'])}")
    print(f"  Cross-species downregulated: {len(cross_species['downregulated'])}")
    
    # Step 4: Filter candidates
    print("\n[STEP 4] Filtering to unichromatinization-specific candidates...")
    filtered = filter_candidates(
        cross_species, 
        control_genes,
        filter_amacrine_rgc=True,  # Remove cell-type specific genes
        filter_cone_rod=False      # Keep for now (both dualchromatic)
    )
    
    print(f"  Filtered upregulated: {len(filtered['upregulated'])}")
    print(f"  Filtered downregulated: {len(filtered['downregulated'])}")
    print(f"  Removed from upregulated: {len(cross_species['upregulated']) - len(filtered['upregulated'])}")
    print(f"  Removed from downregulated: {len(cross_species['downregulated']) - len(filtered['downregulated'])}")
    
    # Step 5: Compile expression data
    print("\n[STEP 5] Compiling expression data...")
    df_up, df_down = compile_expression_data(filtered, primary_data)
    
    # Step 6: Save results
    print("\n[STEP 6] Saving results...")
    save_results(cross_species, filtered, df_up, df_down, species_data)
    
    # Print final results
    print("\n" + "=" * 70)
    print("FINAL UNICHROMATINIZATION CANDIDATE GENES")
    print("=" * 70)
    
    print(f"\nUPREGULATED ({len(filtered['upregulated'])} genes):")
    for gene in sorted(filtered['upregulated']):
        print(f"  {gene}")
    
    print(f"\nDOWNREGULATED ({len(filtered['downregulated'])} genes):")
    for i, gene in enumerate(sorted(filtered['downregulated'])):
        if i < 20:
            print(f"  {gene}")
        elif i == 20:
            print(f"  ... and {len(filtered['downregulated']) - 20} more")
            break
    
    return filtered


if __name__ == "__main__":
    filtered_genes = main()
