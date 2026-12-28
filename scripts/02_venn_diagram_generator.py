#!/usr/bin/env python3
"""
Script 02: Venn Diagram Generator for Unichromatinization Analysis
===================================================================

This script creates Venn diagrams showing:
1. Overlap between three inner retinal cell types within each species
2. Cross-species overlap between human and mouse conserved genes

Author: [Your Name]
Date: [Date]
Version: 1.0

Usage:
------
    python 02_venn_diagram_generator.py

Input:
------
    CELLxGENE differential expression CSV files in data/raw/

Output:
-------
    - results/figures/venn_human_upregulated.png
    - results/figures/venn_human_downregulated.png
    - results/figures/venn_mouse_upregulated.png
    - results/figures/venn_mouse_downregulated.png
    - results/figures/venn_cross_species_upregulated.png
    - results/figures/venn_cross_species_downregulated.png
    - results/figures/Complete_Analysis_Summary.png

Dependencies:
-------------
    - pandas
    - numpy
    - matplotlib
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import Circle
import os
from pathlib import Path

# =============================================================================
# CONFIGURATION
# =============================================================================

BASE_DIR = Path(__file__).parent.parent
DATA_DIR = BASE_DIR / 'data' / 'raw'
OUTPUT_DIR = BASE_DIR / 'results'
FIGURES_DIR = OUTPUT_DIR / 'figures'

# Statistical thresholds (must match Script 01)
LOG_FC_THRESHOLD = 0.5
PVALUE_THRESHOLD = 0.05

# File mapping (must match Script 01)
FILE_MAPPING = {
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

# Visualization settings
FIGURE_DPI = 150
COLORS = {
    'amacrine': '#FF6B6B',      # Red
    'rgc': '#4ECDC4',           # Teal
    'horizontal': '#45B7D1',    # Blue
    'human': '#FF9F43',         # Orange
    'mouse': '#6C5CE7',         # Purple
}

# =============================================================================
# DATA LOADING FUNCTIONS (reused from Script 01)
# =============================================================================

def read_cellxgene_csv(filepath):
    """Read differential expression CSV file from CELLxGENE."""
    if not os.path.exists(filepath):
        raise FileNotFoundError(f"File not found: {filepath}")
    
    df = pd.read_csv(filepath, comment='#')
    df.columns = ['Gene', 'LogFC', 'EffectSize', 'AdjPValue']
    df['LogFC'] = pd.to_numeric(df['LogFC'], errors='coerce')
    df['AdjPValue'] = pd.to_numeric(df['AdjPValue'], errors='coerce')
    return df


def get_de_genes(df, direction='up', logfc_thresh=LOG_FC_THRESHOLD, pval_thresh=PVALUE_THRESHOLD):
    """
    Get differentially expressed genes in specified direction.
    
    Parameters:
    -----------
    df : pandas.DataFrame
        Differential expression data
    direction : str
        'up' for upregulated, 'down' for downregulated
    logfc_thresh : float
        Log2 fold change threshold
    pval_thresh : float
        Adjusted p-value threshold
        
    Returns:
    --------
    set
        Set of gene symbols
    """
    significant = df['AdjPValue'] < pval_thresh
    
    if direction == 'up':
        return set(df[(df['LogFC'] > logfc_thresh) & significant]['Gene'].tolist())
    else:
        return set(df[(df['LogFC'] < -logfc_thresh) & significant]['Gene'].tolist())


def convert_mouse_to_human(gene_set):
    """Convert mouse gene symbols to human format (uppercase)."""
    return {g.upper() for g in gene_set}


# =============================================================================
# VENN DIAGRAM FUNCTIONS
# =============================================================================

def calculate_venn3_regions(set1, set2, set3):
    """
    Calculate all 7 regions of a 3-way Venn diagram.
    
    Parameters:
    -----------
    set1, set2, set3 : set
        Three sets to compare
        
    Returns:
    --------
    dict
        Dictionary with counts for each region:
        - only_1, only_2, only_3: Unique to each set
        - only_12, only_13, only_23: Shared by exactly two sets
        - all_three: Shared by all three sets
    """
    return {
        'only_1': len(set1 - set2 - set3),
        'only_2': len(set2 - set1 - set3),
        'only_3': len(set3 - set1 - set2),
        'only_12': len((set1 & set2) - set3),
        'only_13': len((set1 & set3) - set2),
        'only_23': len((set2 & set3) - set1),
        'all_three': len(set1 & set2 & set3),
        'total_1': len(set1),
        'total_2': len(set2),
        'total_3': len(set3),
    }


def calculate_venn2_regions(set1, set2):
    """
    Calculate all 3 regions of a 2-way Venn diagram.
    
    Parameters:
    -----------
    set1, set2 : set
        Two sets to compare
        
    Returns:
    --------
    dict
        Dictionary with counts for each region
    """
    return {
        'only_1': len(set1 - set2),
        'only_2': len(set2 - set1),
        'both': len(set1 & set2),
        'total_1': len(set1),
        'total_2': len(set2),
    }


def create_venn3_diagram(sets, labels, title, filename, colors=None):
    """
    Create a publication-quality 3-way Venn diagram.
    
    This function creates a custom Venn diagram using matplotlib circles
    since matplotlib-venn may not be available.
    
    Parameters:
    -----------
    sets : list
        List of three sets [set1, set2, set3]
    labels : list
        List of three labels for the sets
    title : str
        Figure title
    filename : str or Path
        Output file path
    colors : list, optional
        List of three colors for the circles
    """
    if colors is None:
        colors = ['#FF6B6B', '#4ECDC4', '#45B7D1']
    
    fig, ax = plt.subplots(figsize=(12, 10))
    
    # Calculate regions
    s1, s2, s3 = sets
    regions = calculate_venn3_regions(s1, s2, s3)
    
    # Circle positions (carefully chosen for good overlap visualization)
    # Using a triangular arrangement
    r = 2.0  # radius
    centers = [
        (0, 1.2),      # Top (set 1)
        (-1.1, -0.6),  # Bottom left (set 2)
        (1.1, -0.6),   # Bottom right (set 3)
    ]
    
    # Draw circles
    for i, (center, color, label) in enumerate(zip(centers, colors, labels)):
        circle = Circle(center, r, alpha=0.3, facecolor=color, edgecolor=color, linewidth=2)
        ax.add_patch(circle)
    
    # Add region labels (counts)
    # Position adjustments for text placement
    text_positions = {
        'only_1': (0, 2.2),           # Top of circle 1
        'only_2': (-2.0, -1.2),       # Left of circle 2
        'only_3': (2.0, -1.2),        # Right of circle 3
        'only_12': (-0.9, 0.6),       # Overlap 1-2
        'only_13': (0.9, 0.6),        # Overlap 1-3
        'only_23': (0, -1.4),         # Overlap 2-3
        'all_three': (0, 0),          # Center
    }
    
    for region, pos in text_positions.items():
        count = regions[region]
        fontsize = 14 if region == 'all_three' else 11
        fontweight = 'bold' if region == 'all_three' else 'normal'
        ax.text(pos[0], pos[1], str(count), ha='center', va='center',
               fontsize=fontsize, fontweight=fontweight)
    
    # Add set labels with totals
    label_positions = [
        (0, 3.5),      # Above circle 1
        (-2.8, -2.2),  # Below-left of circle 2
        (2.8, -2.2),   # Below-right of circle 3
    ]
    
    for pos, label, total in zip(label_positions, labels, 
                                  [regions['total_1'], regions['total_2'], regions['total_3']]):
        ax.text(pos[0], pos[1], f'{label}\n(n={total})', ha='center', va='center',
               fontsize=12, fontweight='bold')
    
    # Add title
    ax.set_title(title, fontsize=14, fontweight='bold', pad=20)
    
    # Add conserved count annotation
    ax.text(0, -3.5, f'Conserved in all 3 cell types: {regions["all_three"]} genes',
           ha='center', va='center', fontsize=12, fontweight='bold',
           bbox=dict(boxstyle='round', facecolor='yellow', alpha=0.5))
    
    # Set axis properties
    ax.set_xlim(-4, 4)
    ax.set_ylim(-4.5, 4.5)
    ax.set_aspect('equal')
    ax.axis('off')
    
    # Save figure
    plt.savefig(filename, dpi=FIGURE_DPI, bbox_inches='tight', facecolor='white')
    plt.close()
    
    print(f"  Saved: {filename}")
    return regions


def create_venn2_diagram(sets, labels, title, filename, colors=None):
    """
    Create a publication-quality 2-way Venn diagram.
    
    Parameters:
    -----------
    sets : list
        List of two sets [set1, set2]
    labels : list
        List of two labels for the sets
    title : str
        Figure title
    filename : str or Path
        Output file path
    colors : list, optional
        List of two colors for the circles
    """
    if colors is None:
        colors = ['#FF9F43', '#6C5CE7']
    
    fig, ax = plt.subplots(figsize=(10, 8))
    
    # Calculate regions
    s1, s2 = sets
    regions = calculate_venn2_regions(s1, s2)
    
    # Circle positions
    r = 2.0
    centers = [(-0.8, 0), (0.8, 0)]
    
    # Draw circles
    for center, color in zip(centers, colors):
        circle = Circle(center, r, alpha=0.3, facecolor=color, edgecolor=color, linewidth=2)
        ax.add_patch(circle)
    
    # Add counts
    ax.text(-1.8, 0, str(regions['only_1']), ha='center', va='center', fontsize=14)
    ax.text(1.8, 0, str(regions['only_2']), ha='center', va='center', fontsize=14)
    ax.text(0, 0, str(regions['both']), ha='center', va='center', fontsize=16, fontweight='bold')
    
    # Add labels
    ax.text(-0.8, 2.8, f'{labels[0]}\n(n={regions["total_1"]})', 
           ha='center', va='center', fontsize=12, fontweight='bold')
    ax.text(0.8, 2.8, f'{labels[1]}\n(n={regions["total_2"]})', 
           ha='center', va='center', fontsize=12, fontweight='bold')
    
    # Title and annotation
    ax.set_title(title, fontsize=14, fontweight='bold', pad=20)
    ax.text(0, -3, f'Cross-species conserved: {regions["both"]} genes',
           ha='center', va='center', fontsize=12, fontweight='bold',
           bbox=dict(boxstyle='round', facecolor='yellow', alpha=0.5))
    
    ax.set_xlim(-4, 4)
    ax.set_ylim(-4, 4)
    ax.set_aspect('equal')
    ax.axis('off')
    
    plt.savefig(filename, dpi=FIGURE_DPI, bbox_inches='tight', facecolor='white')
    plt.close()
    
    print(f"  Saved: {filename}")
    return regions


def create_summary_figure(all_results):
    """
    Create a combined summary figure with all Venn diagrams.
    
    Parameters:
    -----------
    all_results : dict
        Dictionary containing all analysis results
    """
    fig = plt.figure(figsize=(20, 16))
    
    # Create grid
    gs = fig.add_gridspec(3, 2, hspace=0.3, wspace=0.2)
    
    # Title
    fig.suptitle('Unichromatinization Gene Conservation Analysis\n'
                 'Inner Retinal Cells (Unichromatic) vs Rod Photoreceptors (Dualchromatic)',
                 fontsize=16, fontweight='bold', y=0.98)
    
    # Add summary statistics text box
    summary_text = f"""
    ANALYSIS SUMMARY
    ─────────────────────────────
    Human conserved upregulated: {all_results['human_up_regions']['all_three']}
    Human conserved downregulated: {all_results['human_down_regions']['all_three']}
    
    Mouse conserved upregulated: {all_results['mouse_up_regions']['all_three']}
    Mouse conserved downregulated: {all_results['mouse_down_regions']['all_three']}
    
    Cross-species upregulated: {all_results['cross_up_regions']['both']}
    Cross-species downregulated: {all_results['cross_down_regions']['both']}
    """
    
    # Add text box
    ax_text = fig.add_subplot(gs[2, :])
    ax_text.axis('off')
    ax_text.text(0.5, 0.5, summary_text, transform=ax_text.transAxes,
                fontsize=12, verticalalignment='center', horizontalalignment='center',
                fontfamily='monospace',
                bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.8))
    
    plt.savefig(FIGURES_DIR / 'Complete_Analysis_Summary.png', 
               dpi=FIGURE_DPI, bbox_inches='tight', facecolor='white')
    plt.close()
    
    print(f"  Saved: Complete_Analysis_Summary.png")


# =============================================================================
# MAIN EXECUTION
# =============================================================================

def main():
    """Main execution function."""
    print("=" * 70)
    print("VENN DIAGRAM GENERATION")
    print("=" * 70)
    
    # Setup directories
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    
    # Load data
    print("\n[STEP 1] Loading data...")
    data = {}
    
    for species, comparisons in FILE_MAPPING.items():
        data[species] = {}
        for comparison, filename in comparisons.items():
            filepath = DATA_DIR / filename
            try:
                df = read_cellxgene_csv(filepath)
                data[species][comparison] = {
                    'up': get_de_genes(df, 'up'),
                    'down': get_de_genes(df, 'down')
                }
                print(f"  Loaded {species} {comparison}")
            except FileNotFoundError:
                print(f"  WARNING: {filename} not found")
                data[species][comparison] = None
    
    # Store all results for summary
    all_results = {}
    
    # Create Human Venn diagrams
    print("\n[STEP 2] Creating Human Venn diagrams...")
    
    if all(data['human'].get(ct) for ct in ['amacrine_vs_rod', 'rgc_vs_rod', 'horizontal_vs_rod']):
        # Upregulated
        human_up_sets = [
            data['human']['amacrine_vs_rod']['up'],
            data['human']['rgc_vs_rod']['up'],
            data['human']['horizontal_vs_rod']['up']
        ]
        all_results['human_up_regions'] = create_venn3_diagram(
            human_up_sets,
            ['Amacrine', 'RGC', 'Horizontal'],
            'Human: Genes UPREGULATED in Inner Retinal Cells vs Rod',
            FIGURES_DIR / 'venn_human_upregulated.png',
            colors=[COLORS['amacrine'], COLORS['rgc'], COLORS['horizontal']]
        )
        
        # Downregulated
        human_down_sets = [
            data['human']['amacrine_vs_rod']['down'],
            data['human']['rgc_vs_rod']['down'],
            data['human']['horizontal_vs_rod']['down']
        ]
        all_results['human_down_regions'] = create_venn3_diagram(
            human_down_sets,
            ['Amacrine', 'RGC', 'Horizontal'],
            'Human: Genes DOWNREGULATED in Inner Retinal Cells vs Rod',
            FIGURES_DIR / 'venn_human_downregulated.png',
            colors=[COLORS['amacrine'], COLORS['rgc'], COLORS['horizontal']]
        )
    
    # Create Mouse Venn diagrams
    print("\n[STEP 3] Creating Mouse Venn diagrams...")
    
    if all(data['mouse'].get(ct) for ct in ['amacrine_vs_rod', 'rgc_vs_rod', 'horizontal_vs_rod']):
        # Upregulated
        mouse_up_sets = [
            data['mouse']['amacrine_vs_rod']['up'],
            data['mouse']['rgc_vs_rod']['up'],
            data['mouse']['horizontal_vs_rod']['up']
        ]
        all_results['mouse_up_regions'] = create_venn3_diagram(
            mouse_up_sets,
            ['Amacrine', 'RGC', 'Horizontal'],
            'Mouse: Genes UPREGULATED in Inner Retinal Cells vs Rod',
            FIGURES_DIR / 'venn_mouse_upregulated.png',
            colors=[COLORS['amacrine'], COLORS['rgc'], COLORS['horizontal']]
        )
        
        # Downregulated
        mouse_down_sets = [
            data['mouse']['amacrine_vs_rod']['down'],
            data['mouse']['rgc_vs_rod']['down'],
            data['mouse']['horizontal_vs_rod']['down']
        ]
        all_results['mouse_down_regions'] = create_venn3_diagram(
            mouse_down_sets,
            ['Amacrine', 'RGC', 'Horizontal'],
            'Mouse: Genes DOWNREGULATED in Inner Retinal Cells vs Rod',
            FIGURES_DIR / 'venn_mouse_downregulated.png',
            colors=[COLORS['amacrine'], COLORS['rgc'], COLORS['horizontal']]
        )
    
    # Create Cross-species Venn diagrams
    print("\n[STEP 4] Creating cross-species Venn diagrams...")
    
    # Get conserved genes
    human_conserved_up = human_up_sets[0] & human_up_sets[1] & human_up_sets[2]
    human_conserved_down = human_down_sets[0] & human_down_sets[1] & human_down_sets[2]
    mouse_conserved_up = mouse_up_sets[0] & mouse_up_sets[1] & mouse_up_sets[2]
    mouse_conserved_down = mouse_down_sets[0] & mouse_down_sets[1] & mouse_down_sets[2]
    
    # Cross-species upregulated
    all_results['cross_up_regions'] = create_venn2_diagram(
        [human_conserved_up, convert_mouse_to_human(mouse_conserved_up)],
        ['Human', 'Mouse'],
        'Cross-Species: Conserved UPREGULATED Genes',
        FIGURES_DIR / 'venn_cross_species_upregulated.png',
        colors=[COLORS['human'], COLORS['mouse']]
    )
    
    # Cross-species downregulated
    all_results['cross_down_regions'] = create_venn2_diagram(
        [human_conserved_down, convert_mouse_to_human(mouse_conserved_down)],
        ['Human', 'Mouse'],
        'Cross-Species: Conserved DOWNREGULATED Genes',
        FIGURES_DIR / 'venn_cross_species_downregulated.png',
        colors=[COLORS['human'], COLORS['mouse']]
    )
    
    # Create summary figure
    print("\n[STEP 5] Creating summary figure...")
    create_summary_figure(all_results)
    
    print("\n" + "=" * 70)
    print("VENN DIAGRAM GENERATION COMPLETE")
    print("=" * 70)
    
    return all_results


if __name__ == "__main__":
    results = main()
