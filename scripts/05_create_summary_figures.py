#!/usr/bin/env python3
"""
Script 05: Create Summary Figures for Unichromatinization Analysis
===================================================================

This script generates publication-ready figures summarizing the key findings:
1. Mechanism summary figure with bar charts and proposed model
2. Chromatin gene expression heatmap
3. BAF complex switch visualization

Author: [Your Name]
Date: [Date]
Version: 1.0

Usage:
------
    python 05_create_summary_figures.py

Input:
------
    Results from previous analysis scripts

Output:
-------
    - results/figures/Unichromatinization_Mechanism_Summary.png
    - results/figures/Chromatin_Genes_Heatmap.png
    - results/figures/BAF_Switch_Analysis.png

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
from matplotlib.patches import FancyBboxPatch, Circle
from pathlib import Path

# =============================================================================
# CONFIGURATION
# =============================================================================

BASE_DIR = Path(__file__).parent.parent
OUTPUT_DIR = BASE_DIR / 'results'
FIGURES_DIR = OUTPUT_DIR / 'figures'
TABLES_DIR = OUTPUT_DIR / 'tables'

FIGURE_DPI = 150

# Key findings data (from analysis results)
# Update these values based on your actual results
KEY_DOWNREGULATED = {
    'Photoreceptor TFs': {
        'NRL': -2.96,
        'NR2E3': -2.10,
        'CRX': -1.47,
        'OTX2': -0.65,
    },
    'Chromatin Architecture': {
        'HMGN1': -2.17,
        'HMGN2': -1.52,
        'HMGB2': -0.85,
        'DEK': -0.54,
        'ANP32E': -0.88,
    },
    'Cohesin Complex': {
        'STAG2': -0.53,
        'NIPBL': -0.51,
        'SMC3': -0.46,
        'RAD21': -0.14,
    },
    'Nuclear Lamina': {
        'LMNB1': -0.18,
        'TMPO': -0.17,
        'BANF1': -0.17,
    },
    'H3K9 Writers': {
        'SUV39H1': -0.03,
        'SUV39H2': -0.11,
        'SETDB1': -0.06,
    },
    'Polycomb': {
        'EZH1': -0.17,
        'EZH2': -0.08,
        'SUZ12': -0.19,
    },
}

KEY_UPREGULATED = {
    'Chromatin Remodelers': {
        'NAP1L1': 0.61,
        'SMARCA4': 0.41,
        'CHD3': 0.25,
    },
    'Neuronal BAF': {
        'ACTL6B': 0.09,
    },
}

BAF_SWITCH = {
    'ACTL6A (proliferative)': -0.20,
    'ACTL6B (neuronal)': 0.09,
    'SMARCA4': 0.41,
}

# Color scheme
COLORS = {
    'Photoreceptor TFs': '#e74c3c',
    'Chromatin Architecture': '#9b59b6',
    'Cohesin Complex': '#1abc9c',
    'Nuclear Lamina': '#2ecc71',
    'H3K9 Writers': '#f39c12',
    'Polycomb': '#95a5a6',
    'up': '#27ae60',
    'down': '#c0392b',
}

# =============================================================================
# FIGURE CREATION FUNCTIONS
# =============================================================================

def create_mechanism_summary_figure():
    """
    Create the main mechanism summary figure.
    
    This figure includes:
    - Schematic of dualchromatin to unichromatin transition
    - Bar charts of key downregulated and upregulated genes
    - BAF complex switch visualization
    - Proposed molecular mechanism diagram
    """
    fig = plt.figure(figsize=(20, 24))
    
    # Title
    fig.suptitle(
        'Molecular Candidates for Unichromatinization in Vertebrate Retina\n'
        'Based on Differential Expression: Inner Retinal Cells (Unichromatic) vs Rod Photoreceptors (Dualchromatic)',
        fontsize=16, fontweight='bold', y=0.98
    )
    
    # Create grid layout
    gs = fig.add_gridspec(4, 2, height_ratios=[1, 2, 2, 1.5], hspace=0.3, wspace=0.3)
    
    # =========================================================================
    # Panel A: Chromatin architecture schematic
    # =========================================================================
    ax_schematic = fig.add_subplot(gs[0, :])
    _draw_schematic(ax_schematic)
    
    # =========================================================================
    # Panel B: Downregulated genes bar chart
    # =========================================================================
    ax_down = fig.add_subplot(gs[1, 0])
    _draw_downregulated_bars(ax_down)
    
    # =========================================================================
    # Panel C: Upregulated genes bar chart
    # =========================================================================
    ax_up = fig.add_subplot(gs[1, 1])
    _draw_upregulated_bars(ax_up)
    
    # =========================================================================
    # Panel D: BAF switch
    # =========================================================================
    ax_baf = fig.add_subplot(gs[2, 0])
    _draw_baf_switch(ax_baf)
    
    # =========================================================================
    # Panel E: Mechanism diagram
    # =========================================================================
    ax_mech = fig.add_subplot(gs[2, 1])
    _draw_mechanism_diagram(ax_mech)
    
    # =========================================================================
    # Panel F: Summary text
    # =========================================================================
    ax_summary = fig.add_subplot(gs[3, :])
    _draw_summary_text(ax_summary)
    
    # Save figure
    output_path = FIGURES_DIR / 'Unichromatinization_Mechanism_Summary.png'
    plt.savefig(output_path, dpi=FIGURE_DPI, bbox_inches='tight', facecolor='white')
    plt.close()
    
    print(f"Created: {output_path}")


def _draw_schematic(ax):
    """Draw the chromatin architecture schematic."""
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 3)
    ax.axis('off')
    
    # Dualchromatin nucleus
    ax.add_patch(Circle((2, 1.5), 0.8, color='lightgray', ec='black', lw=2))
    # Add heterochromatin patches
    for x, y in [(1.6, 1.8), (2.3, 1.3), (1.8, 1.2), (2.2, 1.9)]:
        ax.add_patch(Circle((x, y), 0.2, color='darkblue', alpha=0.7))
    ax.text(2, 0.4, 'Dualchromatin\n(Photoreceptors)', ha='center', fontsize=11, fontweight='bold')
    ax.text(2, 2.6, 'Heterochromatin + Euchromatin', ha='center', fontsize=9)
    
    # Arrow
    ax.annotate('', xy=(4.5, 1.5), xytext=(3.5, 1.5),
               arrowprops=dict(arrowstyle='->', lw=3, color='red'))
    ax.text(4, 2.1, 'Unichromatinization', ha='center', fontsize=10, fontweight='bold', color='red')
    
    # Unichromatin nucleus
    ax.add_patch(Circle((6, 1.5), 0.8, color='lightblue', ec='black', lw=2, alpha=0.8))
    ax.text(6, 0.4, 'Unichromatin\n(RGC, Amacrine, Horizontal)', ha='center', fontsize=11, fontweight='bold')
    ax.text(6, 2.6, 'Uniform Chromatin Architecture', ha='center', fontsize=9)
    
    # Key finding box
    ax.add_patch(FancyBboxPatch((7.5, 0.5), 2.3, 2, 
                                boxstyle="round,pad=0.1",
                                facecolor='lightyellow', edgecolor='orange', lw=2))
    ax.text(8.65, 1.5, 'Key Finding:\nBAF Complex\nSubunit Switch\nACTL6A → ACTL6B',
           ha='center', va='center', fontsize=10, fontweight='bold')


def _draw_downregulated_bars(ax):
    """Draw bar chart of downregulated genes."""
    # Prepare data
    all_genes = []
    all_values = []
    all_colors = []
    
    for category, genes in KEY_DOWNREGULATED.items():
        color = COLORS.get(category, 'gray')
        for gene, value in genes.items():
            all_genes.append(gene)
            all_values.append(value)
            all_colors.append(color)
    
    # Sort by value
    sorted_idx = np.argsort(all_values)
    all_genes = [all_genes[i] for i in sorted_idx]
    all_values = [all_values[i] for i in sorted_idx]
    all_colors = [all_colors[i] for i in sorted_idx]
    
    # Plot
    y_pos = np.arange(len(all_genes))
    ax.barh(y_pos, all_values, color=all_colors, edgecolor='black')
    ax.set_yticks(y_pos)
    ax.set_yticklabels(all_genes, fontsize=9)
    ax.set_xlabel('Mean Log2 Fold Change', fontsize=11)
    ax.set_title('A. TOP DOWNREGULATED Genes in Unichromatic Cells', fontsize=12, fontweight='bold')
    ax.axvline(x=0, color='black', linestyle='-', lw=0.5)
    ax.axvline(x=-0.5, color='red', linestyle='--', lw=1, alpha=0.5)
    ax.set_xlim(-3.5, 0.5)
    
    # Legend
    legend_patches = [mpatches.Patch(color=COLORS.get(cat, 'gray'), label=cat) 
                     for cat in KEY_DOWNREGULATED.keys()]
    ax.legend(handles=legend_patches, loc='lower right', fontsize=7, ncol=2)


def _draw_upregulated_bars(ax):
    """Draw bar chart of upregulated genes."""
    genes = []
    values = []
    
    for category, gene_dict in KEY_UPREGULATED.items():
        for gene, value in gene_dict.items():
            genes.append(gene)
            values.append(value)
    
    y_pos = np.arange(len(genes))
    ax.barh(y_pos, values, color='forestgreen', edgecolor='black')
    ax.set_yticks(y_pos)
    ax.set_yticklabels(genes, fontsize=11)
    ax.set_xlabel('Mean Log2 Fold Change', fontsize=11)
    ax.set_title('B. UPREGULATED Chromatin Genes in Unichromatic Cells', fontsize=12, fontweight='bold')
    ax.axvline(x=0, color='black', linestyle='-', lw=0.5)
    ax.set_xlim(-0.2, 0.8)


def _draw_baf_switch(ax):
    """Draw BAF complex subunit switch visualization."""
    genes = list(BAF_SWITCH.keys())
    values = list(BAF_SWITCH.values())
    colors = [COLORS['down'] if v < 0 else COLORS['up'] for v in values]
    
    ax.bar(genes, values, color=colors, edgecolor='black', width=0.5)
    ax.axhline(y=0, color='black', linestyle='-', lw=1)
    ax.set_ylabel('Mean Log2 Fold Change', fontsize=11)
    ax.set_title('C. BAF Complex Subunit Switch\n(Key Mechanism for Unichromatinization)', 
                fontsize=12, fontweight='bold')
    ax.set_ylim(-0.4, 0.6)
    
    # Annotation
    ax.annotate('Neuronal differentiation switch:\nProliferative → Neuronal BAF',
               xy=(0.5, 0.02), xycoords='axes fraction',
               fontsize=10, ha='center', style='italic',
               bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.8))


def _draw_mechanism_diagram(ax):
    """Draw proposed mechanism diagram."""
    ax.axis('off')
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 10)
    
    ax.text(5, 9.5, 'D. Proposed Molecular Mechanism', fontsize=12, fontweight='bold', ha='center')
    
    # Down box
    ax.add_patch(FancyBboxPatch((0.5, 6.5), 4, 2, 
                                boxstyle="round,pad=0.1",
                                facecolor='#ffcccc', edgecolor='black', lw=2))
    ax.text(2.5, 7.5, 'DOWNREGULATED\n(Heterochromatin Loss)', 
           ha='center', va='center', fontsize=10, fontweight='bold')
    
    # Up box
    ax.add_patch(FancyBboxPatch((5.5, 6.5), 4, 2, 
                                boxstyle="round,pad=0.1",
                                facecolor='#ccffcc', edgecolor='black', lw=2))
    ax.text(7.5, 7.5, 'UPREGULATED\n(Chromatin Remodeling)', 
           ha='center', va='center', fontsize=10, fontweight='bold')
    
    # Gene lists
    down_text = '''• HMGN1/2 (architecture)
• Cohesin (STAG2, NIPBL)
• Lamina (LMNB1, TMPO)
• HDACs (HDAC1-5)
• H3K9me3 writers
• Polycomb (EZH1/2)'''
    
    up_text = '''• SMARCA4 (BAF)
• NAP1L1 (assembly)
• CHD3 (NuRD)
• ACTL6B (neuronal)'''
    
    ax.text(2.5, 4.5, down_text, ha='center', va='top', fontsize=9,
           bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))
    ax.text(7.5, 4.5, up_text, ha='center', va='top', fontsize=9,
           bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))
    
    # Arrow to result
    ax.annotate('', xy=(5, 1.8), xytext=(5, 3),
               arrowprops=dict(arrowstyle='->', lw=2, color='purple'))
    
    # Result box
    ax.add_patch(FancyBboxPatch((2, 0.5), 6, 1.3, 
                                boxstyle="round,pad=0.1",
                                facecolor='lightblue', edgecolor='blue', lw=2))
    ax.text(5, 1.1, 'UNICHROMATIN\nUniform chromatin architecture',
           ha='center', va='center', fontsize=10, fontweight='bold')


def _draw_summary_text(ax):
    """Draw summary text box."""
    ax.axis('off')
    
    summary_text = """
KEY FINDINGS: UNICHROMATINIZATION MOLECULAR MECHANISM

1. CHROMATIN ARCHITECTURE PROTEINS (HMGN1/2, HMGB2, DEK, ANP32E) are strongly downregulated.
   → These proteins normally stabilize higher-order chromatin structure.

2. COHESIN COMPLEX (SMC3, STAG2, NIPBL, RAD21) is systematically downregulated.
   → Reduced cohesin may decrease chromatin loop formation and TAD organization.

3. NUCLEAR LAMINA COMPONENTS (LMNB1, TMPO, BANF1) show decreased expression.
   → The nuclear lamina anchors heterochromatin; reduced lamina may release peripheral heterochromatin.

4. BAF COMPLEX SUBUNIT SWITCH: ACTL6A (proliferative) ↓ and ACTL6B (neuronal) ↑ with SMARCA4 ↑
   → This switch promotes accessible chromatin states, potentially driving unichromatinization.

5. HETEROCHROMATIN MACHINERY (SUV39H1/2, SETDB1, HDACs, Polycomb) shows modest but consistent downregulation.
   → Combined effect may reduce de novo heterochromatin formation.

PROPOSED MODEL: Unichromatinization results from coordinated loss of heterochromatin-organizing systems
representing an evolutionary OPTICAL ADAPTATION in the inverted vertebrate retina.
"""
    
    ax.text(0.5, 0.5, summary_text, transform=ax.transAxes,
           fontsize=9, verticalalignment='center', horizontalalignment='center',
           fontfamily='monospace',
           bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.5))


def create_baf_switch_figure():
    """Create detailed BAF complex switch figure."""
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))
    
    # Left: Expression changes
    ax1 = axes[0]
    genes = ['ACTL6A', 'ACTL6B', 'SMARCA4', 'SMARCA2', 'SMARCC1', 'SMARCC2']
    values = [-0.20, 0.09, 0.41, -0.11, -0.07, -0.06]
    colors = [COLORS['down'] if v < 0 else COLORS['up'] for v in values]
    
    ax1.barh(genes, values, color=colors, edgecolor='black')
    ax1.axvline(x=0, color='black', linestyle='-', lw=1)
    ax1.set_xlabel('Mean Log2 Fold Change', fontsize=12)
    ax1.set_title('A. BAF Complex Subunit Expression', fontsize=14, fontweight='bold')
    
    # Right: Schematic
    ax2 = axes[1]
    ax2.axis('off')
    ax2.set_xlim(0, 10)
    ax2.set_ylim(0, 10)
    
    # Proliferative BAF
    ax2.add_patch(FancyBboxPatch((0.5, 5.5), 4, 3.5, 
                                 boxstyle="round,pad=0.1",
                                 facecolor='#ffcccc', edgecolor='red', lw=2))
    ax2.text(2.5, 8.5, 'Proliferative BAF', fontsize=11, fontweight='bold', ha='center')
    ax2.text(2.5, 7.2, 'ACTL6A (BAF53a)\nSMARCA2/4\nSMARCC1/2', ha='center', fontsize=10)
    ax2.text(2.5, 5.9, '↓ in unichromatic cells', ha='center', fontsize=9, color='red')
    
    # Arrow
    ax2.annotate('', xy=(6.5, 7.25), xytext=(5.5, 7.25),
                arrowprops=dict(arrowstyle='->', lw=3, color='purple'))
    ax2.text(6, 8, 'Neuronal\nDifferentiation', ha='center', fontsize=9, fontweight='bold')
    
    # Neuronal BAF
    ax2.add_patch(FancyBboxPatch((5.5, 5.5), 4, 3.5, 
                                 boxstyle="round,pad=0.1",
                                 facecolor='#ccffcc', edgecolor='green', lw=2))
    ax2.text(7.5, 8.5, 'Neuronal BAF', fontsize=11, fontweight='bold', ha='center')
    ax2.text(7.5, 7.2, 'ACTL6B (BAF53b)\nSMARCA4\n(active remodeling)', ha='center', fontsize=10)
    ax2.text(7.5, 5.9, '↑ in unichromatic cells', ha='center', fontsize=9, color='green')
    
    # Function box
    ax2.add_patch(FancyBboxPatch((2, 1), 6, 3, 
                                 boxstyle="round,pad=0.1",
                                 facecolor='lightyellow', edgecolor='orange', lw=2))
    ax2.text(5, 3.5, 'Neuronal BAF Function:', fontsize=11, fontweight='bold', ha='center')
    ax2.text(5, 2.2, '• Promotes accessible chromatin\n'
                     '• Inhibits Polycomb repression\n'
                     '• May prevent heterochromatin formation',
            ha='center', fontsize=10)
    
    ax2.set_title('B. BAF Complex Switch Model', fontsize=14, fontweight='bold')
    
    plt.tight_layout()
    
    output_path = FIGURES_DIR / 'BAF_Switch_Analysis.png'
    plt.savefig(output_path, dpi=FIGURE_DPI, bbox_inches='tight', facecolor='white')
    plt.close()
    
    print(f"Created: {output_path}")


# =============================================================================
# MAIN EXECUTION
# =============================================================================

def main():
    """Main execution function."""
    print("=" * 70)
    print("CREATING SUMMARY FIGURES")
    print("=" * 70)
    
    # Setup
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    
    # Create figures
    print("\n[1] Creating mechanism summary figure...")
    create_mechanism_summary_figure()
    
    print("\n[2] Creating BAF switch figure...")
    create_baf_switch_figure()
    
    print("\n" + "=" * 70)
    print("FIGURE GENERATION COMPLETE")
    print("=" * 70)


if __name__ == "__main__":
    main()
