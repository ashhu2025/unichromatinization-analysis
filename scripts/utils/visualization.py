#!/usr/bin/env python3
"""
Utility Module: Visualization Functions
=======================================

This module provides common visualization functions used across 
the analysis pipeline.

Functions:
----------
    create_venn2 : Create 2-way Venn diagram
    create_venn3 : Create 3-way Venn diagram
    create_bar_chart : Create horizontal bar chart
    create_heatmap : Create expression heatmap
    set_publication_style : Set matplotlib style for publications
"""

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import Circle, FancyBboxPatch
import numpy as np
import pandas as pd

# Default settings
DEFAULT_DPI = 150
DEFAULT_FIGSIZE = (10, 8)

# Color schemes
COLOR_SCHEMES = {
    'default': {
        'up': '#27ae60',
        'down': '#c0392b',
        'neutral': '#7f8c8d',
    },
    'pastel': {
        'up': '#a8e6cf',
        'down': '#ff8b94',
        'neutral': '#dcedc1',
    },
    'venn3': ['#FF6B6B', '#4ECDC4', '#45B7D1'],
    'venn2': ['#FF9F43', '#6C5CE7'],
}


def set_publication_style():
    """
    Set matplotlib parameters for publication-quality figures.
    
    Call this at the start of your script to ensure consistent styling.
    """
    plt.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['Arial', 'DejaVu Sans'],
        'font.size': 10,
        'axes.titlesize': 12,
        'axes.labelsize': 11,
        'xtick.labelsize': 10,
        'ytick.labelsize': 10,
        'legend.fontsize': 9,
        'figure.dpi': DEFAULT_DPI,
        'savefig.dpi': DEFAULT_DPI,
        'savefig.bbox': 'tight',
        'axes.spines.top': False,
        'axes.spines.right': False,
    })


def calculate_venn2_regions(set1, set2):
    """
    Calculate regions for a 2-way Venn diagram.
    
    Returns:
    --------
    dict with keys: 'only_1', 'only_2', 'both', 'total_1', 'total_2'
    """
    return {
        'only_1': len(set1 - set2),
        'only_2': len(set2 - set1),
        'both': len(set1 & set2),
        'total_1': len(set1),
        'total_2': len(set2),
    }


def calculate_venn3_regions(set1, set2, set3):
    """
    Calculate all 7 regions for a 3-way Venn diagram.
    
    Returns:
    --------
    dict with keys for each region and totals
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


def create_venn2(sets, labels, title='', colors=None, figsize=(10, 8)):
    """
    Create a 2-way Venn diagram.
    
    Parameters:
    -----------
    sets : list of 2 sets
        The two sets to compare
    labels : list of 2 strings
        Labels for each set
    title : str
        Figure title
    colors : list of 2 colors, optional
        Circle colors
    figsize : tuple
        Figure size
        
    Returns:
    --------
    tuple
        (figure, axes, regions_dict)
    """
    if colors is None:
        colors = COLOR_SCHEMES['venn2']
    
    fig, ax = plt.subplots(figsize=figsize)
    
    s1, s2 = sets
    regions = calculate_venn2_regions(s1, s2)
    
    # Circle positions
    r = 2.0
    centers = [(-0.8, 0), (0.8, 0)]
    
    # Draw circles
    for center, color in zip(centers, colors):
        circle = Circle(center, r, alpha=0.3, facecolor=color, 
                       edgecolor=color, linewidth=2)
        ax.add_patch(circle)
    
    # Add counts
    ax.text(-1.8, 0, str(regions['only_1']), ha='center', va='center', 
           fontsize=14, fontweight='bold')
    ax.text(1.8, 0, str(regions['only_2']), ha='center', va='center', 
           fontsize=14, fontweight='bold')
    ax.text(0, 0, str(regions['both']), ha='center', va='center', 
           fontsize=16, fontweight='bold')
    
    # Add labels with totals
    ax.text(-0.8, 2.8, f'{labels[0]}\n(n={regions["total_1"]})', 
           ha='center', fontsize=12, fontweight='bold')
    ax.text(0.8, 2.8, f'{labels[1]}\n(n={regions["total_2"]})', 
           ha='center', fontsize=12, fontweight='bold')
    
    ax.set_title(title, fontsize=14, fontweight='bold', pad=20)
    ax.set_xlim(-4, 4)
    ax.set_ylim(-3.5, 3.5)
    ax.set_aspect('equal')
    ax.axis('off')
    
    return fig, ax, regions


def create_venn3(sets, labels, title='', colors=None, figsize=(12, 10)):
    """
    Create a 3-way Venn diagram.
    
    Parameters:
    -----------
    sets : list of 3 sets
        The three sets to compare
    labels : list of 3 strings
        Labels for each set
    title : str
        Figure title
    colors : list of 3 colors, optional
        Circle colors
    figsize : tuple
        Figure size
        
    Returns:
    --------
    tuple
        (figure, axes, regions_dict)
    """
    if colors is None:
        colors = COLOR_SCHEMES['venn3']
    
    fig, ax = plt.subplots(figsize=figsize)
    
    s1, s2, s3 = sets
    regions = calculate_venn3_regions(s1, s2, s3)
    
    # Circle positions (triangular arrangement)
    r = 2.0
    centers = [(0, 1.2), (-1.1, -0.6), (1.1, -0.6)]
    
    # Draw circles
    for center, color in zip(centers, colors):
        circle = Circle(center, r, alpha=0.3, facecolor=color, 
                       edgecolor=color, linewidth=2)
        ax.add_patch(circle)
    
    # Text positions for each region
    text_positions = {
        'only_1': (0, 2.2),
        'only_2': (-2.0, -1.2),
        'only_3': (2.0, -1.2),
        'only_12': (-0.9, 0.6),
        'only_13': (0.9, 0.6),
        'only_23': (0, -1.4),
        'all_three': (0, 0),
    }
    
    for region, pos in text_positions.items():
        count = regions[region]
        fontsize = 14 if region == 'all_three' else 11
        fontweight = 'bold' if region == 'all_three' else 'normal'
        ax.text(pos[0], pos[1], str(count), ha='center', va='center',
               fontsize=fontsize, fontweight=fontweight)
    
    # Labels with totals
    label_positions = [(0, 3.5), (-2.8, -2.2), (2.8, -2.2)]
    for pos, label, total in zip(label_positions, labels, 
                                  [regions['total_1'], regions['total_2'], regions['total_3']]):
        ax.text(pos[0], pos[1], f'{label}\n(n={total})', 
               ha='center', fontsize=12, fontweight='bold')
    
    ax.set_title(title, fontsize=14, fontweight='bold', pad=20)
    ax.set_xlim(-4, 4)
    ax.set_ylim(-4, 4.5)
    ax.set_aspect('equal')
    ax.axis('off')
    
    return fig, ax, regions


def create_bar_chart(genes, values, title='', xlabel='Log2 Fold Change',
                    color_by_value=True, horizontal=True, figsize=(10, 8)):
    """
    Create a bar chart of gene expression changes.
    
    Parameters:
    -----------
    genes : list
        Gene names
    values : list
        Expression values (e.g., Log2FC)
    title : str
        Figure title
    xlabel : str
        X-axis label
    color_by_value : bool
        If True, color bars by value (up=green, down=red)
    horizontal : bool
        If True, create horizontal bars
    figsize : tuple
        Figure size
        
    Returns:
    --------
    tuple
        (figure, axes)
    """
    fig, ax = plt.subplots(figsize=figsize)
    
    if color_by_value:
        colors = [COLOR_SCHEMES['default']['up'] if v > 0 
                 else COLOR_SCHEMES['default']['down'] if v < 0 
                 else COLOR_SCHEMES['default']['neutral'] 
                 for v in values]
    else:
        colors = COLOR_SCHEMES['default']['neutral']
    
    y_pos = np.arange(len(genes))
    
    if horizontal:
        ax.barh(y_pos, values, color=colors, edgecolor='black', alpha=0.8)
        ax.set_yticks(y_pos)
        ax.set_yticklabels(genes)
        ax.set_xlabel(xlabel)
        ax.axvline(x=0, color='black', linestyle='-', linewidth=0.5)
    else:
        ax.bar(y_pos, values, color=colors, edgecolor='black', alpha=0.8)
        ax.set_xticks(y_pos)
        ax.set_xticklabels(genes, rotation=45, ha='right')
        ax.set_ylabel(xlabel)
        ax.axhline(y=0, color='black', linestyle='-', linewidth=0.5)
    
    ax.set_title(title, fontsize=14, fontweight='bold')
    
    return fig, ax


def create_expression_heatmap(data, title='', cmap='RdBu_r', figsize=(12, 10)):
    """
    Create a heatmap of gene expression across conditions.
    
    Parameters:
    -----------
    data : pandas.DataFrame
        DataFrame with genes as rows, conditions as columns
    title : str
        Figure title
    cmap : str
        Colormap name
    figsize : tuple
        Figure size
        
    Returns:
    --------
    tuple
        (figure, axes)
    """
    fig, ax = plt.subplots(figsize=figsize)
    
    # Create heatmap
    im = ax.imshow(data.values, cmap=cmap, aspect='auto')
    
    # Add colorbar
    cbar = plt.colorbar(im, ax=ax, shrink=0.8)
    cbar.set_label('Log2 Fold Change')
    
    # Add labels
    ax.set_xticks(np.arange(len(data.columns)))
    ax.set_yticks(np.arange(len(data.index)))
    ax.set_xticklabels(data.columns, rotation=45, ha='right')
    ax.set_yticklabels(data.index)
    
    ax.set_title(title, fontsize=14, fontweight='bold')
    
    return fig, ax


def save_figure(fig, filepath, dpi=DEFAULT_DPI, **kwargs):
    """
    Save figure to file with consistent settings.
    
    Parameters:
    -----------
    fig : matplotlib.figure.Figure
        Figure to save
    filepath : str or Path
        Output path
    dpi : int
        Resolution
    **kwargs : dict
        Additional arguments passed to savefig
    """
    fig.savefig(filepath, dpi=dpi, bbox_inches='tight', 
               facecolor='white', **kwargs)
    print(f"Saved: {filepath}")


if __name__ == "__main__":
    # Module test
    print("Visualization Module")
    print("-" * 40)
    print("Functions available:")
    print("  - set_publication_style()")
    print("  - create_venn2()")
    print("  - create_venn3()")
    print("  - create_bar_chart()")
    print("  - create_expression_heatmap()")
    print("  - save_figure()")
