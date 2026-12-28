"""
Utility modules for Unichromatinization Analysis Pipeline
=========================================================

This package provides common functions for data loading and visualization
used across the analysis scripts.

Modules:
--------
    data_loader : Functions for reading and processing expression data
    visualization : Functions for creating figures and plots
"""

from .data_loader import (
    read_cellxgene_csv,
    get_de_genes,
    convert_mouse_to_human,
    convert_human_to_mouse,
    load_gene_list,
    save_gene_list,
    categorize_genes,
    get_gene_expression,
)

from .visualization import (
    set_publication_style,
    create_venn2,
    create_venn3,
    create_bar_chart,
    create_expression_heatmap,
    save_figure,
)

__all__ = [
    # Data loading
    'read_cellxgene_csv',
    'get_de_genes',
    'convert_mouse_to_human',
    'convert_human_to_mouse',
    'load_gene_list',
    'save_gene_list',
    'categorize_genes',
    'get_gene_expression',
    # Visualization
    'set_publication_style',
    'create_venn2',
    'create_venn3',
    'create_bar_chart',
    'create_expression_heatmap',
    'save_figure',
]

__version__ = '1.0.0'
