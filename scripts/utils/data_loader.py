#!/usr/bin/env python3
"""
Utility Module: Data Loading Functions
======================================

This module provides common data loading functions used across 
the analysis pipeline.

Functions:
----------
    read_cellxgene_csv : Read CELLxGENE differential expression CSV
    get_de_genes : Extract differentially expressed genes
    convert_mouse_to_human : Convert mouse gene symbols to human format
    load_gene_list : Load a list of genes from a text file
"""

import pandas as pd
import numpy as np
import os
from pathlib import Path

# Default thresholds
DEFAULT_LOGFC_THRESHOLD = 0.5
DEFAULT_PVALUE_THRESHOLD = 0.05


def read_cellxgene_csv(filepath, standardize_columns=True):
    """
    Read differential expression CSV file from CELLxGENE.
    
    CELLxGENE exports CSV files with:
    - Comment lines starting with '#' containing metadata
    - Data columns: Gene, Log Fold Change, Effect Size, Adjusted P-Value
    
    Parameters:
    -----------
    filepath : str or Path
        Path to the CSV file
    standardize_columns : bool, default=True
        If True, rename columns to standard names
        
    Returns:
    --------
    pandas.DataFrame
        DataFrame containing differential expression data
        
    Raises:
    -------
    FileNotFoundError
        If the file does not exist
        
    Example:
    --------
    >>> df = read_cellxgene_csv('path/to/data.csv')
    >>> print(df.columns)
    Index(['Gene', 'LogFC', 'EffectSize', 'AdjPValue'], dtype='object')
    """
    filepath = Path(filepath)
    
    if not filepath.exists():
        raise FileNotFoundError(f"File not found: {filepath}")
    
    # Read CSV, skipping comment lines
    df = pd.read_csv(filepath, comment='#')
    
    if standardize_columns:
        # Standardize column names
        if len(df.columns) >= 4:
            df.columns = ['Gene', 'LogFC', 'EffectSize', 'AdjPValue']
        
        # Convert to numeric
        for col in ['LogFC', 'EffectSize', 'AdjPValue']:
            if col in df.columns:
                df[col] = pd.to_numeric(df[col], errors='coerce')
    
    # Remove rows with missing gene names
    if 'Gene' in df.columns:
        df = df.dropna(subset=['Gene'])
    
    return df


def get_de_genes(df, direction='up', logfc_thresh=DEFAULT_LOGFC_THRESHOLD, 
                 pval_thresh=DEFAULT_PVALUE_THRESHOLD):
    """
    Extract differentially expressed genes from a DataFrame.
    
    Parameters:
    -----------
    df : pandas.DataFrame
        Differential expression data with 'LogFC' and 'AdjPValue' columns
    direction : str, {'up', 'down', 'both'}
        - 'up': Return only upregulated genes (LogFC > threshold)
        - 'down': Return only downregulated genes (LogFC < -threshold)
        - 'both': Return all significant genes
    logfc_thresh : float, default=0.5
        Log2 fold change threshold (absolute value)
    pval_thresh : float, default=0.05
        Adjusted p-value threshold
        
    Returns:
    --------
    set
        Set of gene symbols meeting the criteria
        
    Example:
    --------
    >>> df = read_cellxgene_csv('data.csv')
    >>> up_genes = get_de_genes(df, direction='up')
    >>> print(f"Found {len(up_genes)} upregulated genes")
    """
    if df is None:
        return set()
    
    # Check required columns
    required_cols = ['Gene', 'LogFC', 'AdjPValue']
    for col in required_cols:
        if col not in df.columns:
            raise ValueError(f"Missing required column: {col}")
    
    # Create significance mask
    significant = df['AdjPValue'] < pval_thresh
    
    if direction == 'up':
        mask = (df['LogFC'] > logfc_thresh) & significant
    elif direction == 'down':
        mask = (df['LogFC'] < -logfc_thresh) & significant
    elif direction == 'both':
        mask = (abs(df['LogFC']) > logfc_thresh) & significant
    else:
        raise ValueError(f"Invalid direction: {direction}. Use 'up', 'down', or 'both'")
    
    return set(df[mask]['Gene'].tolist())


def convert_mouse_to_human(gene_set):
    """
    Convert mouse gene symbols to human ortholog format.
    
    This is a simple conversion assuming:
    - Mouse genes are in Title Case (e.g., 'Pax6')
    - Human genes are in UPPER CASE (e.g., 'PAX6')
    
    For more accurate ortholog mapping, use a dedicated tool like mygene or biomart.
    
    Parameters:
    -----------
    gene_set : set or list
        Set of mouse gene symbols
        
    Returns:
    --------
    set
        Set of human-formatted gene symbols
        
    Example:
    --------
    >>> mouse_genes = {'Pax6', 'Nrl', 'Crx'}
    >>> human_genes = convert_mouse_to_human(mouse_genes)
    >>> print(human_genes)
    {'PAX6', 'NRL', 'CRX'}
    """
    return {gene.upper() for gene in gene_set}


def convert_human_to_mouse(gene_set):
    """
    Convert human gene symbols to mouse format.
    
    This is a simple conversion assuming:
    - Human genes are in UPPER CASE (e.g., 'PAX6')
    - Mouse genes are in Title Case (e.g., 'Pax6')
    
    Parameters:
    -----------
    gene_set : set or list
        Set of human gene symbols
        
    Returns:
    --------
    set
        Set of mouse-formatted gene symbols
    """
    return {gene.capitalize() for gene in gene_set}


def load_gene_list(filepath):
    """
    Load a list of genes from a text file.
    
    Expects one gene per line. Lines starting with '#' are treated as comments.
    Empty lines are ignored.
    
    Parameters:
    -----------
    filepath : str or Path
        Path to the text file
        
    Returns:
    --------
    set
        Set of gene symbols
        
    Example:
    --------
    >>> genes = load_gene_list('gene_list.txt')
    >>> print(f"Loaded {len(genes)} genes")
    """
    filepath = Path(filepath)
    
    if not filepath.exists():
        raise FileNotFoundError(f"File not found: {filepath}")
    
    genes = set()
    
    with open(filepath, 'r') as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith('#'):
                genes.add(line)
    
    return genes


def save_gene_list(genes, filepath, header=None):
    """
    Save a list of genes to a text file.
    
    Parameters:
    -----------
    genes : set or list
        Gene symbols to save
    filepath : str or Path
        Output file path
    header : str, optional
        Comment header to add at top of file
    """
    filepath = Path(filepath)
    filepath.parent.mkdir(parents=True, exist_ok=True)
    
    with open(filepath, 'w') as f:
        if header:
            f.write(f"# {header}\n")
        f.write('\n'.join(sorted(genes)))
    
    print(f"Saved {len(genes)} genes to {filepath}")


def categorize_genes(df, logfc_thresh=DEFAULT_LOGFC_THRESHOLD, 
                     pval_thresh=DEFAULT_PVALUE_THRESHOLD):
    """
    Categorize all genes as upregulated, downregulated, or unchanged.
    
    Parameters:
    -----------
    df : pandas.DataFrame
        Differential expression data
    logfc_thresh : float
        Log2 fold change threshold
    pval_thresh : float
        Adjusted p-value threshold
        
    Returns:
    --------
    dict
        Dictionary with keys 'upregulated', 'downregulated', 'no_change'
        each containing a set of gene symbols
    """
    return {
        'upregulated': get_de_genes(df, 'up', logfc_thresh, pval_thresh),
        'downregulated': get_de_genes(df, 'down', logfc_thresh, pval_thresh),
        'no_change': set(df['Gene'].tolist()) - get_de_genes(df, 'both', logfc_thresh, pval_thresh)
    }


def get_gene_expression(df, genes):
    """
    Get expression data for specific genes.
    
    Parameters:
    -----------
    df : pandas.DataFrame
        Differential expression data
    genes : set or list
        Gene symbols to retrieve
        
    Returns:
    --------
    pandas.DataFrame
        Filtered DataFrame containing only specified genes
    """
    genes_upper = {g.upper() for g in genes}
    mask = df['Gene'].str.upper().isin(genes_upper)
    return df[mask].copy()


if __name__ == "__main__":
    # Module test
    print("Data Loader Module")
    print("-" * 40)
    print("Functions available:")
    print("  - read_cellxgene_csv()")
    print("  - get_de_genes()")
    print("  - convert_mouse_to_human()")
    print("  - convert_human_to_mouse()")
    print("  - load_gene_list()")
    print("  - save_gene_list()")
    print("  - categorize_genes()")
    print("  - get_gene_expression()")
