#!/usr/bin/env python3
"""
Master Pipeline Script: Unichromatinization Gene Analysis
==========================================================

This script runs the complete analysis pipeline in sequence:
1. Differential expression analysis
2. Venn diagram generation
3. Deep chromatin gene analysis
4. Candidate gene filtering
5. Summary figure generation

Author: [Your Name]
Date: [Date]
Version: 1.0

Usage:
------
    python run_analysis.py [--steps STEPS]
    
    Examples:
        python run_analysis.py                    # Run all steps
        python run_analysis.py --steps 1,2,3     # Run specific steps
        python run_analysis.py --steps 5         # Run only figure generation

Arguments:
----------
    --steps : str, optional
        Comma-separated list of step numbers to run (1-5)
        Default: run all steps

Requirements:
-------------
    - All input data files in data/raw/
    - Python dependencies installed (see requirements.txt)
"""

import argparse
import sys
import os
import subprocess
from pathlib import Path
from datetime import datetime

# =============================================================================
# CONFIGURATION
# =============================================================================

BASE_DIR = Path(__file__).parent
SCRIPTS_DIR = BASE_DIR / 'scripts'

# Pipeline steps
PIPELINE_STEPS = {
    1: {
        'name': 'Differential Expression Analysis',
        'script': '01_differential_expression_analysis.py',
        'description': 'Load CELLxGENE data and identify DE genes'
    },
    2: {
        'name': 'Venn Diagram Generation',
        'script': '02_venn_diagram_generator.py',
        'description': 'Create Venn diagrams showing gene overlaps'
    },
    3: {
        'name': 'Chromatin Gene Analysis',
        'script': '03_chromatin_gene_analysis.py',
        'description': 'Deep analysis of chromatin-related genes'
    },
    4: {
        'name': 'Candidate Gene Filtering',
        'script': '04_candidate_gene_filter.py',
        'description': 'Filter candidates using control comparisons'
    },
    5: {
        'name': 'Summary Figure Generation',
        'script': '05_create_summary_figures.py',
        'description': 'Create publication-ready figures'
    }
}

# =============================================================================
# FUNCTIONS
# =============================================================================

def print_header():
    """Print pipeline header."""
    header = """
╔══════════════════════════════════════════════════════════════════════════════╗
║                                                                              ║
║           UNICHROMATINIZATION GENE ANALYSIS PIPELINE                         ║
║                                                                              ║
║     Identifying molecular candidates for uniform chromatin architecture      ║
║              in vertebrate inner retinal neurons                             ║
║                                                                              ║
╚══════════════════════════════════════════════════════════════════════════════╝
"""
    print(header)
    print(f"  Start time: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    print(f"  Working directory: {BASE_DIR}")
    print()


def check_dependencies():
    """Check if required Python packages are installed."""
    required = ['pandas', 'numpy', 'matplotlib', 'openpyxl']
    missing = []
    
    for package in required:
        try:
            __import__(package)
        except ImportError:
            missing.append(package)
    
    if missing:
        print(f"ERROR: Missing required packages: {', '.join(missing)}")
        print(f"Install with: pip install {' '.join(missing)}")
        return False
    
    print("✓ All required packages installed")
    return True


def check_input_files():
    """Check if required input files exist."""
    data_dir = BASE_DIR / 'data' / 'raw'
    
    if not data_dir.exists():
        print(f"WARNING: Data directory not found: {data_dir}")
        print("  Please create directory and add CELLxGENE CSV files")
        return False
    
    csv_files = list(data_dir.glob('*.csv'))
    if len(csv_files) == 0:
        print(f"WARNING: No CSV files found in {data_dir}")
        return False
    
    print(f"✓ Found {len(csv_files)} CSV files in data directory")
    return True


def run_step(step_num, verbose=True):
    """
    Run a single pipeline step.
    
    Parameters:
    -----------
    step_num : int
        Step number (1-5)
    verbose : bool
        Print step output
        
    Returns:
    --------
    bool
        True if successful, False otherwise
    """
    if step_num not in PIPELINE_STEPS:
        print(f"ERROR: Invalid step number: {step_num}")
        return False
    
    step = PIPELINE_STEPS[step_num]
    script_path = SCRIPTS_DIR / step['script']
    
    print(f"\n{'─' * 70}")
    print(f"STEP {step_num}: {step['name']}")
    print(f"{'─' * 70}")
    print(f"Script: {step['script']}")
    print(f"Description: {step['description']}")
    print()
    
    if not script_path.exists():
        print(f"ERROR: Script not found: {script_path}")
        return False
    
    try:
        # Run script
        result = subprocess.run(
            [sys.executable, str(script_path)],
            cwd=str(BASE_DIR),
            capture_output=not verbose,
            text=True
        )
        
        if result.returncode != 0:
            print(f"ERROR: Step {step_num} failed")
            if not verbose and result.stderr:
                print(result.stderr)
            return False
        
        print(f"\n✓ Step {step_num} completed successfully")
        return True
        
    except Exception as e:
        print(f"ERROR: {str(e)}")
        return False


def run_pipeline(steps=None):
    """
    Run the complete pipeline or specified steps.
    
    Parameters:
    -----------
    steps : list, optional
        List of step numbers to run. If None, run all steps.
        
    Returns:
    --------
    bool
        True if all steps successful
    """
    if steps is None:
        steps = list(PIPELINE_STEPS.keys())
    
    print(f"Running steps: {steps}")
    print()
    
    results = {}
    
    for step_num in steps:
        success = run_step(step_num)
        results[step_num] = success
        
        if not success:
            print(f"\nPipeline stopped at step {step_num}")
            break
    
    # Print summary
    print("\n" + "=" * 70)
    print("PIPELINE SUMMARY")
    print("=" * 70)
    
    for step_num, success in results.items():
        status = "✓ PASSED" if success else "✗ FAILED"
        print(f"  Step {step_num}: {PIPELINE_STEPS[step_num]['name']} - {status}")
    
    all_passed = all(results.values())
    
    if all_passed:
        print("\n✓ Pipeline completed successfully!")
        print(f"\nOutput files are in: {BASE_DIR / 'results'}")
    else:
        print("\n✗ Pipeline completed with errors")
    
    print(f"\nEnd time: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    
    return all_passed


def parse_arguments():
    """Parse command line arguments."""
    parser = argparse.ArgumentParser(
        description='Run the Unichromatinization Gene Analysis Pipeline',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
    python run_analysis.py                    # Run all steps
    python run_analysis.py --steps 1,2,3     # Run steps 1, 2, and 3
    python run_analysis.py --steps 5         # Run only step 5
    python run_analysis.py --list            # List all steps
        """
    )
    
    parser.add_argument(
        '--steps',
        type=str,
        default=None,
        help='Comma-separated list of step numbers to run (e.g., 1,2,3)'
    )
    
    parser.add_argument(
        '--list',
        action='store_true',
        help='List all pipeline steps and exit'
    )
    
    parser.add_argument(
        '--check',
        action='store_true',
        help='Check dependencies and input files without running'
    )
    
    return parser.parse_args()


# =============================================================================
# MAIN EXECUTION
# =============================================================================

def main():
    """Main execution function."""
    args = parse_arguments()
    
    print_header()
    
    # List steps
    if args.list:
        print("Pipeline Steps:")
        print("-" * 60)
        for num, step in PIPELINE_STEPS.items():
            print(f"  {num}. {step['name']}")
            print(f"     {step['description']}")
            print(f"     Script: {step['script']}")
            print()
        return
    
    # Check dependencies
    print("Checking dependencies...")
    deps_ok = check_dependencies()
    
    # Check input files
    print("\nChecking input files...")
    files_ok = check_input_files()
    
    if args.check:
        return
    
    if not deps_ok:
        print("\nPlease install missing dependencies before running.")
        sys.exit(1)
    
    if not files_ok:
        print("\nWARNING: Input files may be missing. Pipeline may fail.")
        response = input("Continue anyway? (y/n): ")
        if response.lower() != 'y':
            sys.exit(0)
    
    # Parse steps
    steps = None
    if args.steps:
        try:
            steps = [int(s.strip()) for s in args.steps.split(',')]
            for s in steps:
                if s not in PIPELINE_STEPS:
                    print(f"ERROR: Invalid step number: {s}")
                    sys.exit(1)
        except ValueError:
            print(f"ERROR: Invalid steps format: {args.steps}")
            sys.exit(1)
    
    # Run pipeline
    success = run_pipeline(steps)
    
    sys.exit(0 if success else 1)


if __name__ == "__main__":
    main()
