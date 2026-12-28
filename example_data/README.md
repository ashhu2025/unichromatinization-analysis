# Example Data

Small synthetic demo dataset (21 genes × 3 comparisons) to test the pipeline.

## Files
- `demo_human_amacrine_vs_rod.csv`
- `demo_human_rgc_vs_rod.csv`
- `demo_human_horizontal_vs_rod.csv`

## Quick Test

```bash
# From repository root
python scripts/01_differential_expression_analysis.py --input example_data/
```

## Notes
- These are **synthetic data** for testing only
- Real analysis requires full CELLxGENE differential expression files
- See main README for data acquisition instructions
