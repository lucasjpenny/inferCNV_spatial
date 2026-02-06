# Spatial Transcriptomics Lineage Analysis Tool

## Project Goal
Automate lineage analysis in spatial transcriptomics data by identifying parent-child relationships between cancer cell clusters based on copy number variation (CNV) patterns.

## Approach
- Use inferCNV to cluster cells by CNV state
- Score pairwise cluster relationships based on:
  - Shared CNVs (mat_11): neutral up to threshold
  - Putative gains (mat_01): rewarded
  - Putative losses (mat_10): penalized
- Build phylogenetic tree using Newick format
- Validate spatial coherence of inferred lineages

## Current Status (2026-02-06)
- Scoring function operational with empirically tuned parameters
- Newick tree builder implemented with cycle detection
- Next: permutation testing for statistical threshold calibration

## Files
- `20260204_i6_inferSpatial_func.r`: Core scoring and tree-building functions
- `20260204_v2_i6_inferSpatial.ipynb`: Main analysis pipeline
- `20260129_v2_inferSpatial.ipynb`: Previous iteration
- `20260128_Erikson_paper.ipynb`: Competing method analysis

## Timeline
Two-week sprint ending 2026-02-20
