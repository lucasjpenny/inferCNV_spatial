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

## Feb 6, 2026
Removed old make newick and make directional pairs, replaced with scoring system instead

Testing the sampling of random regions of CNVs to find threshold to remove effect of random chance in the shared CNV profile similarity. 

**What I'm doing**
- Keep cluster identities fixed (don't shuffle profiles between clusters)
- For each permutation: randomly sample a subset of genomic regions (genes/gene_regions)
- Recompute all pairwise scores using only those sampled regions
- Repeat with different random subsets
- Tests: "If CNV overlap at random genomic regions drove the score, what threshold separates signal from noise?"

**New approach:**
- Sample X% of gene_regions (e.g., 80% or same number as you have)
- Calculate scores for all cluster pairs using only those regions
- Store scores
- Repeat 1000 times with different random region subsets
- Threshold = 95th/99th percentile of these null scores

**Key difference from current:**
- Current: shuffles cluster labels, uses all regions
- New: keeps cluster labels, shuffles which regions contribute to scores

Number of 65 was used. I found that if I made a loss penalty around 1.5 and a GAIN PENALTY as well but around 0.5 it made the most sense biologically. I will need to revise though and see 
