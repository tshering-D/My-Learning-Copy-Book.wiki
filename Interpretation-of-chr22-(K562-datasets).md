# ABC Enhancer-Gene Prediction: Results Interpretation Guide

## Purpose

This guide explains how to interpret the outputs produced by the ABC (Activity-by-Contact) workflow using the successful K562 chromosome 22 validation run.

---

# ABC Workflow Overview

The ABC model integrates:

```text
DNase-seq / ATAC-seq
        +
H3K27ac ChIP-seq
        +
Hi-C / AvgHiC
        ↓
Enhancer-Gene Predictions
```

Workflow stages:

```text
Input Data
    ↓
Peaks
    ↓
Candidate Regions
    ↓
Neighborhoods
    ↓
Predictions
    ↓
Metrics
```

---

# Result Directory Structure

```text
results/
└── K562_chr22/
    ├── Metrics/
    ├── Neighborhoods/
    ├── Peaks/
    ├── Predictions/
    └── processed_genes_file.bed
```

---

# 1. Peaks Folder

Location:

```text
results/K562_chr22/Peaks/
```

Purpose:

Identify accessible chromatin regions from DNase-seq.

---

## File: macs2_peaks.narrowPeak

Raw MACS2 peak calls.

Represents:

```text
Accessible chromatin regions
```

Validation:

```bash
wc -l macs2_peaks.narrowPeak
```

Interpretation:

Each row is a genomic region with significant DNase enrichment.

---

## File: macs2_peaks.narrowPeak.sorted

Sorted version of MACS2 peaks.

Used internally by ABC.

Validation:

```bash
wc -l macs2_peaks.narrowPeak.sorted
```

Observed:

```text
17732
```

Corresponds to:

```text
NumPeaks = 17732
```

Meaning:

ABC identified:

```text
17,732 chromatin accessibility peaks
```

on chromosome 22.

---

## File: macs2_summits.bed

Contains:

```text
Peak summit locations
```

A summit is:

```text
Highest DNase signal
```

inside a peak.

Example:

```text
chr22
10711132
```

Interpretation:

Most likely transcription factor binding positions.

---

## File: macs2_peaks.xls

MACS2 statistical report.

Despite the extension:

```text
.xls
```

this is a tab-delimited text file.

Contains:

```text
Peak coordinates
Fold enrichment
Signal intensity
Peak statistics
```

Useful for:

```text
QC
Peak strength evaluation
```

---

## File: candidateRegions.bed

```text
macs2_peaks.narrowPeak.sorted.candidateRegions.bed
```

This is the most important Peaks file.

Validation:

```bash
wc -l candidateRegions.bed
```

Observed:

```text
17732
```

Matches:

```text
NumCandidate = 17732
```

Interpretation:

These are the genomic regions that entered the ABC model as candidate enhancers.

---

## File: *.Counts.bed

Example:

```text
macs2_peaks.narrowPeak.sorted.ENCFF860XAE.chr22.sorted.se.bam.Counts.bed
```

Contains:

```text
DNase read counts
```

for candidate regions.

Used internally by ABC.

Not generally used for biological interpretation.

---

# 2. Neighborhoods Folder

Location:

```text
results/K562_chr22/Neighborhoods/
```

Purpose:

Calculate enhancer activity and gene activity.

---

## File: EnhancerList.txt

Most important file in this directory.

Contains:

```text
Enhancer coordinates
DNase signal
H3K27ac signal
Activity scores
```

Interpretation:

Every row is a candidate enhancer.

ABC has quantified:

```text
Accessibility
+
H3K27ac
=
Enhancer Activity
```

---

## File: EnhancerList.bed

BED representation of enhancer coordinates.

Useful for:

```text
IGV
BEDTools
GWAS overlap
```

---

## File: GeneList.txt

Contains:

```text
Gene identifiers
Promoters
Gene activity
```

Validation:

```bash
wc -l GeneList.txt
```

Observed:

```text
518
```

Interpretation:

ABC evaluated:

```text
518 genes
```

on chromosome 22.

---

## File: GeneList.TSS1kb.bed

Promoter windows:

```text
TSS ± 1kb
```

Used for:

```text
Enhancer ↔ Promoter association
```

---

## Bedgraph Files

Examples:

```text
Enhancers.DHS.*
Enhancers.H3K27ac.*

Genes.DHS.*
Genes.H3K27ac.*
```

Contain:

```text
Read count measurements
```

used for activity modelling.

Typically used only for advanced QC.

---

# 3. Predictions Folder

Location:

```text
results/K562_chr22/Predictions/
```

This is the FINAL biological output.

---

## File: EnhancerPredictionsAllPutative.tsv.gz

Contains:

```text
All enhancer-gene pairs
```

before thresholding.

Includes weak predictions.

Useful for advanced analyses.

---

## File: EnhancerPredictions_threshold0.02_self_promoter.tsv

Primary ABC result.

Columns:

```text
chr
start
end
name
TargetGene
TargetGeneTSS
CellType
ABC.Score
```

Observed:

```bash
wc -l
```

Result:

```text
1537
```

Meaning:

```text
1536 enhancer-gene predictions
```

plus header.

---

## Interpreting a Prediction

Example:

```text
chr22
19722060
19722990
genic|chr22:19722060-19722990
GP1BB
19723542
K562_chr22
0.141981
```

Interpretation:

```text
Enhancer:
chr22:19722060-19722990

Target:
GP1BB

ABC score:
0.142
```

This is a strong predicted enhancer-gene interaction.

---

## ABC Score

Interpretation:

```text
0.02  = reporting threshold
0.05  = moderate support
0.10+ = strong support
```

Higher values indicate stronger regulatory evidence.

---

## Strongest Non-Promoter Predictions

Observed:

```text
GP1BB              0.142
PRAME              0.142
LL22NC03-63E9.3    0.142
RAC2               0.137
PLA2G6             0.132
PIM3               0.118
DGCR8              0.112
BCL2L13            0.112
```

These are among the strongest distal enhancer-gene interactions identified.

---

## File: EnhancerPredictionsFull_threshold0.02_self_promoter.bedpe

Very important for visualization.

Contains:

```text
Enhancer coordinates
Gene coordinates
ABC score
```

Can be displayed as:

```text
Enhancer
    ╭──────╮
    │      │
    ╰──────╯
Gene
```

using:

```text
IGV
WashU Browser
UCSC Genome Browser
```

---

# 4. Metrics Folder

Location:

```text
results/K562_chr22/Metrics/
```

Purpose:

Quality control.

---

## File: QCSummary_threshold0.02_self_promoter.tsv

Key metrics:

```text
NumPeaks = 17732

NumCandidate = 17732

NumEnhancers = 1358

MeanEnhPerGene = 2.97

MeanGenePerEnh = 1.13

MedianEGDist = 1775 bp
```

---

## Interpretation

### NumPeaks

```text
17732
```

DNase peaks called by MACS2.

---

### NumCandidate

```text
17732
```

Candidate regulatory elements tested by ABC.

---

### NumEnhancers

```text
1358
```

Distinct enhancers participating in final predictions.

---

### MeanEnhPerGene

```text
2.97
```

Average gene is regulated by ~3 enhancers.

---

### MeanGenePerEnh

```text
1.13
```

Most enhancers regulate one gene.

---

### MedianEGDist

```text
1775 bp
```

Typical enhancer-gene distance.

---

## QCPlots PDF

```text
QCPlots_threshold0.02_self_promoter.pdf
```

Contains:

1. Enhancers per Gene
2. Genes per Enhancer
3. Enhancer-Gene Pair Counts
4. Distance Distribution
5. Candidate Region Widths
6. Hi-C Power-law Fit

All plots were consistent with a successful ABC run.

---

# 5. Processed Genes File

Location:

```text
processed_genes_file.bed
```

Purpose:

Gene annotations used internally by ABC.

Generated from:

```text
RefSeqCurated annotations
```

Typically used only for visualization.

---

# IGV Visualization Guide

Load:

```text
DNase BAM
H3K27ac BAM
candidateRegions.bed
processed_genes_file.bed
EnhancerPredictionsFull_threshold0.02_self_promoter.bedpe
```

Recommended locus:

```text
chr22:22,550,000-22,560,000
```

(PRAME locus)

Look for:

```text
DNase peak
+
H3K27ac peak
+
Candidate enhancer
+
ABC interaction arc
+
Target gene
```

Interpretation:

```text
Open chromatin
+
Active enhancer mark
+
Chromatin contact
=
Predicted enhancer-gene regulation
```

---

# Final Results Summary

Observed:

```text
17,732 DNase peaks

17,732 candidate regions

518 genes analysed

1,358 enhancers

1,536 enhancer-gene predictions
```

Strongest distal interactions:

```text
GP1BB
PRAME
LL22NC03-63E9.3
RAC2
PLA2G6
PIM3
DGCR8
```

The Chr22 validation run completed successfully and produced biologically plausible enhancer-gene predictions, confirming that the ABC pipeline installation, AvgHiC integration, reference resources, and HPC execution environment are functioning correctly.