# Running the ABC (Activity-by-Contact) Workflow on HPC Using the Chromosome 22 Test Dataset

| Field | Value |
|---|---|
| Version | 1.0 |
| Pipeline | ABC-Enhancer-Gene-Prediction v1.1.2 |
| Workflow manager | Snakemake 7.12.1 |
| Scheduler | PBS/Torque |
| Genome build | hg38 |
| Test dataset | K562 chromosome 22 |
| Validation status | Successfully executed and verified on HPC |

## 1. Objective

This describes how to:

- Clone and validate the ABC repository.
- Verify all test datasets and reference files.
- Prepare average Hi-C data.
- Configure ABC for the chromosome 22 test dataset.
- Perform a Snakemake dry run.
- Execute the workflow through PBS.
- Validate all generated outputs.

The purpose is to confirm that the ABC pipeline is functioning correctly before running user datasets.

## 2. Load Required Modules

```bash
module load conda-envs/snakemake-7.12.1
module load conda-envs/ABC-Enhancer-Gene-Prediction-1.1.2
```

Verify that the expected executables are available:

```bash
which snakemake
which samtools
which macs2
which bedtools
```

## 3. Clone Repository

```bash
git clone https://github.com/broadinstitute/ABC-Enhancer-Gene-Prediction.git
cd ABC-Enhancer-Gene-Prediction
```

Verify the repository structure:

```bash
ls
```

Expected contents:

```text
CHANGELOG.md
config
data
docs
example_chr
LICENSE
README.md
reference
tests
workflow
```

## 4. Verify Example Chromosome 22 Files

Check the test dataset:

```bash
ls -lh example_chr/chr22/
```

Expected files:

```text
chr22.sorted.tagAlign.gz
chr22.sorted.tagAlign.gz.tbi
ENCFF860XAE.chr22.sorted.se.bam
ENCFF860XAE.chr22.sorted.se.bam.bai
ENCFF790GFL.chr22.sorted.se.bam
ENCFF790GFL.chr22.sorted.se.bam.bai
RefSeqCurated.170308.bed.CollapsedGeneBounds.chr22.hg38.bed
RefSeqCurated.170308.bed.CollapsedGeneBounds.chr22.hg38.TSS500bp.bed
```

## 5. Validate BAM Files

### DHS BAM

Run an integrity check:

```bash
samtools quickcheck example_chr/chr22/ENCFF860XAE.chr22.sorted.se.bam
```

No output indicates **PASS**.

Check the header:

```bash
samtools view -H example_chr/chr22/ENCFF860XAE.chr22.sorted.se.bam | head
```

### H3K27ac BAM

Run an integrity check:

```bash
samtools quickcheck example_chr/chr22/ENCFF790GFL.chr22.sorted.se.bam
```

No output indicates **PASS**.

Check the header:

```bash
samtools view -H example_chr/chr22/ENCFF790GFL.chr22.sorted.se.bam | head
```

## 6. Prepare Average Hi-C Reference

The downloaded input file is:

```text
data/ENCFF134PUN.bed.gz
```

Verify its presence and size:

```bash
ls -lh data
```

Expected size: approximately 55 GB.

### Create the AvgHiC directory

Run:

```bash
python workflow/scripts/extract_avg_hic.py \
  --avg_hic_bed_file data/ENCFF134PUN.bed.gz \
  --output_dir data/
```

Expected output includes:

```text
Writing lines for chr1
...
Writing lines for chr22
...
Gzipping chr22.bed
```

### Validate AvgHiC output

```bash
ls data/AvgHiC
```

Expected directories:

```text
chr1
chr2
...
chr22
chrX
```

Verify the chromosome 22 file:

```bash
ls -lh data/AvgHiC/chr22
```

Example output:

```text
chr22.bed.gz 221M
```

Verify total size:

```bash
du -sh data/AvgHiC
```

Observed total size:

```text
53G
```

**PASS** 

## 7. Verify Main Configuration

Open the main configuration:

```bash
cat config/config.yaml
```

Verify the biosample table setting:

```yaml
biosamplesTable: "config/config_biosamples_chr22.tsv"
```

Verify the key references:

```yaml
ref:
  chrom_sizes: reference/hg38/GRCh38_EBV.no_alt.chrom.sizes.tsv
  regions_blocklist: reference/hg38/GRCh38_unified_blacklist.bed
  genes: reference/hg38/CollapsedGeneBounds.hg38.bed
  genome_tss: reference/hg38/CollapsedGeneBounds.hg38.TSS500bp.bed
```

## 8. Configure Biosample Table

Open the chromosome 22 biosample table:

```bash
nano config/config_biosamples_chr22.tsv
```

Ensure that it specifies:

| Field | Required value |
|---|---|
| biosample | `K562_chr22` |
| DHS | `example_chr/chr22/ENCFF860XAE.chr22.sorted.se.bam` |
| H3K27ac | `example_chr/chr22/ENCFF790GFL.chr22.sorted.se.bam` |
| default_accessibility_feature | `DHS` |
| HiC_file | `data/AvgHiC` |
| HiC_type | `avg` |
| HiC_resolution | `5000` |
| alt_TSS | `example_chr/chr22/RefSeqCurated.170308.bed.CollapsedGeneBounds.chr22.hg38.TSS500bp.bed` |
| alt_genes | `example_chr/chr22/RefSeqCurated.170308.bed.CollapsedGeneBounds.chr22.hg38.bed` |

Validate the header and first data row:

```bash
head -2 config/config_biosamples_chr22.tsv | tr '\t' '\n' | nl
```

Critical fields:

```text
HiC_file       data/AvgHiC
HiC_type       avg
HiC_resolution 5000
```

**PASS** 

## 9. Perform Dry Run

```bash
snakemake -n -p
```

Expected output begins with:

```text
Building DAG of jobs...
```

Expected jobs include:

```text
call_macs_peaks
generate_chrom_sizes_bed_file
sort_narrowpeaks
make_candidate_regions
create_neighborhoods
create_predictions
filter_predictions
generate_qc_plot_and_summary
```

Expected completion message:

```text
This was a dry-run (flag -n)
```

**PASS** if no errors occur, including:

```text
MissingInputException
FileNotFoundError
WorkflowError
```

## 10. PBS Submission Script

Create the PBS script:

```bash
nano submit_abc_chr22.pbs
```

Use the following contents:

```bash
#!/bin/bash
#PBS -N ABC_chr22
#PBS -l select=1:ncpus=4:mem=32gb
#PBS -l walltime=04:00:00
#PBS -j oe
#PBS -o /working/lab_xxx/path/ABC-Enhancer-Gene-Prediction/abc_chr22.log

set -euo pipefail

PROJECT_DIR="/mnt/lustre/working/lab_xxx/path/ABC-Enhancer-Gene-Prediction"
cd "$PROJECT_DIR"

module purge
module load conda-envs/snakemake-7.12.1
module load conda-envs/ABC-Enhancer-Gene-Prediction-1.1.2

snakemake -j 4
```

Make the script executable:

```bash
chmod +x submit_abc_chr22.pbs
```

## 11. Submit Job

```bash
qsub submit_abc_chr22.pbs
```

Monitor the job:

```bash
qstat -u $USER
```

Observed job settings:

```text
ABC_chr22
Queue: short
ncpus=4
mem=32gb
```

**PASS** 

## 12. Verify Successful Completion

Confirm that the job has left the queue:

```bash
qstat -u $user
```

Expected result:

```text
(no active jobs)
```

Verify results were created:

```bash
ls results
```

Expected output:

```text
K562_chr22
tmp
```

**PASS** 

## 13. Validate Peak Generation

```bash
cd results/K562_chr22/Peaks
ls -lh
```

Observed files:

```text
macs2_peaks.narrowPeak
macs2_peaks.narrowPeak.sorted
macs2_peaks.narrowPeak.sorted.candidateRegions.bed
macs2_peaks.xls
macs2_summits.bed
```

Validate candidate regions:

```bash
head macs2_peaks.narrowPeak.sorted.candidateRegions.bed
```

Observed example:

```text
chr22 10677253 10677753
chr22 10710881 10711585
...
```

**PASS** 

## 14. Validate Neighborhood Generation

```bash
cd ../Neighborhoods
ls -lh
```

Observed files:

```text
EnhancerList.txt
GeneList.txt
EnhancerList.bed
GeneList.bed
```

Observed file sizes:

```text
EnhancerList.txt ~5.4M
GeneList.txt     ~234K
```

**PASS** 

## 15. Validate ABC Predictions

```bash
cd ../Predictions
ls -lh
```

Observed files:

```text
EnhancerPredictionsAllPutative.tsv.gz
EnhancerPredictionsAllPutativeNonExpressedGenes.tsv.gz
EnhancerPredictions_threshold0.02_self_promoter.tsv
EnhancerPredictionsFull_threshold0.02_self_promoter.tsv
```

**PASS** 

### Inspect thresholded predictions

```bash
head EnhancerPredictions_threshold0.02_self_promoter.tsv
```

Observed example:

```text
chr22 16586161 16586661 CCT8L2 0.054317
chr22 16586924 16587424 CCT8L2 0.045397
...
```

**PASS** 

### Inspect all predictions

```bash
zcat EnhancerPredictionsAllPutative.tsv.gz | head
```

Expected columns include:

```text
ABC.Score
hic_contact
activity_base
powerlaw_contact
```

**PASS** 

## 16. Validate QC Metrics

```bash
cd ../Metrics
ls -lh
```

Observed files:

```text
QCSummary_threshold0.02_self_promoter.tsv
QCPlots_threshold0.02_self_promoter.pdf
EnhancerPerGene.tsv
GenesPerEnhancer.tsv
```

**PASS** 

Check the QC summary:

```bash
cat QCSummary_threshold0.02_self_promoter.tsv
```

Observed metrics:

| Metric | Value |
|---|---:|
| NumPeaks | 17,732 |
| NumCandidate | 17,732 |
| NumEnhancers | 1,358 |
| MeanEnhPerGene | 2.97 |
| MeanGenePerEnh | 1.13 |
| MedianEGDist | 1,775 |
| MeanEGDist | 49,102 |

Interpretation:

- ABC identified 17,732 candidate elements.
- 1,358 enhancers participated in predictions.
- Each gene was linked to approximately 3 enhancers on average.
- Each enhancer was linked to approximately 1 gene on average.
- The QC values are biologically reasonable.

**PASS** 

## 17. Final Output Structure

```text
results/
└── K562_chr22/
    ├── Metrics/
    ├── Neighborhoods/
    ├── Peaks/
    ├── Predictions/
    └── processed_genes_file.bed
```

## 18. Success Criteria

The pipeline is considered validated when all of the following are true:

-  Repository cloned successfully.
-  Modules loaded successfully.
-  BAM integrity checks passed.
-  AvgHiC generated successfully.
-  Biosample configuration updated.
-  Snakemake dry run successful.
-  PBS job submitted successfully.
-  Peaks generated.
-  Candidate enhancers generated.
-  Neighborhoods generated.
-  ABC predictions generated.
-  QC metrics generated.
-  Biological outputs validated.

Detailed methods from orifinal ABC documentation; https://abc-enhancer-gene-prediction.readthedocs.io/en/latest/usage/methods.html#
