# The Generalized Activity-By-Contact (gABC) Model; Methodology 

*Based on: Hecker, Behjati Ardakani, Karollus, Gagneur, Schulz (2023). "The adapted Activity-By-Contact model for enhancer–gene assignment and its application to single-cell data." Bioinformatics 39(2), btad062.*

---

## 1. The problem this model is trying to solve

Every gene in your genome has a promoter (the "on switch" right next to the gene), but genes are also controlled from a distance by **enhancers** — stretches of DNA that can sit tens of thousands to millions of base pairs away and still boost a gene's expression. The DNA folds back on itself in 3D space so that a faraway enhancer can physically touch the promoter it regulates.

The hard problem in genomics is: **given a list of possible enhancers and a list of genes, how do you know which enhancer controls which gene?** A gene often has several candidate enhancers nearby, and one enhancer can sit near several genes. You need a scoring system to rank which enhancer–gene pairs are the real regulatory links.

The **Activity-By-Contact (ABC) model**, invented by Fulco et al. in 2019, was one of the most successful answers to this problem. This 2023 paper takes that model and fixes two of its weaknesses, calling the fixed version the **generalized ABC (gABC) score**.

---

## 2. The original ABC model, explained simply

The idea behind ABC is intuitive:

> An enhancer is likely to regulate a gene if (1) the enhancer is very **active** (lots of open chromatin / histone marks, signs it's "switched on") AND (2) the enhancer is in frequent physical **contact** with that gene's promoter (it touches it a lot in 3D space).

So for every enhancer *r* and every candidate gene *g* near it, you multiply:

- **Activity of the enhancer (A_r)**; a number representing how "on" that enhancer is
- **Contact frequency (C_r,g)**; a number representing how often that enhancer physically touches gene g's promoter

And then you compare this product to the same product summed over **all** the other enhancers that could plausibly regulate that same gene (all enhancers within a defined window around the gene, called *R_g*). This turns it into a relative score — basically "what fraction of gene g's total regulatory input comes from enhancer r?"

**The original ABC formula:**

```
                  A_r · C_r,g
ABC(r, g)  =  ─────────────────────
               Σ (i ∈ R_g) A_i · C_i,g
```

In plain words: *(this enhancer's activity × its contact with the gene) divided by (the sum of activity × contact for every candidate enhancer of that gene)*.

Because of the division, all the ABC scores for a given gene's candidate enhancers **add up to 1**; like slicing a pie. In practice, researchers pick a cutoff score (e.g., 0.02) and call anything above that cutoff a "real" enhancer-gene link.

**What goes into A_r (activity)?** Any of these read-count-based measurements at the enhancer region:
- DNase-seq (measures open/accessible chromatin)
- ATAC-seq (also measures open/accessible chromatin, a newer/easier assay)
- H3K27ac ChIP-seq (measures a histone mark associated with active enhancers)

The original Fulco et al. version required **both** DNase-seq AND H3K27ac ChIP-seq together (the activity value for two-assay use is usually the *geometric mean* of the two read counts).

**What goes into C_r,g (contact)?** Usually a **Hi-C matrix** a genome-wide map of how often every pair of DNA regions touches each other in 3D, measured experimentally. This can be:
- A cell-type-specific Hi-C matrix (best but not always available)
- A Hi-C matrix averaged across many cell types (used when cell-type-specific data isn't available)
- A purely mathematical estimate based on the "fractal globule" model, which just assumes contact frequency decreases with linear genomic distance (used when no Hi-C data at all is available)

A small constant number called a **pseudocount** is added to every C_r,g value. This is a standard statistical trick: it prevents any candidate enhancer from being completely excluded from consideration just because its measured contact frequency happened to be recorded as zero.

---

## 3. What was wrong with the original ABC model (the two problems this paper fixes)

### Problem 1: It's "gene-centric," not "enhancer-centric"

The original ABC score is calculated completely from the *gene's* point of view: for gene g, you look at all its candidate enhancers and normalize their scores so they sum to 1 for that one gene. But here's the catch, a single enhancer *r* might sit near **multiple genes**, not just gene g. The original formula uses the enhancer's *full, undivided* activity (A_r) every single time it's scored against a different candidate gene. It never asks: "wait, doesn't this enhancer also have to share its regulatory attention across all the *other* nearby genes it might also be talking to?"

This can inflate false positives: a very highly active enhancer near many genes gets to contribute its full activity value to each and every one of those genes' calculations, when biologically it probably can't be doing all of that at once.

### Problem 2: Only one transcription start site (TSS) per gene is used

Many genes actually have **multiple transcription start sites**, multiple valid "starting points" where transcription of that gene can begin, often due to alternative promoters. The original ABC model picks just one TSS (typically the 5′-most one) to measure contact frequency against. This throws away potentially useful information from all the enhancer's other TSS contacts.

---

## 4. Fix #1: Gene-specific enhancer activity (the "g" in gABC)

The authors reasoned: instead of giving each enhancer's full activity to every gene it's near, we should **split the enhancer's activity across all its candidate target genes**, proportionally to how often it contacts each one relative to the others.

**Step-by-step logic:**

First, they define the *true* gene-specific activity mathematically as a decomposition:

```
A_r  =  Σ (g ∈ G_r) A_r,g
```

In words: *the enhancer's total activity A_r is defined as the sum of its "sub-activities" toward each gene g in the set of all genes near that enhancer (G_r).* This is really just a conceptual definition, we don't actually know A_r,g (the piece of activity aimed specifically at gene g) directly from any experiment.

So the next step is to **approximate** A_r,g using something we *can* measure: contact frequency. The logic is, if an enhancer contacts gene A twice as often as it contacts gene B, then twice as much of its "regulatory effort" is probably directed at gene A.

```
                    C_r,g
A_r,g  ≈  A_r  ×  ─────────────
                  Σ (j ∈ G_r) C_r,j
```

In plain words: *take the enhancer's total activity A_r, and multiply it by the fraction of its total contact "traffic" that goes specifically to gene g* (contact with g, divided by the sum of contact with every gene near that enhancer).

This is the **"scaled relative activity"** the question is asking about. It's not one fixed universal number, it's a per enhancer-gene-pair value, computed as:

**scaled relative activity (A_r,g) = (enhancer's raw activity A_r) × (contact fraction directed at gene g)**

Example, to make this concrete: suppose an enhancer *r* has activity A_r = 100 (in whatever activity units, e.g., normalized read counts), and it has measured Hi-C contact values of C_r,g1 = 30, C_r,g2 = 10, and C_r,g3 = 5 with three nearby genes. The total contact = 45. Then:

- A_r,g1 = 100 × (30/45) = 66.7
- A_r,g2 = 100 × (10/45) = 22.2
- A_r,g3 = 100 × (5/45) = 11.1

Notice these three "gene-specific activities" sum back up to ~100 (the original activity), which matches the conceptual decomposition equation above. The enhancer's "attention" has been divided proportionally across the genes it contacts, instead of being handed out in full to each one.

**Now plug this new gene-specific activity back into the ABC-style formula:**

```
                  A_r,g · C_r,g
ABC_r,g  =  ──────────────────────────
             Σ (i ∈ R_g) A_i,g · C_i,g
```

This looks almost identical to the original ABC formula — the only change is that A_r (plain activity) has been replaced everywhere by A_r,g (the gene-specific, "shared out" activity). This is the **first half** of the gABC adaptation. It reduces the score particularly for enhancers that are in contact with many different genes, because their activity now gets diluted across all of them, rather than credited fully and repeatedly.

---

## 5. Fix #2: Using all transcription start sites (the second half of gABC)

Instead of picking one TSS per gene, the model sums contributions across **every annotated TSS** of that gene (called the set TSS_g):

```
              Σ (t ∈ TSS_g) A_r,t · C_r,t
gABC_r,g  =  ──────────────────────────────────────
              Σ (i ∈ R_g) Σ (t ∈ TSS_g) A_i,t · C_i,t
```

In plain words: instead of computing one activity-times-contact value per enhancer-gene pair, you compute one for **each TSS** of the gene, and add them all up (both in the numerator, for the specific enhancer r, and in the denominator, across all candidate enhancers i for that gene). This lets an enhancer that happens to be positioned near a lesser-used alternative TSS still get proper credit, instead of being penalized just because it doesn't touch the "main" TSS.

**This final equation, combining both fixes, is the official gABC score formula.**

---

## 6. What the actual "normalized Hi-C contact" value is

The paper doesn't invent a new contact metric, it uses the same Hi-C-derived contact frequency idea as the original ABC model, just applied per TSS instead of per gene as a whole. Practically:

1. Start with a **Hi-C contact matrix**; think of this as a giant table where rows and columns are small genomic bins (e.g., 5 kilobase (kb) windows across the whole genome), and each cell in the table records how frequently those two bins were found physically touching, based on sequencing reads from a Hi-C experiment.
2. This raw matrix gets **normalized** using standard Hi-C processing methods (accounting for things like sequencing depth and genomic distance biases), this is standard practice and not something unique to this paper; they used a **K562 Hi-C matrix at 5 kb resolution** (from Rao et al. 2014) as their primary contact source.
3. For a given enhancer-TSS pair, C_r,t is simply the value read out of this normalized matrix at the bin corresponding to the enhancer's location and the bin corresponding to the TSS's location.
4. A small **pseudocount** is added to every contact value (so that a true-zero measurement doesn't remove a candidate enhancer from consideration entirely — see the Supplementary Material referenced in the paper for the exact pseudocount value used).
5. When true Hi-C data for the exact cell type isn't available, two backup options are used instead:
   - An **average Hi-C matrix** built by Fulco et al. from averaging measurements across 10 different cell types
   - A purely distance-based estimate from the **fractal globule model**, which just assumes contact probability is proportional to the inverse of the linear genomic distance between the two regions (no actual experimental Hi-C data needed at all) — this is the strategy scE2G (the 2026 follow-up paper) later adopted exclusively, since single-cell Hi-C data essentially doesn't exist.

---

## 7. How the enhancer activity value (A_r) is actually computed

The activity term isn't some abstract number either, it's a normalized sequencing read count:

- For **DNase-seq**, **ATAC-seq**, or **H3K27ac ChIP-seq**, you count how many sequencing reads from that assay fall inside the candidate enhancer region.
- When **two assays are combined** (as in the original ABC model's default setup), the activity is the **geometric mean** of the two normalized read counts (e.g., geometric mean of DNase-seq reads and H3K27ac ChIP-seq reads in that region).
- This paper's major practical finding (see Section 9 below) is that using **just one assay** — DNase-seq or ATAC-seq alone — gives nearly the same accuracy as using two assays combined, which matters enormously for single-cell data where measuring two modalities in the same cell is extremely difficult.

---

## 8. STARE: turning enhancer-gene links into transcription factor (TF) predictions

The gABC score alone tells you *which enhancers regulate which genes*. But the paper goes one step further with a companion pipeline called **STARE**, which asks: *given those enhancer-gene links, which transcription factors (TFs) are likely driving the regulation of each gene?*

**Step 1; quantify TF binding affinity within each enhancer.**
Instead of calling hard "TF binds here / doesn't bind here" decisions (which requires setting an arbitrary threshold and throws away information about weak-but-real binding), STARE uses a tool called **TRAP**, which computes a continuous **binding affinity** score for each TF at each position in a DNA sequence, based on a biophysical model of how well the TF's known binding motif matches that sequence. Higher affinity = more likely the TF physically binds there. The paper used a curated set of **818 human TF motifs** (position frequency matrices) pooled from three motif databases (JASPAR 2022, HOCOMOCO v11, and Kheradpour & Kellis 2014).

**Step 2; summarize TF affinity at the gene level, combining it with the enhancer-gene link scores.**
Two summarization formulas are used, depending on whether the underlying enhancer-gene link was found using the **gABC score** or via a simpler **fixed-window approach** (just taking every open region within a set window of the gene, without any activity/contact weighting).

**(a) Window-based summarization (simpler baseline approach):**

```
              af_r,tf
af_g,tf = Σ  ───────── · A_r · e^(−d_r,g / d_0)
        (r∈R_g)  ml_tf
```

Breaking this down in plain words:
- **af_r,tf** = the raw TF affinity of transcription factor "tf" in region r (from TRAP)
- **ml_tf** = the "motif length" of that TF (used to normalize, since longer motifs naturally accumulate more raw affinity)
- **A_r** = the activity of region r (same activity measure as before)
- **e^(−d_r,g / d_0)** = an **exponential decay function** based on the distance (d_r,g) between region r and gene g's TSS — the farther away a region is, the less it contributes, following a smooth decay curve rather than a hard cutoff
- **d_0 = 5,000 base pairs (5 kb)**, this is the fixed constant that controls how quickly the decay happens (this specific numeric value, 5000 bp, is explicitly given in the paper, based on a decay function first proposed by Ouyang et al. 2009)

So this whole formula says: *for each open region near gene g, take its TF affinity (normalized by motif length), multiply by that region's activity, and multiply again by a distance-decay penalty, then sum this across all open regions near the gene.*

**(b) gABC-based summarization (the more sophisticated version, used once enhancer-gene links have already been called with gABC):**

Regions very close to the TSS (**≤ 2,500 base pairs**) are always automatically included regardless of their gABC score, because the paper notes (citing Schmidt et al. 2019) that promoter-proximal regions are highly informative for gene expression regulation on their own — you don't want to accidentally throw them away just because their calculated activity/contact score happened to be low. For these close regions, the same exponential decay scaling (with d_0 = 5,000 bp) as above is applied to the plain activity A_r.

For everything **beyond 2,500 bp**, instead of the distance-decay function, the model uses the **gene-specific relative activity A_r,g** calculated earlier (Section 4), since at this point you already have a proper gABC-informed measure of how much of that region's activity is really "aimed at" this particular gene, so you don't need the simpler distance-decay approximation anymore.

Written out:

```
              af_r,tf     { A_r · e^(−d_r,g/d_0),   if d_r,g ≤ 2500 bp
af_g,tf = Σ  ─────── ·   {
        (r∈R_g)  ml_tf     { A_r,g,                  otherwise
```

There's a parallel version of this formula for when the plain (non-generalized) ABC score was used to define the enhancer-gene links instead of gABC — in that case, for the "otherwise" (>2500 bp) case, the formula divides the enhancer's activity by the maximum observed contact value across all region-gene pairs (C_max), so that both scaling factors for activity stay bounded between 0 and 1, matching the same overall logic just using the plain ABC-style contact normalization instead of the gABC-style gene-specific one.

**Step 3 three additional gene-level features are also recorded**, since the authors found (citing their earlier work, Schmidt & Schulz 2019) that these are independently predictive of gene expression:
1. The number of regulatory regions assigned to a gene
2. The average distance of those regions to the TSS
3. The average base-pair length of those regions

**Step 4 feed all of this into a gene expression prediction model.**
The gene-level TF affinity matrix (genes × TFs) plus the three extra features are used as input to a tool called **INVOKE**, which fits a linear regression model to predict gene expression from TF affinity scores, and automatically selects which TFs are most predictive.

---

## 9. Benchmark #1 — CRISPR interference (CRISPRi) validation on K562 cells

This is the primary, most rigorous test of whether gABC actually identifies real enhancer-gene links, because it uses **experimentally validated ground truth**: genes were directly perturbed with CRISPR-based tools, and researchers measured whether disabling a candidate enhancer actually changed the target gene's expression. If it did, that pair is labeled a **true positive** ("valid" interaction); if not, it's a **negative**.

**Three independent CRISPRi datasets were used, each with a very different scale:**

| Dataset | Method used | Total interactions tested | Number of "valid" (true positive) interactions |
|---|---|---|---|
| Gasperini et al. 2019 | Pooled CRISPRi + single-cell RNA-seq, high multiplicity of infection | 37,738 | 755 |
| Schraivogel et al. 2020 | Targeted Perturb-seq (TAP-seq), 2 chromosomes only | 9,093 | 69 |
| Fulco et al. 2019 | CRISPRi-FlowFISH + collected external data | 3,999 | 158 |

Notice how small the "valid" fraction is in every dataset (roughly 1–4% of tested pairs are true positives) — this is a classic **class-imbalance problem**, which is exactly why the paper reports **AUPRC (Area Under the Precision-Recall Curve)** rather than plain accuracy: AUPRC is the standard metric for imbalanced classification problems because it focuses on how well the model ranks the rare positive cases above the many negatives, rather than being dominated by how well it identifies the (easy, plentiful) negatives.

**Four different ways of measuring enhancer activity were tested for each dataset:**
1. DNase-seq alone
2. H3K27ac ChIP-seq alone
3. Geometric mean of DNase-seq and H3K27ac ChIP-seq together (the original ABC's default)
4. ATAC-seq alone

**Two ways of measuring contact were tested:**
1. A real, cell-type-matched K562 Hi-C matrix (5 kb resolution)
2. The 10-cell-type-averaged Hi-C matrix

### Actual AUPRC results (Table 1 from the paper)

Using the K562 Hi-C matrix as contact source:

| Activity assay | Gasperini: ABC / gABC | Schraivogel: ABC / gABC | Fulco: ABC / gABC |
|---|---|---|---|
| DNase + H3K27ac | 0.4421 / **0.5042** | 0.3600 / **0.5717** | 0.4365 / **0.4710** |
| DNase only | 0.4333 / **0.5076** | 0.3549 / **0.5592** | 0.4167 / **0.4552** |
| H3K27ac only | 0.3816 / **0.4596** | 0.2746 / **0.5050** | 0.3835 / **0.4388** |
| ATAC only | 0.4919 / **0.5408** | 0.2909 / **0.4884** | 0.3702 / **0.4176** |

(Bold numbers = the gABC score, which won in every single comparison shown here.)

Using the averaged (10-cell-type) Hi-C matrix instead of K562-specific Hi-C, the numbers were nearly identical, showing gABC works almost as well even without cell-type-matched 3D contact data.

**Overall summary numbers reported:**
- Averaged across all datasets and assay combinations, gABC scored **0.107 AUPRC points higher** than plain ABC, a substantial improvement in absolute terms given the baseline AUPRC values are only around 0.3–0.5.
- Breaking the improvement down by which of the two fixes contributed more: the **gene-specific activity fix alone** contributed an average AUPRC gain of **0.026**, while the **all-TSS fix alone** contributed a larger average gain of **0.053**, meaning the TSS fix mattered more than the activity-sharing fix, though combining both gave the full 0.107 improvement (showing they're at least partly complementary rather than redundant).
- When contact was estimated using only linear genomic distance (the "fractal globule" model, no real Hi-C data at all), the gABC improvement over ABC shrank to an average gain of **0.048**, still a real improvement, just smaller, showing that gABC's benefit is partly (but not entirely) dependent on having some real contact information to redistribute.

### Statistical significance testing

- A **Wilcoxon signed-rank test** (a non-parametric test appropriate for paired, non-normally-distributed comparisons) was used to test whether gABC's AUPRC improvement over ABC was significant across all the assay/dataset combinations together. Result: **p ≈ 0.0005**, a strong significant result.
- For pairwise comparisons on individual dataset/assay combinations, the authors also computed **area under the ROC curve (AUROC)** and tested significance of the *difference* between two AUROC curves using the **DeLong test** (a standard statistical method specifically designed for comparing two correlated ROC curves derived from the same underlying data). Result: gABC's AUROC was significantly higher in **10 out of 12** such pairwise comparisons across the CRISPRi screens and activity assays tested.

### Where exactly does gABC win over ABC?

The authors dug deeper into the largest dataset (Gasperini) to understand the *mechanism* of gABC's improvement, and found: the original ABC model tends to call **more false-positive target genes specifically for enhancers that have very high activity** — exactly the failure mode gABC's gene-sharing correction was designed to fix, since a highly active enhancer near several genes was previously "double-counted" (or "N-times-counted") in the original formula. There was also a small subset of enhancers sitting in gene-dense regions where gABC actually called *more* false positives than plain ABC — so the fix isn't universally perfect, but the trade-off favors gABC overall.

### Comparison against Enformer (a deep learning baseline)

**Enformer** (Avsec et al. 2021) is a large sequence-based deep neural network that predicts gene expression and chromatin activity directly from raw DNA sequence — a completely different approach from ABC/gABC (no explicit activity or contact measurements at all, just sequence). To estimate an enhancer's regulatory effect using Enformer, the authors performed **in silico mutagenesis**: computationally deleting or scrambling the enhancer's DNA sequence (either replacing a 2 kb window centered on the enhancer with neutral filler sequence, or shuffling that sequence over 25 randomized iterations) and measuring how much Enformer's predicted gene expression changed as a result. Because Enformer's usable "receptive field" (how far away in sequence it can meaningfully draw information from) is limited, this comparison was restricted to enhancer-gene pairs within **≤ 96 kb** of each other.

Result: gABC achieved higher AUPRC than Enformer on **all three CRISPRi validation datasets**, and this was also reflected in significantly higher AUROC values (all pairwise DeLong test p-values ≤ 0.05). The authors are careful to note this isn't entirely a fair fight, since Enformer was designed as a general gene-expression predictor, not specifically built to identify enhancer-gene *links* — but it's still a meaningful comparison since it shows a purpose-built, feature-engineered model (gABC) beating a very large, general-purpose deep learning model at this specific task.

---

## 10. Benchmark #2 Recovery of eQTL-gene pairs (independent, orthogonal validation)

CRISPR screens are powerful but limited to a handful of cell types and artificially force the perturbation. **Expression quantitative trait loci (eQTLs)** are a completely different, "natural experiment" type of evidence: these are genetic variants found in real human populations that are statistically associated with changes in a nearby gene's expression, catalogued at large scale by the **GTEx (Genotype-Tissue Expression) project** across dozens of human tissues.

Because eQTL fine-mapping (figuring out exactly *which* variant among many correlated ones is the causal one) is itself uncertain, the authors used **three different, independent fine-mapping statistical methods** and only kept "high confidence" eQTL-gene pairs agreed on by these methods:
1. **CAVIAR**
2. **CaVEMaN**
3. **DAP-G**

**How the benchmark worked:** For each of several matching cell types (4 human heart cell types from the Hocker et al. 2021 dataset, plus K562 cells), the authors took the enhancer-gene interactions predicted by ABC or gABC and asked: *of all the enhancer-gene pairs that we know (from eQTL data) are functionally linked, what fraction did we successfully "recover" among our top-scoring predicted interactions?* This fraction is called **Recall**. They specifically tested recall among the **top 100,000 / 200,000 / and 300,000 highest-scored interactions**.

**Result:** gABC recovered significantly more eQTL-gene pairs than plain ABC, consistently across **all** three fine-mapping methods and all eQTL datasets tested (Wilcoxon signed-rank test, p ≈ 0.0005, the same strong significance level as the CRISPR benchmark). This held true whether looking at the top 100k, 200k, or 300k scored interactions. gABC also beat a completely different method, **co-accessibility analysis using Cicero** (explained more in Section 11 below), at recovering eQTL-gene pairs.

---

## 11. Benchmark #3 Application to real single-cell heart data

This is the "proof of concept" showing gABC actually works usefully on real single-cell epigenomic data, not just bulk CRISPR/eQTL validation sets.

**Dataset used:** Single-nucleus ATAC-seq (snATAC-seq) and single-nucleus RNA-seq (snRNA-seq) from human heart tissue, from Hocker et al. 2021, spanning **8 distinct cell type clusters** (including atrial cardiomyocytes [aCM], ventricular cardiomyocytes [vCM], endothelial cells [EC], fibroblasts [FB], macrophages [MAC], lymphocytes [LC], adipocytes [AD], and nervous cells [NR]).

**Contact data:** Since single-cell Hi-C at this scale isn't practically available, they instead used **H3K27ac HiChIP data** from human left ventricle tissue (Anene-Nzelu et al. 2020), a bulk chromatin contact measurement shared across all the different cell type clusters — combined with each cell type's own snATAC-seq-derived activity measurements.

**Scale of the results:**
- **286,777 total candidate enhancer regions** were pooled across all cell types
- On average, **408,846 gABC-scored interactions** were predicted per cell type (standard deviation ≈ 12,200)
- Roughly **23.6%** of a given cell type's interactions were shared across every other cell type (i.e., "universal"/constitutive interactions)
- Each cell type also had its own **unique interactions** not found in any other cell type, though this varied a lot: on average about **11.6%** of a cell type's interactions were unique to it (standard deviation ≈ 5.1%)
- The largest overlap between exactly two cell types was between atrial and ventricular cardiomyocytes (aCM and vCM) — biologically sensible, since these are closely related cell types — sharing **39,707 interactions**
- On average, each expressed gene (defined as TPM ≥ 0.5) had a median of **4.75 assigned enhancers** (standard deviation ≈ 0.43) across cell types

### Sub-benchmark: Comparison against co-accessibility analysis (Cicero)

A very different, commonly used method for finding regulatory links from single-cell ATAC-seq data is **co-accessibility analysis**: instead of using activity + contact scoring, you just check whether the accessibility of two DNA regions is statistically correlated across single cells (implying they might be functionally linked, e.g., regulated together). The authors ran a tool called **Cicero** on the same heart snATAC-seq data, restricted to region-pairs within 250 kb of each other, and treated any co-accessible region that overlapped a gene's TSS window (a small 400 bp window around any annotated TSS) as a predicted enhancer-gene interaction. This produced **62,384 predicted interactions**.

**Result:** When tested on the same downstream tasks (eQTL recovery, gene expression prediction — see below), the co-accessibility-based interactions performed **worse** than gABC-based interactions on both benchmarks.

### Sub-benchmark: Gene expression prediction accuracy

Using the STARE pipeline (Section 8), the authors trained gene expression prediction models based on TF affinity matrices derived from different upstream methods, and compared their accuracy using **Pearson correlation coefficient**, averaged over **10-fold outer cross-validation** (meaning the data was split 10 ways, with each fold held out for testing once, giving a robust average performance estimate rather than a single lucky/unlucky split).

**Results (average Pearson correlation across cell types):**
- gABC (using H3K27ac HiChIP contact data): **μ ≈ 0.563**, the best-performing approach
- gABC (using the averaged Hi-C matrix instead of HiChIP): **μ ≈ 0.556**, nearly as good, showing the choice of contact data source matters less than having gABC's gene-sharing correction at all
- Plain (regular) ABC score: **μ ≈ 0.538** — noticeably lower than either gABC variant
- Co-accessibility (Cicero) based interactions: **μ ≈ 0.505** — the worst-performing method tested

A **Mann-Whitney U test** (a non-parametric test for comparing two independent groups) was used to assess statistical significance of these differences, with a significance threshold of p ≤ 0.05.

They also tested a **500 kb search window** instead of the default (since the co-accessibility method's 250 kb cap limited a completely fair comparison), this only marginally reduced gABC's performance (μ ≈ 0.562), showing the method is fairly robust to this parameter choice.

### Characterizing cell-type-specific (CS) genes

The authors specifically defined "cell-type-specific" (CS) genes as those with expression **z-score ≥ 2** across cell types (meaning notably higher expression in one cell type than the average) and **TPM ≥ 0.5** (meaning meaningfully expressed at all, not just background noise). On average, **1,404 genes** per cell type met this CS definition (standard deviation ≈ 582).

Compared to non-CS genes, they found (all differences tested at p ≤ 0.05 using Mann-Whitney U test):
- CS genes had **more assigned enhancers** than non-CS genes in nearly every cell type (all except lymphocytes/LC) — matching a similar finding from the original Fulco et al. 2019 paper, that tissue-specific genes tend to have more enhancers than "housekeeping"/ubiquitously expressed genes
- CS genes had a **higher percentage of unique (cell-type-specific) interactions** — meaning a larger fraction of their assigned enhancers were found *only* in that one cell type
- Most cell types showed **slightly higher average enhancer activity** for CS gene-linked enhancers compared to non-CS gene-linked enhancers (except in aCM and FB cell types)
- No clear trend was found for average contact frequency or average TSS distance between CS and non-CS gene-linked enhancers

When they repeated the gene expression prediction specifically restricted to only CS genes, overall prediction accuracy dropped somewhat (which makes sense — cell-type-specific expression patterns are inherently harder to predict than average expression levels), but gABC still consistently outperformed plain ABC even in this harder, CS-genes-only setting.

---

## 12. Benchmark #4 Runtime / computational efficiency

Since the whole point of extending ABC to single-cell data is practicality at scale (potentially thousands of cells or cell clusters, each needing its own scoring run), the authors also benchmarked the speed of their software implementation, called **STARE**.

- They compared their own optimized implementation against the **original ABC pipeline code released by Fulco et al.**, tested on a task of scoring **155,976 candidate enhancers against 24,586 genes within a 10-megabase (Mb) window**, in K562 cells, run with a varying number of parallel processor cores. Each measurement was the mean of **five separate runs**.
- Separately, they measured runtime **per activity column** (i.e., per additional cell type / sample processed in the same batch), on the single-cell heart dataset (286,777 candidate enhancers, 55,765 genes, 5 Mb window, 818 TFs assessed), including the time needed to write and compress output files. Each measurement was the mean of **three runs**.
- **Key finding:** Runtime per additional activity column **decreases** the more columns (cell types/samples) you process together in a single batch run — meaning STARE is specifically optimized for the realistic single-cell use case of scoring many cell types/clusters at once, rather than one at a time, and can process large datasets "in a few minutes" once batched efficiently.

---

## 13. Summary

The original ABC model scored enhancer-gene pairs using (enhancer activity) × (contact frequency), normalized per gene. The gABC model makes two changes: first, it divides an enhancer's activity proportionally across every gene it's near (weighted by relative contact frequency to each), so a promiscuous enhancer near many genes no longer gets to "double count" its full activity for each one; second, it sums contact information across *every* annotated transcription start site of a gene instead of arbitrarily picking just one. These two changes, especially the TSS fix, produced a substantial and statistically significant average improvement of about 0.107 AUPRC points over three independent CRISPR-validated benchmark datasets, beat a large sequence-based deep learning model (Enformer), recovered more real eQTL-gene links from GTEx data, and — when combined with a companion tool (STARE) that summarizes transcription factor binding affinities per gene — produced better gene expression prediction models than either the original ABC score or a competing co-accessibility-based method, when applied to real single-cell heart tissue data. A key practical side-finding was that using just one chromatin accessibility assay (DNase-seq or ATAC-seq) instead of the two required by the original method gives nearly identical accuracy, which is what makes gABC realistically usable on single-cell data in the first place (since measuring two separate modalities in the same individual cell is very difficult with current technology).