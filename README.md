# Data Mining of Antimicrobial Resistance Patterns Across Bacterial Pathogens

**Kshitiz Regmi**\
Department of Computer Science, Georgia State University, Atlanta, GA, USA\
✉️ [kregmi3@student.gsu.edu](mailto:kregmi3@student.gsu.edu) · ORCID: [0009-0007-4735-4323](https://orcid.org/0009-0007-4735-4323)

This repository contains the code, result tables and figures for the report *Data Mining of Antimicrobial Resistance Patterns Across Bacterial Pathogens*. It applies two data mining tasks to 1.84 million NCBI Pathogen Detection records across five bacterial species:

1. **Frequent pattern mining:** FP-Growth association rules among acquired antimicrobial resistance (AMR) genes.
2. **Classification:** four classifiers that predict resistance to **gentamicin** and **ciprofloxacin** from genotype.

The central question is about **evaluation**. Bacterial isolates are not independent samples: isolates from the same lineage share a common ancestor and carry many of the same genes. A random train/test split puts close relatives on both sides, so the test set is not really unseen. We measure how much this inflates both the association rules and the classifiers by comparing three splitting strategies:

| Split | Unit moved to the test set | Close relatives in training? |
|---|---|---|
| **Random** | single isolates | yes: 86.8% of test isolates on average |
| **Sequence type (ST)** | whole MLST sequence types | yes: 68.0% on average |
| **Family** | whole families (STs linked by single-locus variants) | **no: 0%** |

---

## Main results

| | Random | ST | Family |
|---|---:|---:|---:|
| Test isolates with a close relative in training | 86.8% | 68.0% | **0.0%** |
| **FP-Growth:** median rule retention (mean of 5 species) | 81.5% | 69.3% | **63.8%** |
| **Gentamicin**, genes only: balanced accuracy (mean of 4 classifiers) | 91.3% | 88.0% | **88.0%** |
| **Ciprofloxacin**, genes only: balanced accuracy | 85.8% | 71.2% | **70.5%** |
| **Ciprofloxacin**, genes + point mutations: balanced accuracy | 93.3% | 88.8% | **87.9%** |

- **Rules look more general than they are.** About one in five rules that hold under a random split fails on unseen families. In *A. baumannii*, rule retention falls from 85.0% to 45.6%.
- **How badly a classifier is inflated depends on the resistance mechanism.** Gentamicin resistance comes from acquired, horizontally transferred genes, and its accuracy barely drops. Ciprofloxacin resistance comes mainly from chromosomal point mutations. With genes alone, the model picks up lineage markers that happen to be present, and accuracy falls about 15 points on unseen families.
- **The right features undo most of the drop.** Adding the gyrA/parC point mutations, which actually cause ciprofloxacin resistance, brings family-split accuracy back to 87.9%.

---

## Data

Source: [NCBI Pathogen Detection](https://www.ncbi.nlm.nih.gov/pathogens/). It provides isolate metadata, AMRFinderPlus genotypes (acquired genes and point mutations), laboratory antimicrobial susceptibility testing (AST) phenotypes, and SNP clusters. Raw releases are on the [NCBI FTP site](https://ftp.ncbi.nlm.nih.gov/pathogen/Results/): `PDG000000010.1963`, `PDG000000012.2572`, `PDG000000004.6418`, `PDG000000002.4286`, `PDG000000073.1325`. MLST schemes and allelic profiles come from [PubMLST](https://pubmlst.org/).

| Species | Records | After de-dup. | ARM (MLST-typed) | CIP R | CIP S | GEN R | GEN S |
|---|---:|---:|---:|---:|---:|---:|---:|
| *Acinetobacter baumannii* | 61,738 | 15,309 | 916 | 794 | 247 | 804 | 202 |
| *Klebsiella pneumoniae* | 168,150 | 79,044 | 963 | 714 | 254 | 501 | 413 |
| *Escherichia coli* | 522,015 | 323,508 | 971 | 183 | 793 | 167 | 766 |
| *Salmonella enterica* | 910,458 | 217,127 | 975 | 60 | 919 | 105 | 858 |
| *Staphylococcus aureus* | 178,449 | 112,109 | 950 | 38 | 671 | 100 | 856 |
| **Total** | **1,840,810** | **747,097** | **4,775** | **1,789** | **2,884** | **1,677** | **3,095** |

ARM = isolates used for lineage-aware association rule mining. CIP = ciprofloxacin, GEN = gentamicin, R/S = resistant/susceptible. Several datasets are strongly imbalanced, e.g. *S. aureus* ciprofloxacin has 38 R and 671 S.

---

## Pipeline from a data mining perspective

```
 1.84M records ──► PREPROCESSING ─────────────────────► TRANSACTIONS
                   • species filter                    one isolate = one transaction
                   • de-dup: 1 per SNP cluster          items = acquired AMR genes
                     × country × year (747k)            (binary presence / absence)
                   • drop uncertain calls
                   • drop intrinsic genes
                          │
                          ▼
                   LINEAGE GROUPING (MLST, 7 loci)
                   ST ──single-linkage, ≤1 allele──► family
                          │
          ┌───────────────┴────────────────┐
          ▼                                ▼
  TASK 1: FREQUENT PATTERNS        TASK 2: CLASSIFICATION
  FP-Growth on training data       LR · linear SVM · RF · gradient boosting
  → do the rules hold on test?     → R vs S for gentamicin, ciprofloxacin
          │                                │
          └────── evaluated under random / ST / family splits ──────┘
```

### Preprocessing
- **Data cleaning:** placeholder values (`missing`, `not collected`, …) become nulls. `year` is parsed from the collection date and `country` from the location.
- **Data reduction (de-duplication):** an outbreak can contribute hundreds of near-identical genomes. Keeping one isolate per *SNP cluster × country × year* cuts 1.84 M records to 747 k. Without this step, outbreak strains would dominate the support counts.
- **Noise removal:** AMRFinderPlus calls tagged `PARTIAL`, `MISTRANSLATION` or `HMM` are dropped as uncertain. `POINT` calls (point mutations) go into a separate feature table.
- **Removing trivial items:** intrinsic chromosomal genes that nearly every isolate of a species carries are removed. Examples: most `blaOXA` and `blaADC` in *A. baumannii*, `blaSHV`/`oqxAB`/`fosA` in *K. pneumoniae*, `blaEC` in *E. coli*. They would only generate rules with near-100% support. Curated lists keep the acquired variants, such as `blaOXA-23` and `blaSHV-12`.
- **Transformation:** each isolate becomes a binary vector over genes found in 2–90% of isolates. This is the item table for FP-Growth and the feature matrix for the classifiers.

### Lineage grouping
Each MLST profile has 7 allele numbers that define a sequence type (ST). STs whose profiles differ at most at one locus (Hamming distance ≤ 1/7) are joined by **single-linkage hierarchical clustering** into a **family**, which is roughly a clonal complex. Group splitting at the ST and family level then works like grouped cross-validation: a whole group goes to either training or test, never both.

---

## Task 1: Association rule mining (FP-Growth)

**Setup.** FP-Growth (`mlxtend`) with itemsets of up to 3 genes.

| Measure | Threshold | Meaning |
|---|---|---|
| support | ≥ 2% | the gene set occurs in at least 2% of isolates |
| confidence | ≥ 80% | among isolates carrying A, at least 80% also carry B |
| lift | ≥ 1.5 | carrying A makes B at least 1.5× more likely than its baseline rate |

### Rules mined on all de-duplicated isolates

| Species | Gene items | Strong rules | Top rule (support / confidence / lift) |
|---|---:|---:|---|
| *A. baumannii* | 40 | 1,218 | `aph(3'')-Ib → aph(6)-Id` (40.6% / 98.0% / 2.41) |
| *K. pneumoniae* | 58 | 1,019 | `aph(3'')-Ib → aph(6)-Id` (29.8% / 98.1% / 3.19) |
| *E. coli* | 37 | 350 | `aph(6)-Id → aph(3'')-Ib` (24.8% / 95.6% / 3.68) |
| *S. enterica* | 11 | 12 | `aph(3'')-Ib → aph(6)-Id` (5.2% / 97.6% / 17.56) |
| *S. aureus* | 27 | 447 | `aph(3')-IIIa → mecA` (13.7% / 91.4% / 1.84) |

The aminoglycoside pair `aph(3'')-Ib` + `aph(6)-Id` (often with `sul2`) is the strongest pattern in all four Gram-negative species. In *S. aureus*, the strongest rules link `aph(3')-IIIa` to methicillin resistance (`mecA`) and to the `blaZ` regulators (`blaR1`, `blaI`).

### Do the rules hold on unseen lineages?
Rules are mined on about 70% of the MLST-typed isolates and checked on the remaining 30%. A rule is **retained** if its confidence on the test set is still ≥ 80%. A rule is only judged if at least 5 test isolates carry its antecedent. This is repeated over **200 splits** per strategy.

Median rule retention (%):

| Species | Random | ST | Family |
|---|---:|---:|---:|
| *A. baumannii* | 85.0 | 54.0 | **45.6** |
| *K. pneumoniae* | 82.1 | 81.1 | 81.6 |
| *E. coli* | 76.2 | 74.3 | 73.7 |
| *S. enterica* | 75.0 | 66.7 | 52.3 |
| *S. aureus* | 89.1 | 70.6 | 65.9 |
| **Mean** | **81.5** | **69.3** | **63.8** |

![Rule retention per species and split](figures/all_result1.png)

**Interpretation.** In *A. baumannii* and *S. aureus*, a few dominant clones carry fixed sets of resistance genes. Many of their "rules" are really clone signatures, and they fail on other families. In *K. pneumoniae* and *E. coli*, the co-occurring genes travel together on plasmids across lineages, so their rules survive family splitting. *S. enterica* has only 12 rules, of which about 6–8 can be judged per split, so its retention values are noisy.

---

## Task 2: Classification of resistance

**Setup**
- **Target:** R (1) or S (0), using isolates with exactly one clear AST result for the drug.
- **Feature sets:** (a) acquired genes only; (b) acquired genes + point mutations. Features present in fewer than 1% of *training* rows are dropped.
- **Classifiers:** logistic regression and linear SVM (linear), random forest and histogram gradient boosting (non-linear). All use scikit-learn defaults with `class_weight="balanced"`.
- **Protocol:** 20% is held out as the test set first. 5-fold CV runs on the remaining 80% (`StratifiedGroupKFold` for group splits). The model is refit on the 80% and scored once on the test set. This is repeated **10 times**, each with a new test set.
- **Class imbalance under group splits:** moving whole groups can leave the test set with almost no resistant isolates. A group split is only accepted if its test set holds 10–30% of all R isolates.
- **Metrics:** balanced accuracy, ROC AUC and PR AUC (average precision). Plain accuracy would reward a model that always predicts S: 95% for *S. aureus* ciprofloxacin.

### Mean over the 4 classifiers and 5 species (test set, %)

| Drug | Features | Metric | Random | ST | Family |
|---|---|---|---:|---:|---:|
| Gentamicin | genes | balanced accuracy | 91.3 | 88.0 | 88.0 |
| | | ROC AUC | 94.5 | 92.1 | 92.6 |
| | | PR AUC | 90.7 | 87.3 | 86.0 |
| Gentamicin | genes + mutations | balanced accuracy | 91.1 | 87.3 | 87.5 |
| | | ROC AUC | 94.6 | 92.7 | 92.9 |
| | | PR AUC | 91.0 | 86.7 | 85.5 |
| Ciprofloxacin | genes | balanced accuracy | 85.8 | 71.2 | **70.5** |
| | | ROC AUC | 91.5 | 78.9 | 77.4 |
| | | PR AUC | 79.8 | 57.2 | **57.1** |
| Ciprofloxacin | genes + mutations | balanced accuracy | 93.3 | 88.8 | **87.9** |
| | | ROC AUC | 97.0 | 93.1 | 92.2 |
| | | PR AUC | 94.6 | 88.1 | 86.6 |

### Balanced accuracy per species (mean of 4 classifiers, %)

| Species | GEN genes<br>random → family | CIP genes<br>random → family | CIP genes + mut.<br>random → family |
|---|---|---|---|
| *A. baumannii* | 92.0 → 89.8 | 90.8 → 76.4 | 95.1 → 87.6 |
| *K. pneumoniae* | 87.5 → 83.3 | 84.3 → 77.9 | 90.1 → 84.2 |
| *E. coli* | 94.3 → 91.6 | 84.0 → 74.6 | 94.5 → 93.3 |
| *S. enterica* | 90.5 → 85.7 | 92.7 → **49.6** | 95.9 → 81.7 |
| *S. aureus* | 92.3 → 89.5 | 77.4 → 73.8 | 90.7 → 92.6 |

The most extreme case is *S. enterica* ciprofloxacin with genes only. It scores 92.7% under a random split and **49.6%, a coin flip, on unseen families**. 51 of its 60 resistant isolates belong to ST32. With a random split, the classifier learns the gene profile of ST32, not the cause of resistance.

The four classifiers are within 3 points of each other in every setting (see the notebook). **The splitting strategy matters far more than the choice of algorithm.**

![Balanced accuracy per species, classifier and split](figures/all_result2_test_bal_acc.png)

![Drop in balanced accuracy from random to ST/family split (random forest)](figures/all_drop.png)

### What do the models use?
Random forest feature importance, fitted on all labelled isolates, is used to explain the models, not to score them:
- **Ciprofloxacin:** the top features are QRDR point mutations: `gyrA_S83L`, `gyrA_D87N` and `parC_S80I` (*E. coli*), `gyrA_D87Y` (*S. enterica*, 40% of importance), `gyrA_S84L` and `parC_S80F` (*S. aureus*). Mutations carry 60–70% of total importance in *E. coli* and *S. aureus*.
- **Gentamicin:** the top features are aminoglycoside-modifying enzymes: `aac(6')-Ie/aph(2'')-Ia` (*S. aureus*, 56%), `aac(3)-IIe` (*K. pneumoniae*), `ant(2'')-Ia` (*A. baumannii*). Acquired genes carry 81–99% of importance.
- Markers such as `sul1` and `aadA1` rank high for gentamicin in *E. coli* and *S. enterica*. These genes are typically **carried alongside** resistance genes on integrons and do not cause gentamicin resistance. Lineage-aware evaluation exposes this kind of shortcut.

---

## Repository layout

```
.
├── amr_all_species_final.ipynb   # full analysis: preprocessing, FP-Growth, classification, plots
├── data/                         # input data (downloaded, not committed)
│   ├── {sp}_metadata.tsv.gz      #   NCBI isolate metadata: AMR genotypes, AST phenotypes
│   ├── {sp}_clusters.tsv.gz      #   NCBI SNP clusters
│   ├── {sp}_profiles.tsv         #   PubMLST allelic profiles (ST → 7 alleles)
│   ├── {sp}_mlst.csv             #   ST calls for the random sample (Task 1)
│   └── {sp}_tested.csv           #   ST calls for isolates with AST results (Task 2)
├── results/                      # 7 CSV tables per species
└── figures/                      # all plots as 300-dpi PNG + vector PDF
```

`{sp}` ∈ `ab` (*A. baumannii*), `kp` (*K. pneumoniae*), `ec` (*E. coli*), `se` (*S. enterica*), `sa` (*S. aureus*).

| `results/{sp}_*.csv` | Contents |
|---|---|
| `summary` | record counts, genes, rules, STs, families, R/S per drug |
| `leak` | % of test isolates with a close relative in training, per split |
| `rules` | strong rules mined on all de-duplicated isolates (support, confidence, lift) |
| `holds` | rule retention per split and seed (200 seeds) |
| `scores` | validation and test metrics plus confusion counts for every drug × split × features × classifier × repeat |
| `importance` | random forest feature importance per drug (gene or mutation) |
| `built_in` | intrinsic genes removed, and how common they are |

| `figures/` | Shows |
|---|---|
| `all_result1` | rule retention, all species × splits |
| `all_result2_test_{bal_acc,auc,pr_auc}` | classification metrics, all species × classifiers × splits |
| `all_drop` | drop in balanced accuracy, random → ST and random → family |
| `{sp}_result1` | leakage and rule-retention boxplots for one species |
| `{sp}_importance` | top 10 features per drug |
| `{sp}_{drug}_confusion_{model}` | confusion matrices summed over repeats |

---

## Reproducing

**1. Install**
```bash
pip install numpy pandas scipy scikit-learn matplotlib mlxtend gdown jupyter
```
Tested with Python 3.13, scikit-learn 1.9, pandas 2.3, mlxtend 0.25.

**2. Get the processed input files** (about 210 MB). The first notebook cell also does this.
```bash
gdown 11Xb_wl4BPOQERPIPzfSmfzd1m8gIPXlf
unzip -oq data.zip -d .
```
Direct link: <https://drive.google.com/file/d/11Xb_wl4BPOQERPIPzfSmfzd1m8gIPXlf>

**3. Run** `amr_all_species_final.ipynb` from top to bottom. It also runs on Google Colab. The settings are in Part 1:
```python
N_SPLITS       = 200     # Task 1: train/test splits per strategy
N_REPEATS      = 10      # Task 2: repeats, each with a new test set
MIN_SUPPORT    = 0.02
MIN_CONFIDENCE = 0.8
MIN_LIFT       = 1.5
DRUGS          = ["ciprofloxacin", "gentamicin"]
```
- The species loop skips any species that already has `results/{sp}_scores.csv`, so after a crash just re-run that cell. Delete `results/` to start fresh.
- The cross-species tables and figures (Part 4) read only from `results/`, so they can be regenerated without re-training anything.
- A full run is CPU-heavy. Lower `N_SPLITS` and `N_REPEATS` for a quick check.

---

## Limitations
- **Few positives in some datasets:** for example *S. aureus* ciprofloxacin (38 R) and *S. enterica* ciprofloxacin (60 R). Their scores are noisy; see the `R in test` column in `scores`.
- **MLST is coarse:** 7 housekeeping loci. Isolates in different families can still share plasmids and other mobile elements, so family splitting removes lineage-level overlap but not every shared genetic element.
- **Sampling bias:** NCBI Pathogen Detection over-represents clinical isolates and certain countries. De-duplication removes outbreak bias but not this.
- **Associations are not causation:** rules describe co-occurrence. Feature importance is descriptive.

---

## Citation

```bibtex
@article{regmi2026amr,
  title        = {Evaluating Antimicrobial Resistance Prediction Across Bacterial Pathogens and Unseen Lineages},
  author       = {Regmi, Kshitiz},
  year         = {2026},
  month        = {December},
  journal      = {arXiv preprint},
  eprint       = {2612.39329},
  archivePrefix = {arXiv},
  url          = {https://arxiv.org/abs/2612.39329}
}
```

GitHub also reads [CITATION.cff](CITATION.cff), which adds a **Cite this repository** button to the repository page.
