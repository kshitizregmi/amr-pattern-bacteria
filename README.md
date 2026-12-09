# Lineage-Related Data Leakage in Antibiotic Resistance Analysis

> **Do resistance gene associations and resistance predictions still hold when the model meets a bacterial lineage it has never seen?**

Closely related bacterial isolates share most of their genome. If you split isolates into training and test sets **at random**, near-identical relatives land on both sides, and the test set stops being "unseen" data. That inflates how well mined gene associations and ML resistance predictions appear to generalize.

This project measures that effect across **five priority pathogens** and **two antibiotics**. It compares three ways of splitting the data, from leaky to strict:

| Split | What goes into the test set | Relatives in training? |
|---|---|---|
| **random** | individual isolates | yes, many |
| **ST** | whole MLST sequence types | yes, through closely related STs |
| **family** | whole families (STs linked by single-locus variants) | **no** |

Everything lives in one notebook: [amr_all_species_final.ipynb](amr_all_species_final.ipynb).

---

## Species and drugs

| Code | Species | Isolates (raw) | After de-duplication | MLST-typed sample | STs | Families |
|---|---|---:|---:|---:|---:|---:|
| `ab` | *Acinetobacter baumannii* | 61,738 | 15,309 | 916 | 282 | 178 |
| `kp` | *Klebsiella pneumoniae* | 168,150 | 79,044 | 963 | 348 | 199 |
| `ec` | *Escherichia coli* | 522,015 | 323,508 | 971 | 390 | 239 |
| `se` | *Salmonella enterica* | 910,458 | 217,127 | 975 | 314 | 228 |
| `sa` | *Staphylococcus aureus* | 178,449 | 112,109 | 950 | 153 | 56 |

Prediction targets: **ciprofloxacin** (a fluoroquinolone, where resistance comes mostly from chromosomal point mutations) and **gentamicin** (an aminoglycoside, where resistance comes mostly from acquired genes).

---

## Key findings

### 1. Random splits leak heavily
Share of test isolates whose ST is identical to, or one allele away from, an ST in the training set (mean of 50 splits):

| Species | random | ST | family |
|---|---:|---:|---:|
| *A. baumannii* | 86.6% | 69.9% | 0.0% |
| *K. pneumoniae* | 84.2% | 69.7% | 0.0% |
| *E. coli* | 82.0% | 60.9% | 0.0% |
| *S. enterica* | 84.0% | 52.1% | 0.0% |
| *S. aureus* | 97.1% | 87.4% | 0.0% |

Splitting by ST alone still leaves most test isolates with a close relative in training. Only the family split removes the leak.

### 2. Association rules generalize worse to unseen lineages (Result 1)
Median % of strong rules (support ≥ 2%, confidence ≥ 80%, lift ≥ 1.5) mined on training data that still reach ≥ 80% confidence on the test data, over 200 splits:

| Species | random | ST | family |
|---|---:|---:|---:|
| *A. baumannii* | 85.0 | 54.0 | **45.6** |
| *S. aureus* | 89.1 | 70.6 | **65.9** |
| *S. enterica* | 75.0 | 66.7 | **52.3** |
| *E. coli* | 76.2 | 74.3 | 73.7 |
| *K. pneumoniae* | 82.1 | 81.1 | 81.6 |

In *A. baumannii* only about half of the gene associations that look reliable under a random split survive on unseen families. In *E. coli* and *K. pneumoniae*, where resistance genes move between lineages on plasmids, the rules hold up across lineages.

![Result 1: rules that still hold](figures/all_result1.png)

### 3. Prediction accuracy is inflated, most for ciprofloxacin (Result 2)
Random forest, genes + point mutations, test balanced accuracy (%) averaged over 10 repeats:

| Drug | Species | random | ST | family | Drop (random → family) |
|---|---|---:|---:|---:|---:|
| ciprofloxacin | *S. enterica* | 96.1 | 82.9 | 81.8 | **−14.3** |
| ciprofloxacin | *K. pneumoniae* | 90.3 | 89.6 | 83.3 | **−7.0** |
| ciprofloxacin | *A. baumannii* | 95.5 | 88.3 | 88.9 | **−6.6** |
| gentamicin | *A. baumannii* | 92.1 | 86.9 | 87.0 | −5.1 |
| gentamicin | *S. aureus* | 92.7 | 88.0 | 88.7 | −4.0 |
| gentamicin | *S. enterica* | 89.5 | 89.0 | 86.1 | −3.4 |
| gentamicin | *K. pneumoniae* | 86.6 | 78.5 | 83.7 | −2.9 |
| gentamicin | *E. coli* | 93.9 | 93.6 | 91.7 | −2.2 |
| ciprofloxacin | *E. coli* | 94.4 | 92.5 | 93.8 | −0.6 |
| ciprofloxacin | *S. aureus* | 90.2 | 91.2 | 89.8 | −0.4 |

The clearest case is *S. enterica* + ciprofloxacin. ROC AUC falls from 96.7 to 75.4 and PR AUC from 93.9 to 65.9 on unseen families, because 51 of its 60 resistant isolates belong to ST32. Under a random split the model can learn "looks like ST32", and that shortcut fails on other lineages.

![Drop in balanced accuracy on unseen lineages](figures/all_drop.png)

### 4. The models mostly rely on known resistance mechanisms
Random forest feature importance matches known biology:
- **Ciprofloxacin:** led by QRDR mutations such as `gyrA_S83L` and `parC_S80I` (*E. coli*), `gyrA_D87Y` (*S. enterica*, 40%), `gyrA_S84L` and `parC_S80F` (*S. aureus*). Point mutations account for 60–70% of total importance in *E. coli* and *S. aureus*.
- **Gentamicin:** led by acquired aminoglycoside-modifying enzymes such as `aac(6')-Ie/aph(2'')-Ia` (*S. aureus*, 56%), `aac(3)-IIe` (*K. pneumoniae*), and `ant(2'')-Ia` (*A. baumannii*). Genes account for 81–99% of total importance.
- Some high-ranking features are probably **co-carried markers, not causes**. For example, `sul1` and `aadA1` rank near the top for gentamicin in *E. coli* and *S. enterica*. Leakage like this is what a lineage-aware split exposes.

---

## Method overview

```
NCBI Pathogen Detection metadata ──► clean & de-duplicate ──► AMR gene table
                                     (1 isolate per SNP cluster + country + year)
                                                   │
               ┌───────────────────────────────────┴───────────────────────────────┐
               ▼                                                                   ▼
    Result 1: association rules                                     Result 2: resistance prediction
    FP-Growth on acquired genes                                     genes  vs  genes + point mutations
    train 70% / test 30%, 200 splits                                4 models, 80/20 hold-out + 5-fold CV
    "does the rule still hold?"                                     10 repeats, each with a new test set
               │                                                                   │
               └────────────── random  vs  ST  vs  family split ───────────────────┘
                                 (families = single-linkage on MLST,
                                  STs ≤ 1 allele apart are merged)
```

### Data preparation
- **De-duplication.** Outbreak sequencing can upload hundreds of near-identical genomes. The notebook keeps one isolate per *SNP cluster × country × year*.
- **Gene calls.** `=PARTIAL`, `=MISTRANSLATION` and `=HMM` calls are dropped as uncertain. `=POINT` calls are kept as a separate point-mutation table.
- **Intrinsic genes removed.** Chromosomal genes every isolate of a species carries (e.g. `blaADC`/most `blaOXA` in *A. baumannii*, `blaSHV`/`oqxAB`/`fosA` in *K. pneumoniae*, `blaEC` in *E. coli*) would produce trivial rules. Curated lists keep the acquired variants, such as `blaOXA-23` and `blaSHV-12`.
- **Lineages.** Each isolate gets an MLST sequence type (ST). STs that differ at only 1 of 7 loci are joined by single-linkage clustering into a **family** (roughly a clonal complex), named after its most common ST.

### Result 1: association rules
- FP-Growth (`mlxtend`), itemsets up to size 3, `min_support=0.02`, `min_confidence=0.8`, `min_lift=1.5`.
- Rules are mined on about 70% of the typed isolates and checked on the other 30%. A rule *holds* if its test confidence is still ≥ 80%. A rule is only judged if at least 5 test isolates carry its antecedent.
- Groups larger than the whole test set are always kept in training. This happens in *K. pneumoniae*, where one family holds 41% of the isolates.

### Result 2: resistance prediction
- **Labels:** isolates with exactly one unambiguous `R` or `S` phenotype for the drug.
- **Features:** binary presence of acquired genes, alone or with point mutations. Features present in fewer than 1% of *training* rows are dropped.
- **Models** (scikit-learn defaults, `class_weight="balanced"`): logistic regression, linear SVM, random forest, histogram gradient boosting.
- **Protocol:** 20% is held out as the test set first. 5-fold CV runs on the remaining 80% (`StratifiedGroupKFold` for group splits). The model is refit on the 80% and scored once on the test set. Every repeat draws a **new** test set.
- **Group splits under class imbalance:** a draw is accepted only if the test set holds 10–30% of all resistant isolates. Otherwise a group split could leave the test set with no positives.
- **Metrics:** balanced accuracy, ROC AUC, PR AUC (average precision). Plain accuracy is not used: in *S. aureus* ciprofloxacin (38 R vs 671 S), always predicting "S" would score 95%.

---

## Repository layout

```
.
├── amr_all_species_final.ipynb   # the whole analysis
├── data/                         # input data (downloaded, not committed)
│   ├── {sp}_metadata.tsv.gz      #   NCBI Pathogen Detection isolate metadata (AMR genotypes, AST phenotypes)
│   ├── {sp}_clusters.tsv.gz      #   NCBI SNP-cluster membership (PDS accessions)
│   ├── {sp}_profiles.tsv         #   PubMLST allelic profiles (ST → 7 alleles)
│   ├── {sp}_mlst.csv             #   ST calls for a random sample of ~1,000 genomes (Result 1)
│   └── {sp}_tested.csv           #   ST calls for genomes with lab AST results (Result 2)
├── results/                      # 7 CSV tables per species (see below)
└── figures/                      # every plot as 300-dpi PNG + vector PDF
```

`{sp}` is one of `ab`, `kp`, `ec`, `se`, `sa`.

### Output tables (`results/{sp}_*.csv`)

| File | Contents |
|---|---|
| `summary` | isolate counts, genes, rules, STs, families, R/S counts per drug |
| `leak` | % of test isolates with a close relative in training, per split |
| `holds` | % of rules that still hold, per split and seed (200 seeds) |
| `rules` | strong rules mined on all de-duplicated isolates, with support, confidence and lift |
| `scores` | validation and test metrics plus confusion counts for every drug × split × features × model × repeat |
| `importance` | random forest feature importance per drug, labelled gene or mutation |
| `built_in` | intrinsic genes that were removed, and how common they are |

### Figures (`figures/`)

| File | Shows |
|---|---|
| `all_result1` | median % of rules that hold, all species × splits |
| `all_result2_test_{bal_acc,auc,pr_auc}` | test metrics, all species × models × splits |
| `all_drop` | drop in balanced accuracy, random → ST and random → family |
| `{sp}_result1` | leak and rule-survival boxplots for one species |
| `{sp}_importance` | top 10 features per drug |
| `{sp}_{drug}_confusion_{model}` | confusion matrices summed over repeats |

---

## Reproducing the analysis

### 1. Environment
Python 3.10+ with:

```bash
pip install numpy pandas scipy scikit-learn matplotlib mlxtend gdown jupyter
```

Developed with Python 3.13, scikit-learn 1.9, pandas 2.3, mlxtend 0.25.

### 2. Data
The first notebook cell downloads and unpacks the data (about 210 MB):

```bash
gdown 11Xb_wl4BPOQERPIPzfSmfzd1m8gIPXlf
unzip -oq data.zip -d .
```

The notebook also runs on Google Colab as-is.

### 3. Run
Open `amr_all_species_final.ipynb` and run all cells. Settings are in **Part 1**:

```python
SPECIES_LIST   = ["ab", "kp", "ec", "se", "sa"]
N_SPLITS       = 200     # Result 1: train/test splits per split type
N_REPEATS      = 10      # Result 2: repeats, each with a new test set
MIN_SUPPORT    = 0.02
MIN_CONFIDENCE = 0.8
MIN_LIFT       = 1.5
DRUGS          = ["ciprofloxacin", "gentamicin"]
```

- The species loop **resumes where it stopped**. A species whose `results/{sp}_scores.csv` already exists is skipped, so after a crash you can re-run the cell.
- To start fresh, or after changing settings, delete `results/` first.
- The cross-species section (Part 4) reads only from `results/`. You can regenerate tables and figures from it without re-running any models.
- The full run is CPU-heavy: 200 rule-mining splits × 3 split types, plus 10 repeats × 3 splits × 2 feature sets × 4 models × 5-fold CV, per drug and species. For a quick check, lower `N_SPLITS` and `N_REPEATS`.

---

## Caveats
- **Small positive classes.** Some drug–species pairs have few resistant isolates: *S. aureus* ciprofloxacin has 38 R, *S. enterica* ciprofloxacin has 60 R. Their test scores are noisy. Check the `R in test` column in `scores`.
- **MLST is coarse.** Families are built from 7 housekeeping loci. Isolates in different families can still share mobile elements, so the family split removes lineage-level leakage but not every shared genetic element.
- **Database bias.** NCBI Pathogen Detection over-represents clinical isolates and some countries. De-duplication reduces outbreak bias but does not remove sampling bias.
- **Feature importance is descriptive.** It comes from one model fit on all data and is meant to explain the models, not to score them.

---

## Data sources
- **NCBI Pathogen Detection:** isolate metadata, AMRFinderPlus genotypes, AST phenotypes, SNP clusters. <https://www.ncbi.nlm.nih.gov/pathogens/>
- **PubMLST:** MLST schemes and allelic profiles. <https://pubmlst.org/>
